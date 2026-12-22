/*
 * AudioFader - unit tests (trim, sample I/O, fade, pad, WAV validation)
 *
 * Build: make check   (no external dependencies, C99 only)
 */
#include <stdio.h>
#include <string.h>

#ifndef _WIN32
#include <signal.h>
#include <sys/resource.h>
#include <unistd.h>
#endif

#include "../common.h"
#include "../audio_processing.h"
#include "../options.h"
#include "../wav_io.h"

static int failures = 0;
static int passes = 0;

#define CHECK(cond, ...) do { \
    if (cond) { passes++; } \
    else { \
        failures++; \
        fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); \
        fprintf(stderr, __VA_ARGS__); \
        fprintf(stderr, "\n"); \
    } \
} while (0)

/* Write helpers (little-endian) for building fixtures */
static void put16le(unsigned char *p, int16_t v) {
    p[0] = (unsigned char)(v & 0xFF);
    p[1] = (unsigned char)((v >> 8) & 0xFF);
}

static void put24le(unsigned char *p, int32_t v) {
    p[0] = (unsigned char)(v & 0xFF);
    p[1] = (unsigned char)((v >> 8) & 0xFF);
    p[2] = (unsigned char)((v >> 16) & 0xFF);
}

static void put32le(unsigned char *p, int32_t v) {
    memcpy(p, &v, 4);
}

static void test_sample_io_roundtrip(void) {
    unsigned char buf[16];
    memset(buf, 0, sizeof(buf));

    /* 16-bit incl. negative */
    write_sample(buf, 0, 2, sizeof(buf), -10000);
    write_sample(buf, 1, 2, sizeof(buf), 10000);
    CHECK(read_sample(buf, 0, 2, sizeof(buf)) == -10000, "16-bit negative roundtrip");
    CHECK(read_sample(buf, 1, 2, sizeof(buf)) == 10000, "16-bit positive roundtrip");

    /* 24-bit sign extension: raw bytes, no bitfield */
    {
        unsigned char raw[3] = {0x00, 0x00, 0x80}; /* 0x800000 -> -8388608 */
        CHECK(read_sample(raw, 0, 3, 3) == -8388608, "24-bit min sign extension got %d",
              (int)read_sample(raw, 0, 3, 3));
        unsigned char raw2[3] = {0xFF, 0xFF, 0x7F}; /* 0x7FFFFF -> max */
        CHECK(read_sample(raw2, 0, 3, 3) == 8388607, "24-bit max sign extension");
        unsigned char raw3[3] = {0xFF, 0xFF, 0xFF}; /* -1 */
        CHECK(read_sample(raw3, 0, 3, 3) == -1, "24-bit -1 sign extension");
        /* write path must be portable too */
        unsigned char out[3];
        write_sample(out, 0, 3, 3, -8388608);
        CHECK(out[0] == 0x00 && out[1] == 0x00 && out[2] == 0x80, "24-bit min write bytes");
        write_sample(out, 0, 3, 3, -1);
        CHECK(out[0] == 0xFF && out[1] == 0xFF && out[2] == 0xFF, "24-bit -1 write bytes");
    }

    /* 32-bit incl. INT32_MIN (magnitude helper must not overflow) */
    {
        unsigned char b32[8];
        put32le(b32, INT32_MIN);
        put32le(b32 + 4, 123456);
        CHECK(read_sample(b32, 0, 4, 8) == INT32_MIN, "32-bit min roundtrip");
        CHECK(read_sample(b32, 1, 4, 8) == 123456, "32-bit pos roundtrip");
    }

    /* 8-bit is unsigned */
    {
        unsigned char b8[2] = {128, 255};
        CHECK(read_sample(b8, 0, 1, 2) == 128, "8-bit silence raw value");
        CHECK(read_sample(b8, 1, 1, 2) == 255, "8-bit max raw value");
    }
}

static void test_negative_peak_stops_trim(void) {
    /* 16-bit mono: silence, then a LOUD NEGATIVE peak, then silence */
    int16_t vals[] = {0, 0, -12000, 0, 0, 0};
    unsigned char buf[sizeof(vals)];
    for (size_t i = 0; i < sizeof(vals) / sizeof(vals[0]); i++) {
        put16le(buf + i * 2, vals[i]);
    }
    int32_t threshold = calculate_threshold(2, 1.0); /* ~327 */
    int first = find_first_above_threshold(buf, sizeof(buf), 6, 2, threshold, 8000, 1);
    int last = find_last_above_threshold(buf, sizeof(buf), 6, 2, threshold, 8000, 1);
    CHECK(first == 2, "negative peak: first==2 got %d", first);
    CHECK(last == 3, "negative peak: last exclusive==3 got %d", last);

    /* Same for 24-bit and 32-bit */
    {
        unsigned char b24[6 * 3];
        memset(b24, 0, sizeof(b24));
        put24le(b24 + 2 * 3, -500000);
        int32_t th24 = calculate_threshold(3, 1.0);
        CHECK(find_first_above_threshold(b24, sizeof(b24), 6, 3, th24, 8000, 1) == 2,
              "24-bit negative peak detected");
        CHECK(find_last_above_threshold(b24, sizeof(b24), 6, 3, th24, 8000, 1) == 3,
              "24-bit negative peak end exclusive");
    }
    {
        unsigned char b32[6 * 4];
        memset(b32, 0, sizeof(b32));
        put32le(b32 + 2 * 4, -50000000);
        int32_t th32 = calculate_threshold(4, 0.01);
        CHECK(find_first_above_threshold(b32, sizeof(b32), 6, 4, th32, 8000, 1) == 2,
              "32-bit negative peak detected");
    }
}

static void test_8bit_centering(void) {
    /* Silence = 128. Old code compared raw 0..255 > threshold so it never trimmed. */
    unsigned char buf[] = {128, 128, 0, 128, 128}; /* index 2 is loud (-128) */
    int32_t threshold = calculate_threshold(1, 1.0); /* ~1 */
    int first = find_first_above_threshold(buf, sizeof(buf), 5, 1, threshold, 8000, 1);
    int last = find_last_above_threshold(buf, sizeof(buf), 5, 1, threshold, 8000, 1);
    CHECK(first == 2, "8-bit: first loud==2 got %d", first);
    CHECK(last == 3, "8-bit: last exclusive==3 got %d", last);

    /* All silence: no sample above threshold -> "not found" sentinel */
    unsigned char silence[] = {128, 128, 128, 128};
    CHECK(find_first_above_threshold(silence, sizeof(silence), 4, 1, threshold, 8000, 1) == -1,
          "8-bit all-silence first==-1");
    CHECK(find_last_above_threshold(silence, sizeof(silence), 4, 1, threshold, 8000, 1) == -1,
          "8-bit all-silence last==-1");

    /* 255 is +127 -> loud; 127/128/129 around silence -> quiet at 1% threshold */
    unsigned char edge[] = {127, 128, 129, 255};
    int f = find_first_above_threshold(edge, sizeof(edge), 4, 1, threshold, 8000, 1);
    CHECK(f == 3, "8-bit near-silence ignored, 255 loud: first==3 got %d", f);
}

static void test_stereo_frame_alignment(void) {
    /* Stereo frames (L,R): frame0 quiet, frame1 loud on R only, frame2 quiet */
    int16_t vals[] = {0, 0, 0, -9000, 0, 0};
    unsigned char buf[sizeof(vals)];
    for (size_t i = 0; i < 6; i++) {
        put16le(buf + i * 2, vals[i]);
    }
    int32_t th = calculate_threshold(2, 1.0);
    int first = find_first_above_threshold(buf, sizeof(buf), 6, 2, th, 8000, 2);
    int last = find_last_above_threshold(buf, sizeof(buf), 6, 2, th, 8000, 2);
    CHECK(first == 2, "stereo: first aligned to frame start 2, got %d", first);
    CHECK(last == 4, "stereo: last exclusive end of frame (2+2)=4, got %d", last);

    /* Loud sample in last frame must yield total (clamped), not drop the frame */
    int16_t tail[] = {0, 0, 0, 0, 0, 7000};
    unsigned char buf2[sizeof(tail)];
    for (size_t i = 0; i < 6; i++) {
        put16le(buf2 + i * 2, tail[i]);
    }
    int last2 = find_last_above_threshold(buf2, sizeof(buf2), 6, 2, th, 8000, 2);
    CHECK(last2 == 6, "stereo: loud tail frame end==total 6, got %d", last2);
}

static void test_long_file_sampling_path(void) {
    /* Exactness regression: single-sample peaks in a >10s file must be
     * found. The old coarse-stride scan missed these. */
    int total = 90000;
    int bps = 2;
    unsigned char *buf = (unsigned char *)calloc((size_t)total, (size_t)bps);
    if (!buf) {
        CHECK(0, "%s", "calloc failed for long-path test");
        return;
    }
    put16le(buf + (size_t)100 * 2, -15000);   /* single loud sample */
    put16le(buf + (size_t)80000 * 2, -15000); /* single loud sample */
    int32_t th = calculate_threshold(bps, 1.0);
    int first = find_first_above_threshold(buf, total * bps, total, bps, th, 8000, 1);
    int last = find_last_above_threshold(buf, total * bps, total, bps, th, 8000, 1);
    CHECK(first == 100, "long path: single-sample first==100, got %d", first);
    CHECK(last == 80001, "long path: single-sample last exclusive 80001, got %d", last);
    free(buf);
}

static void test_8bit_fade_preserves_silence(void) {
    /* Fade-in over 1ms at 8kHz = 8 samples: first frame factor ~0 must
     * stay 128 (unsigned silence), and loud audio must be attenuated. */
    wav_header_t hdr;
    memset(&hdr, 0, sizeof(hdr));
    hdr.sample_rate = 8000;
    hdr.num_channels = 1;
    hdr.bits_per_sample = 8;
    unsigned char buf8[8];
    memset(buf8, 128, sizeof(buf8));
    CHECK(apply_fade(&hdr, buf8, sizeof(buf8), 1, FADE_DIRECTION_IN,
                     FADE_CURVE_LINEAR) == 0,
          "8-bit fade-in returns success");
    CHECK(buf8[0] == 128, "8-bit fade-in silence stays 128, got %d", buf8[0]);
    CHECK(buf8[7] == 128, "8-bit fade-in end silence stays 128, got %d", buf8[7]);

    /* Loud max (255 = +127) faded in: first sample ~0 gain -> ~128. */
    unsigned char loud[8];
    memset(loud, 255, sizeof(loud));
    CHECK(apply_fade(&hdr, loud, sizeof(loud), 1, FADE_DIRECTION_IN,
                     FADE_CURVE_LINEAR) == 0,
          "8-bit loud fade-in returns success");
    CHECK(loud[0] == 128, "8-bit fade-in attenuates start to 128, got %d", loud[0]);
    CHECK(loud[7] == 255, "8-bit fade-in keeps end at 255, got %d", loud[7]);
}

static void test_trim_boundaries_integration(void) {
    /* End-to-end via find_trim_boundaries: leading/trailing silence removed, loud kept. */
    wav_header_t hdr;
    memset(&hdr, 0, sizeof(hdr));
    hdr.sample_rate = 8000;
    hdr.num_channels = 1;
    hdr.bits_per_sample = 16;
    int16_t vals[] = {0, 0, 5000, -6000, 0, 0};
    unsigned char buf[sizeof(vals)];
    for (size_t i = 0; i < 6; i++) {
        put16le(buf + i * 2, vals[i]);
    }
    int first = -1, last = -1;
    find_trim_boundaries(&hdr, buf, sizeof(buf), 1.0, 1.0, &first, &last);
    CHECK(first == 2, "boundaries: first==2 got %d", first);
    CHECK(last == 4, "boundaries: last exclusive==4 got %d", last);

    /* All-silent input: trimming from both ends removes everything. */
    int16_t silence_vals[] = {0, 0, 0, 0};
    unsigned char silence_buf[sizeof(silence_vals)];
    for (size_t i = 0; i < 4; i++) {
        put16le(silence_buf + i * 2, silence_vals[i]);
    }
    int sf = -1, sl = -1;
    find_trim_boundaries(&hdr, silence_buf, sizeof(silence_buf),
                         1.0, 1.0, &sf, &sl);
    CHECK(sf == 4, "all-silent boundaries: first==total got %d", sf);
    CHECK(sl == 0, "all-silent boundaries: last==0 got %d", sl);
}

static void test_sample_io_oob(void) {
    unsigned char buf[4] = {0, 0, 0, 0};
    /* Out-of-bounds reads return 0; writes return 0 and leave buffer alone. */
    CHECK(read_sample(NULL, 0, 2, 4) == 0, "read NULL buffer");
    CHECK(read_sample(buf, -1, 2, 4) == 0, "read negative index");
    CHECK(read_sample(buf, 2, 2, 4) == 0, "read past end");
    CHECK(read_sample(buf, 0, 5, 4) == 0, "read invalid bps");
    CHECK(write_sample(NULL, 0, 2, 4, 1) == 0, "write NULL buffer");
    CHECK(write_sample(buf, 2, 2, 4, 0x1234) == 0, "write past end");
    CHECK(write_sample(buf, 0, 5, 4, 1) == 0, "write invalid bps");
    CHECK(buf[0] == 0 && buf[1] == 0, "failed write leaves buffer intact");

    /* Huge indices must not wrap the byte-offset calculation into a small
     * positive offset and pass the bounds check. */
    {
        unsigned char big[12] = {0, 0, 1, 2, 3, 0, 0, 0, 0, 0, 0, 0};
        CHECK(read_sample(big, 1431655766, 3, (int)sizeof(big)) == 0,
              "read offset overflow rejected");
        CHECK(write_sample(big, 1431655766, 3, (int)sizeof(big), 0x7F) == 0,
              "write offset overflow rejected");
        CHECK(big[2] == 1 && big[3] == 2 && big[4] == 3,
              "overflowing write leaves buffer intact");
    }
}

static void test_threshold_and_duration(void) {
    CHECK(calculate_threshold(5, 1.0) == 0, "unknown bps threshold==0");
    CHECK(calculate_threshold(1, 1.0) == 1, "8-bit 1%% threshold==1, got %d",
          (int)calculate_threshold(1, 1.0));
    /* Overflow: 10M ms at 192kHz = 1.92B samples fits, but INT_MAX+1 must fail. */
    CHECK(duration_to_samples(10000000, 192000) == 1920000000,
          "duration max fits");
    CHECK(duration_to_samples(INT_MAX, 192000) < 0, "duration overflow returns -1");
    CHECK(duration_to_samples(-1, 8000) < 0, "negative duration rejected");
    CHECK(create_fade_lut(0, 0, 0) == NULL, "fade lut 0 samples NULL");
    CHECK(create_fade_lut(1, 0, 0) == NULL, "fade lut 1 sample NULL");
    {
        double *lut = create_fade_lut(8, FADE_CURVE_LINEAR, FADE_DIRECTION_IN);
        CHECK(lut != NULL, "fade lut allocated");
        if (lut != NULL) {
            CHECK(lut[0] == 0.0, "fade-in starts at 0");
            CHECK(lut[7] == 1.0, "fade-in ends at 1");
            free(lut);
        }
    }
    {
        double *lut = create_fade_lut(8, FADE_CURVE_LINEAR, FADE_DIRECTION_OUT);
        CHECK(lut != NULL, "fade-out lut allocated");
        if (lut != NULL) {
            CHECK(lut[0] == 1.0, "fade-out starts at 1");
            CHECK(lut[7] == 0.0, "fade-out ends at 0");
            free(lut);
        }
    }
}

static void test_header_rejects_nonpcm(void) {
    wav_header_t hdr;
    memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.chunk_id, "RIFF", 4);
    memcpy(hdr.format, "WAVE", 4);
    memcpy(hdr.subchunk1_id, "fmt ", 4);
    hdr.subchunk1_size = 16;
    hdr.audio_format = 1;
    hdr.num_channels = 1;
    hdr.sample_rate = 8000;
    hdr.bits_per_sample = 16;
    hdr.block_align = 2;
    hdr.byte_rate = 16000;
    CHECK(validate_wav_header(&hdr) == 0, "valid PCM header accepted");

    hdr.audio_format = 3; /* IEEE float */
    CHECK(validate_wav_header(&hdr) != 0, "float format rejected");
    hdr.audio_format = 1;

    hdr.subchunk1_size = 18; /* PCM fmt with cbSize */
    CHECK(validate_wav_header(&hdr) == 0, "18-byte PCM fmt accepted");
    hdr.subchunk1_size = 20; /* unsupported extended fmt */
    CHECK(validate_wav_header(&hdr) != 0, "unsupported fmt size rejected");
    hdr.subchunk1_size = 16;

    hdr.block_align = 99;
    CHECK(validate_wav_header(&hdr) != 0, "bad block_align rejected");
    hdr.block_align = 2;

    hdr.byte_rate = 1;
    CHECK(validate_wav_header(&hdr) != 0, "bad byte_rate rejected");
}

static void test_pad_edge_cases(void) {
    wav_header_t hdr;
    memset(&hdr, 0, sizeof(hdr));
    hdr.sample_rate = 192000;
    hdr.num_channels = 2;
    hdr.bits_per_sample = 32;
    {
        unsigned char in[8] = {1, 2, 3, 4, 5, 6, 7, 8};
        int out_size = 0;
        /* Zero-length input is rejected, not memcpy'd. */
        CHECK(create_padded_buffer(in, 0, &hdr, 10, 10, &out_size) == NULL,
              "pad zero-length input NULL");
        /* 10M ms at 192kHz stereo 32-bit = ~15 GB -> overflow guard NULL. */
        CHECK(create_padded_buffer(in, sizeof(in), &hdr, 10000000, 0,
                                   &out_size) == NULL,
              "pad huge start NULL (overflow guard)");
        CHECK(create_padded_buffer(in, sizeof(in), &hdr, -1, 0,
                                   &out_size) == NULL,
              "negative pad start NULL");
        CHECK(create_padded_buffer(in, sizeof(in), &hdr, 0, -1,
                                   &out_size) == NULL,
              "negative pad end NULL");
    }
}

static void test_same_file_rejected(void) {
    /* Identical argv strings are always the same file. */
    audio_fader_context_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    char *argv1[] = {"prog", "same.wav", "same.wav"};
    CHECK(parse_options(3, argv1, &ctx) != 0, "identical in/out rejected");
}

static void test_write_output_exists_guard(void) {
    const char *path = "tests/tmp_exists_guard.wav";
    FILE *f = fopen(path, "wb");
    if (f != NULL) {
        fwrite("x", 1, 1, f);
        fclose(f);
    }
    audio_fader_context_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.options.output_filename = path;
    ctx.options.force_overwrite = 0;
    wav_header_t hdr;
    memset(&hdr, 0, sizeof(hdr));
    unsigned char data[4] = {0, 0, 0, 0};
    CHECK(write_output(&ctx, &hdr, data, sizeof(data)) != 0,
          "existing output without --force rejected");
    remove(path);
}

static void test_write_output_odd_pad(void) {
    const char *path = "tests/tmp_odd_pad.wav";
    remove(path);
    audio_fader_context_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.options.output_filename = path;
    ctx.options.force_overwrite = 1;
    wav_header_t hdr;
    memset(&hdr, 0, sizeof(hdr));
    unsigned char data[3] = {1, 2, 3};
    CHECK(write_output(&ctx, &hdr, data, (int)sizeof(data)) == 0,
          "odd-sized output written");

    FILE *f = fopen(path, "rb");
    CHECK(f != NULL, "odd-sized output exists");
    if (f != NULL) {
        wav_header_t read_hdr;
        CHECK(fread(&read_hdr, sizeof(read_hdr), 1, f) == 1,
              "odd-sized output header readable");
        CHECK(read_hdr.subchunk2_size == 3,
              "odd-sized data chunk size 3, got %d", read_hdr.subchunk2_size);
        CHECK(read_hdr.chunk_size == 3 + 36 + 1,
              "RIFF size includes pad byte (40), got %d", read_hdr.chunk_size);
        CHECK(fseek(f, 0, SEEK_END) == 0, "seek to end of odd-sized output");
        CHECK(ftell(f) == 44 + 3 + 1,
              "odd-sized output file length 48, got %ld", ftell(f));
        fclose(f);
    }
    remove(path);
}

static void test_fade_after_trim_validation(void) {
    wav_header_t hdr;
    memset(&hdr, 0, sizeof(hdr));
    hdr.sample_rate = 8000;
    hdr.num_channels = 1;
    hdr.bits_per_sample = 16;
    hdr.block_align = 2;
    hdr.byte_rate = 16000;

    int16_t vals[100];
    for (int i = 0; i < 100; i++) {
        vals[i] = 0;
    }
    vals[48] = 5000;
    vals[49] = -6000;
    unsigned char buf[sizeof(vals)];
    for (size_t i = 0; i < 100; i++) {
        put16le(buf + i * 2, vals[i]);
    }
    hdr.subchunk2_size = (int32_t)sizeof(buf);

    audio_fader_context_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.options.trim_start = 1.0;
    ctx.options.trim_end = 1.0;
    ctx.options.fade_in = 5; /* exceeds the ~0.25 ms trimmed audio */
    unsigned char *out = NULL;
    int out_size = 0;
    CHECK(process_audio(&ctx, &hdr, buf, (int)sizeof(buf), &out, &out_size) != 0,
          "fade longer than trimmed audio rejected");
    free(out);
}

static void write_test_wav(const char *path, const unsigned char *audio, int audio_size) {
    wav_header_t hdr;
    memset(&hdr, 0, sizeof(hdr));
    memcpy(hdr.chunk_id, "RIFF", 4);
    memcpy(hdr.format, "WAVE", 4);
    memcpy(hdr.subchunk1_id, "fmt ", 4);
    hdr.subchunk1_size = 16;
    hdr.audio_format = 1;
    hdr.num_channels = 1;
    hdr.sample_rate = 8000;
    hdr.bits_per_sample = 16;
    hdr.block_align = 2;
    hdr.byte_rate = 16000;
    memcpy(hdr.subchunk2_id, "data", 4);
    hdr.subchunk2_size = audio_size;
    hdr.chunk_size = audio_size + 36;
    FILE *f = fopen(path, "wb");
    if (!f) {
        return;
    }
    fwrite(&hdr, sizeof(hdr), 1, f);
    fwrite(audio, 1, (size_t)audio_size, f);
    fclose(f);
}

/* WAV with an 18-byte fmt chunk (PCM + zero cbSize) and an odd-sized JUNK
 * chunk before the data chunk. */
static void write_test_wav_fmt18(const char *path, const unsigned char *audio,
                                 int audio_size) {
    FILE *f = fopen(path, "wb");
    if (!f) {
        return;
    }

    unsigned char riff[12];
    memcpy(riff, "RIFF", 4);
    put32le(riff + 4, 50 + audio_size);
    memcpy(riff + 8, "WAVE", 4);
    fwrite(riff, 1, sizeof(riff), f);

    unsigned char fmt[26]; /* 8-byte chunk header + 18-byte PCM payload */
    memcpy(fmt, "fmt ", 4);
    put32le(fmt + 4, 18);
    put16le(fmt + 8, 1);      /* PCM */
    put16le(fmt + 10, 1);     /* mono */
    put32le(fmt + 12, 8000);
    put32le(fmt + 16, 16000);
    put16le(fmt + 20, 2);     /* block align */
    put16le(fmt + 22, 16);    /* bits per sample */
    put16le(fmt + 24, 0);     /* cbSize */
    fwrite(fmt, 1, sizeof(fmt), f);

    unsigned char junk[12];   /* odd payload (3 bytes) + pad byte */
    memcpy(junk, "JUNK", 4);
    put32le(junk + 4, 3);
    memcpy(junk + 8, "abc", 3);
    junk[11] = 0;
    fwrite(junk, 1, sizeof(junk), f);

    unsigned char dh[8];
    memcpy(dh, "data", 4);
    put32le(dh + 4, audio_size);
    fwrite(dh, 1, sizeof(dh), f);
    fwrite(audio, 1, (size_t)audio_size, f);
    fclose(f);
}

/* Canonical PCM WAV with an odd-sized JUNK chunk before the fmt chunk. */
static void write_test_wav_with_leading_chunk(const char *path,
                                              const unsigned char *audio,
                                              int audio_size) {
    FILE *f = fopen(path, "wb");
    if (!f) {
        return;
    }

    unsigned char riff[12];
    memcpy(riff, "RIFF", 4);
    put32le(riff + 4, 48 + audio_size);
    memcpy(riff + 8, "WAVE", 4);
    fwrite(riff, 1, sizeof(riff), f);

    unsigned char junk[12];
    memcpy(junk, "JUNK", 4);
    put32le(junk + 4, 3);
    memcpy(junk + 8, "abc", 3);
    junk[11] = 0;
    fwrite(junk, 1, sizeof(junk), f);

    unsigned char fmt[24];
    memcpy(fmt, "fmt ", 4);
    put32le(fmt + 4, 16);
    put16le(fmt + 8, 1);      /* PCM */
    put16le(fmt + 10, 1);     /* mono */
    put32le(fmt + 12, 8000);
    put32le(fmt + 16, 16000);
    put16le(fmt + 20, 2);     /* block align */
    put16le(fmt + 22, 16);    /* bits per sample */
    fwrite(fmt, 1, sizeof(fmt), f);

    unsigned char dh[8];
    memcpy(dh, "data", 4);
    put32le(dh + 4, audio_size);
    fwrite(dh, 1, sizeof(dh), f);
    fwrite(audio, 1, (size_t)audio_size, f);
    fclose(f);
}

static int load_test_wav(const char *path, wav_header_t *hdr,
                         unsigned char **data, int *size) {
    audio_fader_context_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.options.input_filename = path;
    return load_wav_file(&ctx, hdr, data, size);
}

static void test_wav_load_data_offset(void) {
    /* Regression test: loader must return audio bytes, not header bytes.
     * Previously fread() ran from file offset 0 for standard WAVs, so the
     * "RIFF" header appeared as loud samples and broke trimming. */
    const char *path = "tests/tmp_io_test.wav";
    unsigned char audio[16];
    for (int i = 0; i < 8; i++) {
        put16le(audio + (size_t)i * 2, (int16_t)(i * 1000 - 4000));
    }
    write_test_wav(path, audio, sizeof(audio));

    audio_fader_context_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.options.input_filename = path;
    wav_header_t hdr;
    memset(&hdr, 0, sizeof(hdr));
    unsigned char *data = NULL;
    int size = 0;
    int rc = load_wav_file(&ctx, &hdr, &data, &size);
    CHECK(rc == 0, "load_wav_file succeeds, got %d", rc);
    if (rc == 0) {
        CHECK(size == (int)sizeof(audio), "loaded size %d == audio size %d", size, (int)sizeof(audio));
        CHECK(memcmp(data, audio, sizeof(audio)) == 0, "loaded bytes match audio payload (no header)");
        /* First sample must be -4000, not 'RI' (0x4952 = 18770) from "RIFF" */
        int32_t s0 = read_sample(data, 0, 2, size);
        CHECK(s0 == -4000, "first sample -4000, got %d", (int)s0);
        free(data);
    }
    remove(path);
}

static void test_long_duration_allowed(void) {
    wav_header_t hdr;
    memset(&hdr, 0, sizeof(hdr));
    hdr.sample_rate = 8000;
    hdr.num_channels = 1;
    hdr.bits_per_sample = 8;
    hdr.subchunk2_size = 80000008; /* 10,000,001 ms, ~80 MB */

    options_t opts;
    memset(&opts, 0, sizeof(opts));
    CHECK(validate_options_with_audio(&opts, &hdr) == 0,
          "valid long WAV not rejected by duration cap");
}

static void test_invalid_geometry_rejected(void) {
    wav_header_t hdr;
    memset(&hdr, 0, sizeof(hdr));
    hdr.sample_rate = 8000;
    hdr.num_channels = 1;
    hdr.bits_per_sample = 4; /* unsupported PCM depth */
    hdr.subchunk2_size = 8;

    options_t opts;
    memset(&opts, 0, sizeof(opts));
    CHECK(validate_options_with_audio(&opts, &hdr) != 0,
          "unsupported bit depth rejected without divide-by-zero");

    unsigned char data[8] = {0};
    audio_fader_context_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    unsigned char *out = NULL;
    int out_size = 0;
    CHECK(process_audio(&ctx, &hdr, data, (int)sizeof(data), &out, &out_size) != 0,
          "process_audio rejects unsupported bit depth");
    free(out);

    CHECK(apply_fade(&hdr, data, (int)sizeof(data), 1, FADE_DIRECTION_IN,
                     FADE_CURVE_LINEAR) != 0,
          "apply_fade rejects unsupported bit depth");
}

static void test_process_audio_preserves_input(void) {
    wav_header_t hdr;
    memset(&hdr, 0, sizeof(hdr));
    hdr.sample_rate = 8000;
    hdr.num_channels = 1;
    hdr.bits_per_sample = 16;
    hdr.block_align = 2;
    hdr.byte_rate = 16000;

    enum { N = 100 };
    unsigned char buf[N * 2];
    for (int i = 0; i < N; i++) {
        put16le(buf + (size_t)i * 2, 8000);
    }
    unsigned char original[N * 2];
    memcpy(original, buf, sizeof(buf));
    hdr.subchunk2_size = (int32_t)sizeof(buf);

    audio_fader_context_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.options.fade_in = 5; /* 40 samples at 8 kHz */
    unsigned char *out = NULL;
    int out_size = 0;
    CHECK(process_audio(&ctx, &hdr, buf, (int)sizeof(buf), &out, &out_size) == 0,
          "fade-only processing succeeds");
    CHECK(memcmp(buf, original, sizeof(buf)) == 0,
          "process_audio leaves const input unchanged");
    if (out != NULL && out_size == (int)sizeof(buf)) {
        int32_t first = read_sample(out, 0, 2, out_size);
        int32_t last = read_sample(out, N - 1, 2, out_size);
        CHECK(first < 8000 && last == 8000, "fade applied to private copy");
    } else {
        CHECK(0, "fade output size mismatch");
    }
    free(out);
}

static void test_fmt18_pcm_supported(void) {
    const char *path = "tests/tmp_fmt18.wav";
    unsigned char audio[16];
    for (int i = 0; i < 8; i++) {
        put16le(audio + (size_t)i * 2, (int16_t)(i * 1000 - 4000));
    }
    write_test_wav_fmt18(path, audio, sizeof(audio));

    audio_fader_context_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.options.input_filename = path;
    wav_header_t hdr;
    memset(&hdr, 0, sizeof(hdr));
    unsigned char *data = NULL;
    int size = 0;
    int rc = load_wav_file(&ctx, &hdr, &data, &size);
    CHECK(rc == 0, "load_wav_file accepts 18-byte PCM fmt, got %d", rc);
    if (rc == 0) {
        CHECK(size == (int)sizeof(audio), "fmt18 loaded size %d", size);
        CHECK(memcmp(data, audio, sizeof(audio)) == 0, "fmt18 audio bytes match");
        CHECK(hdr.subchunk1_size == 16, "fmt18 header normalized to 16 bytes");
        free(data);
    }
    remove(path);
}

static void test_chunk_before_fmt(void) {
    const char *path = "tests/tmp_leading_chunk.wav";
    unsigned char audio[16];
    wav_header_t hdr;
    unsigned char *data = NULL;
    int size = 0;

    for (int i = 0; i < 8; i++) {
        put16le(audio + (size_t)i * 2, (int16_t)(i * 1000 - 4000));
    }
    write_test_wav_with_leading_chunk(path, audio, sizeof(audio));

    memset(&hdr, 0, sizeof(hdr));
    int rc = load_test_wav(path, &hdr, &data, &size);
    CHECK(rc == 0, "fmt chunk preceded by JUNK is accepted, got %d", rc);
    if (rc == 0) {
        CHECK(size == (int)sizeof(audio), "leading-chunk loaded size %d", size);
        CHECK(memcmp(data, audio, sizeof(audio)) == 0,
              "leading-chunk audio bytes match");
        free(data);
    }
    remove(path);
}

static void test_riff_size_validation(void) {
    const char *path = "tests/tmp_riff_bad.wav";
    unsigned char audio[16];
    unsigned char patch[4];
    wav_header_t hdr;
    unsigned char *data = NULL;
    int size = 0;

    for (int i = 0; i < 8; i++) {
        put16le(audio + (size_t)i * 2, (int16_t)(i * 1000 - 4000));
    }
    write_test_wav(path, audio, sizeof(audio));

    FILE *f = fopen(path, "r+b");
    CHECK(f != NULL, "RIFF fixture opened for patching");
    if (f == NULL) {
        remove(path);
        return;
    }
    put32le(patch, 4); /* RIFF chunk too small to contain WAVE */
    fseek(f, 4, SEEK_SET);
    fwrite(patch, 1, sizeof(patch), f);
    fclose(f);

    memset(&hdr, 0, sizeof(hdr));
    int rc = load_test_wav(path, &hdr, &data, &size);
    CHECK(rc != 0, "undersized RIFF chunk size rejected");
    if (rc == 0) {
        free(data);
        data = NULL;
    }

    f = fopen(path, "r+b");
    if (f != NULL) {
        put32le(patch, 1000000); /* RIFF chunk larger than the file */
        fseek(f, 4, SEEK_SET);
        fwrite(patch, 1, sizeof(patch), f);
        fclose(f);
    }
    memset(&hdr, 0, sizeof(hdr));
    rc = load_test_wav(path, &hdr, &data, &size);
    CHECK(rc != 0, "oversized RIFF chunk size rejected");
    if (rc == 0) {
        free(data);
        data = NULL;
    }

    f = fopen(path, "r+b");
    if (f != NULL) {
        put32le(patch, (int32_t)(36 + (int)sizeof(audio)));
        fseek(f, 4, SEEK_SET);
        fwrite(patch, 1, sizeof(patch), f);
        fclose(f);
    }
    memset(&hdr, 0, sizeof(hdr));
    size = 0;
    rc = load_test_wav(path, &hdr, &data, &size);
    CHECK(rc == 0, "correct RIFF chunk size accepted, got %d", rc);
    if (rc == 0) {
        CHECK(size == (int)sizeof(audio), "repaired RIFF loaded size %d", size);
        free(data);
    }
    remove(path);
}

static void test_trim_100_percent_full_scale_negative(void) {
    wav_header_t hdr;
    unsigned char b16[2];
    unsigned char b24[3];
    int first = -1, last = -1;

    CHECK(calculate_threshold(2, MAX_TRIM_PERCENT) == INT16_MAX_MAGNITUDE,
          "16-bit 100%% threshold uses full magnitude, got %d",
          (int)calculate_threshold(2, MAX_TRIM_PERCENT));
    CHECK(calculate_threshold(3, MAX_TRIM_PERCENT) == INT24_MAX_MAGNITUDE,
          "24-bit 100%% threshold uses full magnitude, got %d",
          (int)calculate_threshold(3, MAX_TRIM_PERCENT));

    memset(&hdr, 0, sizeof(hdr));
    hdr.sample_rate = 8000;
    hdr.num_channels = 1;
    hdr.bits_per_sample = 16;
    put16le(b16, (int16_t)-32768);
    CHECK(find_trim_boundaries(&hdr, b16, (int)sizeof(b16),
                               MAX_TRIM_PERCENT, MAX_TRIM_PERCENT,
                               &first, &last) == 0,
          "16-bit boundary scan succeeds");
    CHECK(first == 1 && last == 0,
          "16-bit full-scale negative sample trimmed at 100%% (got %d..%d)",
          first, last);

    hdr.bits_per_sample = 24;
    put24le(b24, -8388608);
    first = -1;
    last = -1;
    CHECK(find_trim_boundaries(&hdr, b24, (int)sizeof(b24),
                               MAX_TRIM_PERCENT, MAX_TRIM_PERCENT,
                               &first, &last) == 0,
          "24-bit boundary scan succeeds");
    CHECK(first == 1 && last == 0,
          "24-bit full-scale negative sample trimmed at 100%% (got %d..%d)",
          first, last);
}

static void test_api_guards(void) {
    unsigned char buf[8] = {0};
    int first = -1, last = -1;
    wav_header_t hdr;
    options_t opts;

    memset(&hdr, 0, sizeof(hdr));
    hdr.sample_rate = 8000;
    hdr.num_channels = 1;
    hdr.bits_per_sample = 4;
    CHECK(find_trim_boundaries(&hdr, buf, (int)sizeof(buf), 1.0, 1.0,
                               &first, &last) != 0,
          "find_trim_boundaries rejects unsupported bit depth");
    CHECK(find_trim_boundaries(NULL, buf, (int)sizeof(buf), 1.0, 1.0,
                               &first, &last) != 0,
          "find_trim_boundaries rejects NULL header");
    CHECK(validate_wav_header(NULL) != 0,
          "validate_wav_header rejects NULL header");

    hdr.bits_per_sample = 12;
    CHECK(apply_fade(&hdr, buf, (int)sizeof(buf), 1, FADE_DIRECTION_IN,
                     FADE_CURVE_LINEAR) != 0,
          "apply_fade rejects unsupported 12-bit depth");

    memset(&hdr, 0, sizeof(hdr));
    hdr.sample_rate = 8000;
    hdr.num_channels = 1;
    hdr.bits_per_sample = 16;
    CHECK(apply_fade(&hdr, buf, (int)sizeof(buf), 1, 99,
                     FADE_CURVE_LINEAR) != 0,
          "apply_fade rejects invalid direction");
    CHECK(apply_fade(&hdr, buf, (int)sizeof(buf), 1, FADE_DIRECTION_IN,
                     99) != 0,
          "apply_fade rejects invalid curve type");
    hdr.num_channels = 2;
    hdr.subchunk2_size = 16000; /* frame-aligned: 16000 % 4 == 0 */
    CHECK(apply_fade(&hdr, buf, (int)sizeof(buf) - 1, 1, FADE_DIRECTION_IN,
                     FADE_CURVE_LINEAR) != 0,
          "apply_fade rejects unaligned frame data");
    memset(&opts, 0, sizeof(opts));
    hdr.num_channels = 3;
    CHECK(validate_options_with_audio(&opts, &hdr) != 0,
          "validate_options_with_audio rejects unsupported channel count");
    hdr.num_channels = 2;
    {
        int pad_size = 0;
        CHECK(create_padded_buffer(buf, (int)sizeof(buf) - 1, &hdr, 1, 1,
                                   &pad_size) == NULL,
              "padding rejects unaligned frame data");
        CHECK(create_padded_buffer(buf, (int)sizeof(buf), &hdr, -1, 0,
                                   &pad_size) == NULL,
              "padding rejects negative padding");
    }
    hdr.num_channels = 1;

    memset(&opts, 0, sizeof(opts));
    opts.fade_in = INT_MAX;
    opts.fade_out = INT_MAX;
    CHECK(validate_options_with_audio(&opts, &hdr) != 0,
          "huge fade sum rejected without signed overflow");

    memset(&opts, 0, sizeof(opts));
    opts.pad_start = INT_MAX;
    opts.pad_end = INT_MAX;
    CHECK(validate_options_with_audio(&opts, &hdr) == 0,
          "huge pad sum checked without signed overflow");
}

static void test_output_path_exists(void) {
    const char *path = "tests/tmp_exists_probe.wav";

    remove(path);
    CHECK(output_path_exists(NULL) == -1, "NULL output path is invalid");
    CHECK(output_path_exists(path) == 0, "nonexistent output path reported absent");

    FILE *f = fopen(path, "wb");
    CHECK(f != NULL, "existence probe fixture created");
    if (f != NULL) {
        fwrite("x", 1, 1, f);
        fclose(f);
        CHECK(output_path_exists(path) == 1, "existing output path reported present");
        remove(path);
    }

#ifndef _WIN32
    if (symlink("/audiofader-nonexistent-target", path) == 0) {
        CHECK(output_path_exists(path) == 1,
              "dangling symlink reported as existing");
        remove(path);
    }
    if (mkfifo(path, 0600) == 0) {
        CHECK(output_path_exists(path) == 1,
              "FIFO reported as existing without blocking");
        remove(path);
    }
#endif
    remove(path);
}

#ifndef _WIN32
static void test_force_write_failure_preserves_output(void) {
    const char *existing_path = "tests/tmp_force_existing.wav";
    const char *fresh_path = "tests/tmp_force_new.wav";
    const char *existing_temp = "tests/tmp_force_existing.wav.audiofader.tmp";
    const char *fresh_temp = "tests/tmp_force_new.wav.audiofader.tmp";
    unsigned char payload[4096];
    wav_header_t hdr;
    audio_fader_context_t ctx;
    struct rlimit old_limit;
    struct rlimit limited;
    int limit_ok = 0;
    int rc_existing = 1;
    int rc_fresh = 1;

    memset(payload, 0, sizeof(payload));
    memset(&hdr, 0, sizeof(hdr));
    memset(&ctx, 0, sizeof(ctx));
    ctx.options.force_overwrite = 1;
    ctx.options.output_filename = existing_path;
    remove(existing_path);
    remove(fresh_path);
    remove(existing_temp);
    remove(fresh_temp);

    FILE *f = fopen(existing_path, "wb");
    if (f == NULL) {
        CHECK(0, "force-failure fixture could not be created");
        return;
    }
    fwrite("ORIGINAL", 1, 8, f);
    fclose(f);

    if (getrlimit(RLIMIT_FSIZE, &old_limit) == 0) {
        limited = old_limit;
        limited.rlim_cur = 512;
        if (limited.rlim_max == RLIM_INFINITY || limited.rlim_max >= 512) {
            limit_ok = 1;
        }
    }
    CHECK(limit_ok, "RLIMIT_FSIZE available for forced-write failure test");

    if (limit_ok) {
        void (*old_handler)(int) = signal(SIGXFSZ, SIG_IGN);
        if (setrlimit(RLIMIT_FSIZE, &limited) == 0) {
            rc_existing = write_output(&ctx, &hdr, payload, (int)sizeof(payload));
            ctx.options.output_filename = fresh_path;
            rc_fresh = write_output(&ctx, &hdr, payload, (int)sizeof(payload));
            (void)setrlimit(RLIMIT_FSIZE, &old_limit);
        }
        signal(SIGXFSZ, old_handler);
    }

    if (limit_ok) {
        CHECK(rc_existing != 0, "forced write fails under file-size limit");
        CHECK(output_path_exists(existing_path) == 1,
              "failed forced write keeps the existing output path");
        {
            unsigned char old_bytes[8] = {0};
            FILE *check = fopen(existing_path, "rb");
            size_t count = (check != NULL) ? fread(old_bytes, 1, 8, check) : 0;
            if (check != NULL) {
                fclose(check);
            }
            CHECK(count == 8 && memcmp(old_bytes, "ORIGINAL", 8) == 0,
                  "failed forced write preserves existing output contents");
        }
        CHECK(rc_fresh != 0, "forced write to new path fails under limit");
        CHECK(output_path_exists(fresh_path) == 0,
              "failed forced write leaves no partial new output");
        CHECK(output_path_exists(existing_temp) == 0 &&
              output_path_exists(fresh_temp) == 0,
              "failed forced write removes temporary output files");
    }

    remove(existing_path);
    remove(fresh_path);
    remove(existing_temp);
    remove(fresh_temp);
}
#else
static void test_force_write_failure_preserves_output(void) {
    /* Forcing a partial write portably is not practical on Windows. */
}
#endif

#ifndef _WIN32
static void test_force_preserves_symlink_output(void) {
    const char *target_path = "tests/tmp_force_symlink_target.wav";
    const char *link_path = "tests/tmp_force_symlink.wav";
    unsigned char data[4] = {1, 2, 3, 4};
    wav_header_t hdr;
    audio_fader_context_t ctx;

    remove(target_path);
    remove(link_path);
    FILE *f = fopen(target_path, "wb");
    if (f == NULL) {
        CHECK(0, "symlink target fixture could not be created");
        return;
    }
    fwrite("ORIGINAL", 1, 8, f);
    fclose(f);

    if (symlink("tmp_force_symlink_target.wav", link_path) != 0) {
        remove(target_path);
        return;
    }

    memset(&hdr, 0, sizeof(hdr));
    memset(&ctx, 0, sizeof(ctx));
    ctx.options.force_overwrite = 1;
    ctx.options.output_filename = link_path;
    CHECK(write_output(&ctx, &hdr, data, (int)sizeof(data)) == 0,
          "forced write through symlink succeeds");

    {
        struct stat entry;
        CHECK(lstat(link_path, &entry) == 0 && S_ISLNK(entry.st_mode),
              "forced write keeps an existing output symlink");
    }
    {
        FILE *check = fopen(target_path, "rb");
        long target_size = -1;
        if (check != NULL && fseek(check, 0, SEEK_END) == 0) {
            target_size = ftell(check);
        }
        if (check != NULL) {
            fclose(check);
        }
        CHECK(target_size == 48,
              "forced write through symlink updates its target");
    }

    remove(link_path);
    remove(target_path);
}
#else
static void test_force_preserves_symlink_output(void) {
    /* Symlink creation requires privileges on Windows. */
}
#endif

static void test_help_not_treated_as_value(void) {
    audio_fader_context_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    char *argv1[] = {"prog", "in.wav", "out.wav", "--padstart", "--help"};
    CHECK(parse_options(5, argv1, &ctx) == 1,
          "--help as an option value is rejected, not treated as help");

    memset(&ctx, 0, sizeof(ctx));
    char *argv2[] = {"prog", "same.wav", "same.wav", "--help"};
    CHECK(parse_options(4, argv2, &ctx) == 2,
          "--help takes precedence over same-input/output validation");
}

int main(void) {
    const char *names[] = {
        "sample_io_roundtrip", "negative_peak", "8bit_centering",
        "stereo_alignment", "long_exact", "8bit_fade", "boundaries",
        "sample_io_oob", "threshold_duration", "header_nonpcm",
        "pad_edge", "same_file", "exists_guard", "odd_pad",
        "fade_after_trim", "wav_offset", "long_duration", "invalid_geometry",
        "preserve_input", "fmt18", "help_value", "chunk_before_fmt",
        "riff_size_validation", "trim_100_percent_negative", "api_guards",
        "output_path_exists", "force_write_failure", "force_symlink_output"
    };
    void (*tests[])(void) = {
        test_sample_io_roundtrip, test_negative_peak_stops_trim,
        test_8bit_centering, test_stereo_frame_alignment,
        test_long_file_sampling_path, test_8bit_fade_preserves_silence,
        test_trim_boundaries_integration, test_sample_io_oob,
        test_threshold_and_duration, test_header_rejects_nonpcm,
        test_pad_edge_cases, test_same_file_rejected,
        test_write_output_exists_guard, test_write_output_odd_pad,
        test_fade_after_trim_validation, test_wav_load_data_offset,
        test_long_duration_allowed, test_invalid_geometry_rejected,
        test_process_audio_preserves_input, test_fmt18_pcm_supported,
        test_help_not_treated_as_value, test_chunk_before_fmt,
        test_riff_size_validation, test_trim_100_percent_full_scale_negative,
        test_api_guards, test_output_path_exists,
        test_force_write_failure_preserves_output,
        test_force_preserves_symlink_output
    };
    size_t n = sizeof(tests) / sizeof(tests[0]);
    g_verbosity = VERBOSITY_QUIET; /* silence progress/log output during tests */
    for (size_t i = 0; i < n; i++) {
        int before = failures;
        tests[i]();
        printf("%s: %s\n", names[i], failures == before ? "ok" : "FAILED");
    }

    printf("trim tests: %d passed, %d failed\n", passes, failures);
    return failures == 0 ? 0 : 1;
}
