/*
 * AudioFader - WAV File I/O Module
 *
 * Functions for reading, writing, and validating WAV files.
 *
 * Copyright (c) 2020-2026 Jens Sandalgaard
 * Licensed under MIT License
 */

/* Ensure realpath(path, NULL) is declared even when built without the
 * Makefile's -D_POSIX_C_SOURCE/-D_XOPEN_SOURCE flags (bare `gcc *.c`).
 * glibc exposes the NULL-argument extension only with _XOPEN_SOURCE>=700.
 * Must precede all system headers (pulled in via common.h). */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#ifndef _XOPEN_SOURCE
#define _XOPEN_SOURCE 700
#endif

#include "wav_io.h"

#ifndef _WIN32
#include <fcntl.h>
#include <unistd.h>
#endif

/* WAV output header is always the canonical 44-byte form (16-byte PCM fmt
 * chunk). PCM files whose fmt chunk is 18 bytes (cbSize field present) are
 * accepted on input and normalized to 16 bytes when loaded. */
typedef char wav_header_size_check[(sizeof(wav_header_t) == 44) ? 1 : -1];

/* ============================================================================
 * Header Validation
 * ============================================================================ */

int validate_wav_header(const wav_header_t *header) {
    if (strncmp(header->chunk_id, WAV_RIFF_ID, 4) != 0) {
        LOG_ERROR("Error: Input file is not a valid WAV file (missing RIFF header)\n");
        return 1;
    }

    if (strncmp(header->format, WAV_WAVE_ID, 4) != 0) {
        LOG_ERROR("Error: Input file is not a valid WAV file (missing WAVE format identifier)\n");
        return 1;
    }

    if (strncmp(header->subchunk1_id, WAV_FMT_ID, 4) != 0) {
        LOG_ERROR("Error: Input file is not a valid WAV file (missing fmt chunk)\n");
        return 1;
    }

    /* Only uncompressed PCM is supported. PCM fmt chunks of 16 bytes and
     * 18 bytes (with a cbSize field) are accepted; larger extended-fmt,
     * float and ADPCM files would otherwise be misparsed as PCM garbage. */
    if (header->subchunk1_size != 16 && header->subchunk1_size != 18) {
        LOG_ERROR("Error: Unsupported WAV fmt chunk size (%d, expected 16 or 18 for PCM)\n",
                  header->subchunk1_size);
        LOG_ERROR("       Only uncompressed PCM WAV files are supported\n");
        return 1;
    }

    if (header->audio_format != 1) {
        LOG_ERROR("Error: Unsupported WAV audio format (%d, only PCM format 1 is supported)\n",
                  header->audio_format);
        return 1;
    }

    /* FIX #1: Add sample_rate bounds checking */
    if (header->sample_rate < MIN_SAMPLE_RATE || header->sample_rate > MAX_SAMPLE_RATE) {
        LOG_ERROR("Error: Sample rate %d Hz is outside supported range (%d-%d Hz)\n",
                  header->sample_rate, MIN_SAMPLE_RATE, MAX_SAMPLE_RATE);
        return 1;
    }

    if (header->bits_per_sample != 8 && header->bits_per_sample != 16 &&
        header->bits_per_sample != 24 && header->bits_per_sample != 32) {
        LOG_ERROR("Error: Unsupported bit depth (%d bits per sample)\n", header->bits_per_sample);
        LOG_ERROR("       Supported: 8, 16, 24, or 32 bits per sample\n");
        return 1;
    }

    if (header->num_channels != 1 && header->num_channels != 2) {
        LOG_ERROR("Error: Unsupported channel count (%d channels)\n", header->num_channels);
        LOG_ERROR("       Supported: mono (1) or stereo (2)\n");
        return 1;
    }

    /* Cross-check derived fields against header claims */
    {
        int bytes_per_sample = header->bits_per_sample / 8;
        int expected_block_align = header->num_channels * bytes_per_sample;
        int32_t expected_byte_rate = (int32_t)((int64_t)header->sample_rate * expected_block_align);
        if (header->block_align != expected_block_align) {
            LOG_ERROR("Error: Invalid block align (%d, expected %d)\n",
                      header->block_align, expected_block_align);
            return 1;
        }
        if (header->byte_rate != expected_byte_rate) {
            LOG_ERROR("Error: Invalid byte rate (%d, expected %d)\n",
                      header->byte_rate, expected_byte_rate);
            return 1;
        }
    }

    return 0;
}

/* ============================================================================
 * Chunk Navigation
 * ============================================================================ */

int skip_to_data_chunk(FILE *file, const wav_header_t *header,
                       long file_size, int32_t *data_chunk_size) {
    if (file == NULL || header == NULL || data_chunk_size == NULL) {
        LOG_ERROR("Error: Invalid arguments while reading WAV file\n");
        return 1;
    }

    /* Locate the first chunk after the fmt chunk. Deriving the offset from
     * the fmt payload size (16 or 18 bytes) keeps 18-byte PCM fmt chunks and
     * odd-sized chunk padding aligned. */
    int fmt_total = (int)header->subchunk1_size;
    int fmt_pad = fmt_total & 1;
    int chunk_offset;
    if (fmt_total < 0 ||
        !safe_add_int(fmt_total, fmt_pad, &fmt_total) ||
        !safe_add_int(fmt_total, (int)sizeof(sub_chunk_header_t), &fmt_total) ||
        !safe_add_int(fmt_total, 12, &chunk_offset)) {
        LOG_ERROR("Error: WAV file has invalid chunk sizes (integer overflow detected)\n");
        return 1;
    }

    sub_chunk_header_t subchunk_header;
    int chunk_count = 0;  /* FIX #7: Add chunk count limit */

    while (chunk_count < MAX_WAV_CHUNKS) {
        chunk_count++;

        if (fseek(file, chunk_offset, SEEK_SET) != 0) {
            LOG_ERROR("Error: Failed to seek in WAV file (corrupted file?)\n");
            return 1;
        }

        if (fread(&subchunk_header, sizeof(sub_chunk_header_t), 1, file) != 1) {
            LOG_ERROR("Error: Failed to read WAV subchunk header (truncated file?)\n");
            return 1;
        }

        *data_chunk_size = subchunk_header.subchunk_size;

        /* The chunk payload must fit in the remaining file. */
        if (*data_chunk_size < 0 ||
            (int64_t)*data_chunk_size >
                (int64_t)file_size - ((int64_t)chunk_offset + 8)) {
            LOG_ERROR("Error: Invalid chunk size in WAV file (%d bytes, file size: %ld bytes)\n",
                      *data_chunk_size, file_size);
            return 1;
        }

        if (strncmp(subchunk_header.subchunk_id, WAV_DATA_ID, 4) == 0) {
            return 0;  /* Found data chunk */
        }

        /* Safely calculate next chunk position (word-aligned: odd payload + 1 pad byte) */
        int next_offset;
        int payload_padded = *data_chunk_size;
        int pad = (payload_padded & 1);
        if (!safe_add_int(payload_padded, pad, &payload_padded) ||
            !safe_add_int(payload_padded, (int)sizeof(sub_chunk_header_t), &next_offset) ||
            !safe_add_int(chunk_offset, next_offset, &chunk_offset)) {
            LOG_ERROR("Error: WAV file has invalid chunk sizes (integer overflow detected)\n");
            return 1;
        }

        if (chunk_offset >= file_size || chunk_offset < 0) {
            LOG_ERROR("Error: WAV file is corrupted (no data chunk found before end of file)\n");
            return 1;
        }
    }

    /* FIX #7: Reached chunk limit */
    LOG_ERROR("Error: WAV file has too many chunks (%d), possibly malformed\n", MAX_WAV_CHUNKS);
    return 1;
}

/* ============================================================================
 * Path Resolution
 * ============================================================================ */

char *get_full_path(const char *path) {
#ifdef _WIN32
    char *full_path = (char *)malloc(MAX_PATH);
    if (full_path == NULL) {
        return NULL;
    }
    if (GetFullPathName(path, MAX_PATH, full_path, NULL) == 0) {
        free(full_path);
        return NULL;
    }
    return full_path;
#else
    return realpath(path, NULL);
#endif
}

/* ============================================================================
 * File Loading
 * ============================================================================ */

int load_wav_file(audio_fader_context_t *ctx, wav_header_t *header,
                  unsigned char **output_data, int *output_size) {
    FILE *input_file = NULL;
    unsigned char *data = NULL;
    int result = 1;  /* Default to error */

    /* Open input file */
    input_file = fopen(ctx->options.input_filename, "rb");
    if (input_file == NULL) {
        LOG_ERROR("Error: Cannot open input file '%s': %s\n",
                  ctx->options.input_filename, strerror(errno));
        return 1;
    }

    /* Read header */
    if (fread(header, sizeof(wav_header_t), 1, input_file) != 1) {
        LOG_ERROR("Error: Failed to read WAV header from '%s' (file too small or corrupted)\n",
                  ctx->options.input_filename);
        goto cleanup;
    }

    /* Get file size using fseek/ftell (portable) */
    if (fseek(input_file, 0, SEEK_END) != 0) {
        LOG_ERROR("Error: Failed to seek in '%s': %s\n",
                  ctx->options.input_filename, strerror(errno));
        goto cleanup;
    }
    long file_size = ftell(input_file);
    if (file_size < 0) {
        LOG_ERROR("Error: Failed to get file size for '%s': %s\n",
                  ctx->options.input_filename, strerror(errno));
        goto cleanup;
    }
    rewind(input_file);

    /* Validate header */
    if (validate_wav_header(header) != 0) {
        goto cleanup;
    }

    /* Skip to data chunk */
    int32_t data_chunk_size;
    if (skip_to_data_chunk(input_file, header, file_size, &data_chunk_size) != 0) {
        goto cleanup;
    }

    /* Validate data chunk size before allocation.
     * NOTE: values >= 2 GiB would wrap to negative int32 on disk and are
     * already rejected by the <= 0 branch below. */
    if (data_chunk_size <= 0) {
        LOG_ERROR("Error: Invalid audio data size (%d bytes) in '%s'\n",
                  data_chunk_size, ctx->options.input_filename);
        goto cleanup;
    }
    if ((int64_t)data_chunk_size > MAX_AUDIO_SIZE) {
        LOG_ERROR("Error: Audio data size (%d bytes) exceeds maximum allowed (%lld bytes)\n",
                  data_chunk_size, (long long)MAX_AUDIO_SIZE);
        LOG_ERROR("       File: %s\n", ctx->options.input_filename);
        goto cleanup;
    }
    if ((int64_t)data_chunk_size > (int64_t)file_size) {
        LOG_ERROR("Error: Audio data size (%d bytes) exceeds file size (%ld bytes)\n",
                  data_chunk_size, file_size);
        LOG_ERROR("       File: %s (possibly corrupted)\n", ctx->options.input_filename);
        goto cleanup;
    }

    /* Use the located data chunk (not the stale header fields), so files
     * with extra chunks (LIST/fact/bext) validate against real audio.
     * Normalize an accepted 18-byte PCM fmt chunk to the canonical 16-byte
     * layout written by write_output(). */
    header->subchunk2_size = data_chunk_size;
    memcpy(header->subchunk2_id, WAV_DATA_ID, 4);
    header->subchunk1_size = 16;

    /* FIX #2: Add data alignment validation */
    int frame_size = (header->bits_per_sample / 8) * header->num_channels;
    if (data_chunk_size % frame_size != 0) {
        LOG_ERROR("Error: Audio data size (%d bytes) is not aligned to frame boundary (%d bytes/frame)\n",
                  data_chunk_size, frame_size);
        LOG_ERROR("       File: %s (possibly corrupted or truncated)\n", ctx->options.input_filename);
        goto cleanup;
    }

    /* data_chunk_size > 0 here, so the size_t conversion is safe */
    data = (unsigned char *)malloc((size_t)data_chunk_size);
    if (data == NULL) {
        LOG_ERROR("Error: Cannot allocate %d bytes for audio data (out of memory?)\n",
                  data_chunk_size);
        goto cleanup;
    }

    /* Read audio data */
    if (fread(data, (size_t)data_chunk_size, 1, input_file) != 1) {
        LOG_ERROR("Error: Failed to read audio data from '%s' (read error or corrupted file)\n",
                  ctx->options.input_filename);
        free(data);
        data = NULL;
        goto cleanup;
    }

    /* Success */
    *output_data = data;
    *output_size = data_chunk_size;
    result = 0;

cleanup:
    if (input_file != NULL) {
        fclose(input_file);
    }
    return result;
}

/* ============================================================================
 * File Writing
 * ============================================================================ */

static void remove_output_if_created(const audio_fader_context_t *ctx,
                                     int created_here) {
    if (created_here) {
        remove(ctx->options.output_filename);
    }
}

int write_output(audio_fader_context_t *ctx, wav_header_t *header,
                 const unsigned char *data, int data_size) {
    FILE *output_file = NULL;
    int created_here = 0;

    if (data == NULL || data_size <= 0) {
        LOG_ERROR("Error: Nothing to write (%d bytes)\n", data_size);
        return 1;
    }
    if ((int64_t)data_size > MAX_AUDIO_SIZE) {
        LOG_ERROR("Error: Audio data size (%d bytes) exceeds maximum allowed (%lld bytes)\n",
                  data_size, (long long)MAX_AUDIO_SIZE);
        return 1;
    }

    if (!ctx->options.force_overwrite) {
#ifndef _WIN32
        /* Atomic exclusive create: no TOCTOU window between check+open. */
        int fd = open(ctx->options.output_filename,
                      O_CREAT | O_EXCL | O_WRONLY, 0666);
        if (fd < 0) {
            if (errno == EEXIST) {
                LOG_ERROR("Error: Output file '%s' already exists\n",
                          ctx->options.output_filename);
                LOG_ERROR("       Use --force to overwrite existing files\n");
            } else {
                LOG_ERROR("Error: Cannot open output file '%s': %s\n",
                          ctx->options.output_filename, strerror(errno));
            }
            return 1;
        }
        output_file = fdopen(fd, "wb");
        if (output_file == NULL) {
            LOG_ERROR("Error: Cannot open output file '%s': %s\n",
                      ctx->options.output_filename, strerror(errno));
            close(fd);
            remove(ctx->options.output_filename);
            return 1;
        }
        created_here = 1;
#else
        /* Windows fallback: check-then-create (small race window). */
        FILE *test_file = fopen(ctx->options.output_filename, "rb");
        if (test_file != NULL) {
            fclose(test_file);
            LOG_ERROR("Error: Output file '%s' already exists\n", ctx->options.output_filename);
            LOG_ERROR("       Use --force to overwrite existing files\n");
            return 1;
        }

        output_file = fopen(ctx->options.output_filename, "wb");
        if (output_file == NULL) {
            LOG_ERROR("Error: Cannot open output file '%s': %s\n",
                      ctx->options.output_filename, strerror(errno));
            return 1;
        }
        created_here = 1;
#endif
    } else {
        output_file = fopen(ctx->options.output_filename, "wb");
        if (output_file == NULL) {
            LOG_ERROR("Error: Cannot open output file '%s': %s\n",
                      ctx->options.output_filename, strerror(errno));
            return 1;
        }
    }

    /* Update header with new sizes */
    int pad_byte = data_size & 1;
    header->subchunk2_size = data_size;
    header->chunk_size = (int32_t)((int64_t)data_size +
                                   WAV_HEADER_EXTRA_SIZE + pad_byte);
    memcpy(header->subchunk2_id, WAV_DATA_ID, 4);

    /* Write header */
    if (fwrite(header, sizeof(wav_header_t), 1, output_file) != 1) {
        LOG_ERROR("Error: Failed to write WAV header to '%s'\n", ctx->options.output_filename);
        fclose(output_file);
        remove_output_if_created(ctx, created_here);
        return 1;
    }

    /* Write audio data (data_size > 0 validated above) */
    if (fwrite(data, (size_t)data_size, 1, output_file) != 1) {
        LOG_ERROR("Error: Failed to write audio data to '%s' (%d bytes)\n",
                  ctx->options.output_filename, data_size);
        fclose(output_file);
        remove_output_if_created(ctx, created_here);
        return 1;
    }

    /* RIFF chunks are word-aligned: pad odd-sized data payloads. */
    if (pad_byte) {
        unsigned char pad = 0;
        if (fwrite(&pad, 1, 1, output_file) != 1) {
            LOG_ERROR("Error: Failed to write WAV padding byte to '%s'\n",
                      ctx->options.output_filename);
            fclose(output_file);
            remove_output_if_created(ctx, created_here);
            return 1;
        }
    }

    if (fclose(output_file) != 0) {
        LOG_ERROR("Error: Failed to finalize output file '%s': %s\n",
                  ctx->options.output_filename, strerror(errno));
        remove_output_if_created(ctx, created_here);
        return 1;
    }
    return 0;
}
