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
    if (header == NULL) {
        LOG_ERROR("Error: Invalid WAV header (null)\n");
        return 1;
    }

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

static uint16_t read_u16le(const unsigned char *bytes) {
    return (uint16_t)((uint16_t)bytes[0] | ((uint16_t)bytes[1] << 8));
}

static uint32_t read_u32le(const unsigned char *bytes) {
    return (uint32_t)bytes[0] |
           ((uint32_t)bytes[1] << 8) |
           ((uint32_t)bytes[2] << 16) |
           ((uint32_t)bytes[3] << 24);
}

/**
 * Scan RIFF chunks for the fmt and data chunks.
 *
 * RIFF does not require fmt to be the first chunk (JUNK/bext/LIST may appear
 * before it), so no fixed header offset is assumed. Only chunks inside the
 * declared RIFF chunk are parsed.
 */
static int parse_wav_chunks(FILE *file, long file_size, wav_header_t *header,
                            int32_t *data_chunk_size, long *data_offset) {
    unsigned char riff_header[12];
    int have_fmt = 0;
    int chunk_count = 0;

    if (file_size < 12) {
        LOG_ERROR("Error: Failed to read WAV header (file too small or corrupted)\n");
        return 1;
    }
    if (fseek(file, 0, SEEK_SET) != 0) {
        LOG_ERROR("Error: Failed to seek in WAV file (corrupted file?)\n");
        return 1;
    }
    if (fread(riff_header, sizeof(riff_header), 1, file) != 1) {
        LOG_ERROR("Error: Failed to read WAV header (file too small or corrupted)\n");
        return 1;
    }

    memset(header, 0, sizeof(*header));
    memcpy(header->chunk_id, riff_header, 4);
    memcpy(header->format, riff_header + 8, 4);
    if (strncmp(header->chunk_id, WAV_RIFF_ID, 4) != 0) {
        LOG_ERROR("Error: Input file is not a valid WAV file (missing RIFF header)\n");
        return 1;
    }
    if (strncmp(header->format, WAV_WAVE_ID, 4) != 0) {
        LOG_ERROR("Error: Input file is not a valid WAV file (missing WAVE format identifier)\n");
        return 1;
    }

    uint32_t riff_size = read_u32le(riff_header + 4);
    if (riff_size < 4 || riff_size > (uint32_t)INT32_MAX) {
        LOG_ERROR("Error: Invalid RIFF chunk size (%lu bytes)\n", (unsigned long)riff_size);
        return 1;
    }
    header->chunk_size = (int32_t)riff_size;
    int64_t riff_end = (int64_t)8 + (int64_t)header->chunk_size;
    if (riff_end > (int64_t)file_size) {
        LOG_ERROR("Error: RIFF chunk size (%d bytes) exceeds file size (%ld bytes)\n",
                  header->chunk_size, file_size);
        return 1;
    }

    int64_t chunk_offset = 12;
    while (chunk_offset + 8 <= riff_end) {
        unsigned char chunk_header[8];

        if (chunk_count >= MAX_WAV_CHUNKS) {
            LOG_ERROR("Error: WAV file has too many chunks (%d), possibly malformed\n",
                      MAX_WAV_CHUNKS);
            return 1;
        }
        chunk_count++;

        if (fseek(file, (long)chunk_offset, SEEK_SET) != 0) {
            LOG_ERROR("Error: Failed to seek in WAV file (corrupted file?)\n");
            return 1;
        }
        if (fread(chunk_header, sizeof(chunk_header), 1, file) != 1) {
            LOG_ERROR("Error: Failed to read WAV subchunk header (truncated file?)\n");
            return 1;
        }

        uint32_t chunk_size_u = read_u32le(chunk_header + 4);
        if (chunk_size_u > (uint32_t)INT32_MAX) {
            LOG_ERROR("Error: Invalid chunk size in WAV file (%lu bytes)\n",
                      (unsigned long)chunk_size_u);
            return 1;
        }
        int32_t chunk_size = (int32_t)chunk_size_u;
        int64_t payload_offset = chunk_offset + 8;
        int64_t payload_end = payload_offset + chunk_size;
        if (payload_end > riff_end) {
            LOG_ERROR("Error: Chunk '%.4s' (%d bytes) extends beyond the RIFF chunk\n",
                      chunk_header, chunk_size);
            return 1;
        }

        if (memcmp(chunk_header, WAV_FMT_ID, 4) == 0) {
            unsigned char fmt_payload[18];
            uint32_t sample_rate;
            uint32_t byte_rate;

            if (have_fmt) {
                LOG_ERROR("Error: WAV file contains more than one fmt chunk\n");
                return 1;
            }
            if (chunk_size != 16 && chunk_size != 18) {
                LOG_ERROR("Error: Unsupported WAV fmt chunk size (%d, expected 16 or 18 for PCM)\n",
                          chunk_size);
                LOG_ERROR("       Only uncompressed PCM WAV files are supported\n");
                return 1;
            }
            if (fread(fmt_payload, (size_t)chunk_size, 1, file) != 1) {
                LOG_ERROR("Error: Failed to read WAV fmt chunk (truncated file?)\n");
                return 1;
            }

            memcpy(header->subchunk1_id, WAV_FMT_ID, 4);
            header->subchunk1_size = chunk_size;
            header->audio_format = (int16_t)read_u16le(fmt_payload);
            header->num_channels = (int16_t)read_u16le(fmt_payload + 2);
            sample_rate = read_u32le(fmt_payload + 4);
            byte_rate = read_u32le(fmt_payload + 8);
            header->block_align = (int16_t)read_u16le(fmt_payload + 12);
            header->bits_per_sample = (int16_t)read_u16le(fmt_payload + 14);
            if (sample_rate > (uint32_t)INT32_MAX || byte_rate > (uint32_t)INT32_MAX) {
                LOG_ERROR("Error: Invalid WAV fmt chunk fields (value too large)\n");
                return 1;
            }
            header->sample_rate = (int32_t)sample_rate;
            header->byte_rate = (int32_t)byte_rate;

            if (validate_wav_header(header) != 0) {
                return 1;
            }
            have_fmt = 1;
        } else if (memcmp(chunk_header, WAV_DATA_ID, 4) == 0) {
            if (!have_fmt) {
                LOG_ERROR("Error: Input file is not a valid WAV file (missing fmt chunk before data)\n");
                return 1;
            }
            *data_chunk_size = chunk_size;
            *data_offset = (long)payload_offset;
            return 0;
        }

        /* Chunks are word-aligned: an odd payload is followed by a pad byte. */
        chunk_offset = payload_end + (chunk_size & 1);
        if (chunk_offset > riff_end) {
            chunk_offset = riff_end;
        }
    }

    if (!have_fmt) {
        LOG_ERROR("Error: Input file is not a valid WAV file (missing fmt chunk)\n");
    } else {
        LOG_ERROR("Error: WAV file is corrupted (no data chunk found before end of file)\n");
    }
    return 1;
}

int skip_to_data_chunk(FILE *file, const wav_header_t *header,
                       long file_size, int32_t *data_chunk_size) {
    wav_header_t parsed;
    long data_offset;

    if (file == NULL || header == NULL || data_chunk_size == NULL) {
        LOG_ERROR("Error: Invalid arguments while reading WAV file\n");
        return 1;
    }
    if (parse_wav_chunks(file, file_size, &parsed, data_chunk_size,
                         &data_offset) != 0) {
        return 1;
    }
    if (fseek(file, data_offset, SEEK_SET) != 0) {
        LOG_ERROR("Error: Failed to seek to audio data (corrupted file?)\n");
        return 1;
    }
    return 0;
}

/* ============================================================================
 * Path Resolution
 * ============================================================================ */

char *get_full_path(const char *path) {
    if (path == NULL || *path == '\0') {
        return NULL;
    }
#ifdef _WIN32
    char *full_path = (char *)malloc(MAX_PATH);
    if (full_path == NULL) {
        return NULL;
    }
    {
        DWORD length = GetFullPathNameA(path, MAX_PATH, full_path, NULL);
        if (length == 0 || length >= MAX_PATH) {
            free(full_path);
            return NULL;
        }
    }
    return full_path;
#else
    return realpath(path, NULL);
#endif
}

/**
 * Test whether any directory entry exists at path, without opening it.
 *
 * This mirrors the exclusive-create overwrite guard much more closely than
 * fopen(..., "rb"): dangling symlinks and unreadable entries count as
 * existing, and opening a FIFO cannot block the dry run.
 *
 * @return 1 if the path exists, 0 if it does not, -1 if it cannot be checked
 */
int output_path_exists(const char *path) {
    if (path == NULL) {
        return -1;
    }
#ifdef _WIN32
    {
        DWORD attributes = GetFileAttributesA(path);
        DWORD error;
        if (attributes != INVALID_FILE_ATTRIBUTES) {
            return 1;
        }
        error = GetLastError();
        if (error == ERROR_FILE_NOT_FOUND || error == ERROR_PATH_NOT_FOUND) {
            return 0;
        }
        return -1;
    }
#else
    {
        struct stat entry;
        if (lstat(path, &entry) == 0) {
            return 1;
        }
        if (errno == ENOENT || errno == ENOTDIR) {
            return 0;
        }
        return -1;
    }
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

    if (ctx == NULL || header == NULL || output_data == NULL ||
        output_size == NULL || ctx->options.input_filename == NULL) {
        LOG_ERROR("Error: Invalid arguments while loading WAV file\n");
        return 1;
    }
    *output_data = NULL;
    *output_size = 0;

    /* Open input file */
    input_file = fopen(ctx->options.input_filename, "rb");
    if (input_file == NULL) {
        LOG_ERROR("Error: Cannot open input file '%s': %s\n",
                  ctx->options.input_filename, strerror(errno));
        return 1;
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

    /* Parse RIFF chunks: fmt may be preceded by other chunks (JUNK/bext/LIST),
     * and the data chunk may be preceded by chunks after fmt. */
    int32_t data_chunk_size;
    long data_offset;
    if (parse_wav_chunks(input_file, file_size, header,
                         &data_chunk_size, &data_offset) != 0) {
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
    if (fseek(input_file, data_offset, SEEK_SET) != 0) {
        LOG_ERROR("Error: Failed to seek to audio data in '%s'\n",
                  ctx->options.input_filename);
        free(data);
        data = NULL;
        goto cleanup;
    }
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

static void discard_partial_output(const audio_fader_context_t *ctx,
                                   int created_here, const char *temp_path) {
    if (temp_path != NULL) {
        remove(temp_path);
    } else if (created_here) {
        remove(ctx->options.output_filename);
    }
}

/**
 * Decide whether an existing output path should be replaced atomically.
 *
 * Only regular files and paths that do not exist yet get the temporary-file
 * treatment. Devices, FIFOs, sockets, directories, and symlinks keep their
 * previous direct-write semantics: replacing those with rename() would
 * destroy the special file or the link rather than write through it.
 */
static int force_uses_atomic_replace(const char *output_path) {
#ifdef _WIN32
    DWORD attributes = GetFileAttributesA(output_path);
    if (attributes != INVALID_FILE_ATTRIBUTES &&
        (attributes & FILE_ATTRIBUTE_REPARSE_POINT) != 0) {
        return 0;
    }
#else
    struct stat entry;
    if (lstat(output_path, &entry) == 0 && !S_ISREG(entry.st_mode)) {
        return 0;
    }
#endif
    (void)output_path;
    return 1;
}

/**
 * Open a temporary output file in the destination directory for --force.
 *
 * The destination is replaced only after the temporary file has been fully
 * written and closed, so a failed write cannot truncate an existing output.
 */
static int create_temp_output(const char *output_path, char **temp_path_out,
                              FILE **file_out) {
    static const char suffix[] = ".audiofader.tmp";
    size_t output_len = strlen(output_path);
    size_t capacity;
    char *candidate;
    unsigned int attempt;
#ifndef _WIN32
    struct stat existing;
    int preserve_mode = (stat(output_path, &existing) == 0 &&
                         S_ISREG(existing.st_mode));

    /* Renaming a temporary file only needs directory write permission. Probe
     * the destination itself so --force does not bypass a read-only file's
     * permissions that the old fopen("wb") path would have enforced. */
    if (preserve_mode) {
        int probe = open(output_path, O_WRONLY);
        if (probe < 0) {
            LOG_ERROR("Error: Cannot open output file '%s': %s\n",
                      output_path, strerror(errno));
            return 1;
        }
        close(probe);
    }
#endif

    if (output_len > SIZE_MAX - sizeof(suffix) - 32) {
        LOG_ERROR("Error: Output file name is too long\n");
        return 1;
    }
    capacity = output_len + sizeof(suffix) + 32;
    candidate = (char *)malloc(capacity);
    if (candidate == NULL) {
        LOG_ERROR("Error: Cannot allocate temporary output path (out of memory?)\n");
        return 1;
    }

    for (attempt = 0; attempt < 200; attempt++) {
        int written;
        if (attempt == 0) {
            written = snprintf(candidate, capacity, "%s%s", output_path, suffix);
        } else {
            written = snprintf(candidate, capacity, "%s%s.%u",
                               output_path, suffix, attempt);
        }
        if (written < 0 || (size_t)written >= capacity) {
            LOG_ERROR("Error: Output file name is too long\n");
            free(candidate);
            return 1;
        }

#ifdef _WIN32
        if (output_path_exists(candidate) > 0) {
            continue;
        }
        {
            FILE *temp_file = fopen(candidate, "wb");
            if (temp_file == NULL) {
                LOG_ERROR("Error: Cannot create temporary output file '%s': %s\n",
                          candidate, strerror(errno));
                free(candidate);
                return 1;
            }
            *temp_path_out = candidate;
            *file_out = temp_file;
            return 0;
        }
#else
        {
            int fd = open(candidate, O_CREAT | O_EXCL | O_WRONLY, 0666);
            FILE *temp_file;
            if (fd < 0) {
                if (errno == EEXIST) {
                    continue;
                }
                LOG_ERROR("Error: Cannot create temporary output file '%s': %s\n",
                          candidate, strerror(errno));
                free(candidate);
                return 1;
            }
            if (preserve_mode) {
                (void)fchmod(fd, existing.st_mode & 0777);
            }
            temp_file = fdopen(fd, "wb");
            if (temp_file == NULL) {
                int saved_errno = errno;
                close(fd);
                remove(candidate);
                LOG_ERROR("Error: Cannot open temporary output file '%s': %s\n",
                          candidate, strerror(saved_errno));
                free(candidate);
                return 1;
            }
            *temp_path_out = candidate;
            *file_out = temp_file;
            return 0;
        }
#endif
    }

    LOG_ERROR("Error: Cannot create a temporary output file for '%s'\n", output_path);
    free(candidate);
    return 1;
}

static int replace_output_file(const char *temp_path, const char *output_path) {
#ifdef _WIN32
    if (!MoveFileExA(temp_path, output_path,
                     MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH)) {
        DWORD error = GetLastError();
        LOG_ERROR("Error: Failed to replace output file '%s' (Windows error %lu)\n",
                  output_path, (unsigned long)error);
        return 1;
    }
#else
    if (rename(temp_path, output_path) != 0) {
        int saved_errno = errno;
        LOG_ERROR("Error: Failed to replace output file '%s': %s\n",
                  output_path, strerror(saved_errno));
        return 1;
    }
#endif
    return 0;
}

int write_output(audio_fader_context_t *ctx, wav_header_t *header,
                 const unsigned char *data, int data_size) {
    FILE *output_file = NULL;
    char *temp_path = NULL;
    int created_here = 0;

    if (ctx == NULL || header == NULL || ctx->options.output_filename == NULL) {
        LOG_ERROR("Error: Invalid arguments while writing output\n");
        return 1;
    }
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
        int exists = output_path_exists(ctx->options.output_filename);
        if (exists != 0) {
            if (exists > 0) {
                LOG_ERROR("Error: Output file '%s' already exists\n",
                          ctx->options.output_filename);
                LOG_ERROR("       Use --force to overwrite existing files\n");
            } else {
                LOG_ERROR("Error: Cannot access output file '%s'\n",
                          ctx->options.output_filename);
            }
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
        if (force_uses_atomic_replace(ctx->options.output_filename)) {
            if (create_temp_output(ctx->options.output_filename, &temp_path,
                                   &output_file) != 0) {
                return 1;
            }
        } else {
            output_file = fopen(ctx->options.output_filename, "wb");
            if (output_file == NULL) {
                LOG_ERROR("Error: Cannot open output file '%s': %s\n",
                          ctx->options.output_filename, strerror(errno));
                return 1;
            }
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
        discard_partial_output(ctx, created_here, temp_path);
        free(temp_path);
        return 1;
    }

    /* Write audio data (data_size > 0 validated above) */
    if (fwrite(data, (size_t)data_size, 1, output_file) != 1) {
        LOG_ERROR("Error: Failed to write audio data to '%s' (%d bytes)\n",
                  ctx->options.output_filename, data_size);
        fclose(output_file);
        discard_partial_output(ctx, created_here, temp_path);
        free(temp_path);
        return 1;
    }

    /* RIFF chunks are word-aligned: pad odd-sized data payloads. */
    if (pad_byte) {
        unsigned char pad = 0;
        if (fwrite(&pad, 1, 1, output_file) != 1) {
            LOG_ERROR("Error: Failed to write WAV padding byte to '%s'\n",
                      ctx->options.output_filename);
            fclose(output_file);
            discard_partial_output(ctx, created_here, temp_path);
            free(temp_path);
            return 1;
        }
    }

    if (fclose(output_file) != 0) {
        LOG_ERROR("Error: Failed to finalize output file '%s': %s\n",
                  ctx->options.output_filename, strerror(errno));
        discard_partial_output(ctx, created_here, temp_path);
        free(temp_path);
        return 1;
    }

    if (temp_path != NULL) {
        if (replace_output_file(temp_path, ctx->options.output_filename) != 0) {
            remove(temp_path);
            free(temp_path);
            return 1;
        }
    }
    free(temp_path);
    return 0;
}
