/*
 * AudioFader - Common Definitions
 *
 * Shared types, constants, and macros used across all modules.
 *
 * Copyright (c) 2020-2026 Jens Sandalgaard
 * Licensed under MIT License
 */

#ifndef AUDIOFADER_COMMON_H
#define AUDIOFADER_COMMON_H

#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifdef _WIN32
    #include <windows.h>
    #ifdef _MSC_VER
        #define strcasecmp _stricmp
    #endif
#else
    #include <stdlib.h>
    #include <strings.h>
    #include <sys/stat.h>
#endif

/* ============================================================================
 * Version Information
 * ============================================================================ */

#define AUDIOFADER_VERSION "1.0.4"
#define AUDIOFADER_COPYRIGHT "Copyright 2021-2026 iEns Labs"

/* ============================================================================
 * Constants
 * ============================================================================ */

/* Maximum duration in milliseconds accepted for individual fade/pad options */
#define MAX_DURATION_MS 10000000
#define MAX_TRIM_PERCENT 100.0
#define MIN_ARGC 3
/* Maximum audio payload in bytes. Fits in int32_t so the
 * "(int64_t)size > MAX_AUDIO_SIZE" check stays live: the on-disk
 * chunk-size field is a signed 32-bit value (max INT_MAX), and a
 * 2*1024^3 limit would make that comparison always-false (dead code).
 * ~2 GiB intent preserved with headroom for header + alignment. */
#define MAX_AUDIO_SIZE ((int64_t)INT_MAX - 4096)

/* Sample max values for each bit depth */
#define INT8_MAX_SAMPLE 0x7F
#define INT16_MAX_SAMPLE 0x7FFF
#define INT24_MAX_SAMPLE 0x7FFFFF
#define INT32_MAX_SAMPLE 0x7FFFFFFF

/* Maximum sample magnitude for each supported PCM bit depth. 16/24-bit
 * minimum samples have one more unit of magnitude than the corresponding
 * positive maximum; 32-bit uses INT32_MAX_SAMPLE because 2147483648 does
 * not fit in int32_t and sample_magnitude() clamps INT32_MIN to INT32_MAX. */
#define INT8_MAX_MAGNITUDE 128
#define INT16_MAX_MAGNITUDE 32768
#define INT24_MAX_MAGNITUDE 8388608

/* WAV file format identifiers */
#define WAV_RIFF_ID "RIFF"
#define WAV_WAVE_ID "WAVE"
#define WAV_FMT_ID "fmt "
#define WAV_DATA_ID "data"
#define WAV_HEADER_EXTRA_SIZE 36

/* Fade direction constants */
#define FADE_DIRECTION_IN 0
#define FADE_DIRECTION_OUT 1

/* Fade curve types */
#define FADE_CURVE_LINEAR 0
#define FADE_CURVE_BEZIER 1
#define FADE_CURVE_LOGARITHMIC 2
#define NUM_FADE_CURVES 3

/* Trim scan constants (kept for API compat; trim is now always an
 * exact linear scan — see audio_processing.c — so these are unused). */
#define TRIM_OPTIMIZATION_THRESHOLD_SECONDS 10
#define TRIM_SAMPLING_DIVISOR 10  /* Check every 1/10th second */

/* Maximum number of WAV chunks to scan (prevents malformed file DoS) */
#define MAX_WAV_CHUNKS 100

/* Minimum sample rate and maximum supported */
#define MIN_SAMPLE_RATE 8000
#define MAX_SAMPLE_RATE 192000

/* ============================================================================
 * Type Definitions
 * ============================================================================ */

/* WAV file header structure */
typedef struct {
    char chunk_id[4];
    int32_t chunk_size;
    char format[4];
    char subchunk1_id[4];
    int32_t subchunk1_size;
    int16_t audio_format;
    int16_t num_channels;
    int32_t sample_rate;
    int32_t byte_rate;
    int16_t block_align;
    int16_t bits_per_sample;
    char subchunk2_id[4];
    int32_t subchunk2_size;
} wav_header_t;

/* Subchunk header structure */
typedef struct {
    char subchunk_id[4];
    int32_t subchunk_size;
} sub_chunk_header_t;

/* Verbosity levels */
typedef enum {
    VERBOSITY_QUIET = 0,   /* Errors only */
    VERBOSITY_NORMAL = 1,  /* Default behavior */
    VERBOSITY_VERBOSE = 2  /* Debug information */
} verbosity_level_t;

/* Command-line options */
typedef struct {
    const char *input_filename;   /* Original from argv (not owned) */
    const char *output_filename;  /* Original from argv (not owned) */
    char *input_path_resolved;    /* Heap-allocated full path (owned, must free) */
    char *output_path_resolved;   /* Heap-allocated full path (owned, must free) */
    int fade_curve;
    int fade_in;
    int fade_out;
    double trim_start;
    double trim_end;
    int pad_start;
    int pad_end;
    int force_overwrite;          /* Allow overwriting existing files */
    int dry_run;                  /* Preview mode - don't write output */
    verbosity_level_t verbosity;  /* Output verbosity level */
} options_t;

/* Progress tracker for large file processing */
typedef struct {
    clock_t start_time;
    int total_steps;
    int current_step;
} progress_tracker_t;

/* Application context */
typedef struct {
    options_t options;
} audio_fader_context_t;

/* ============================================================================
 * Global Variables (declared extern, defined in ui.c)
 * ============================================================================ */

extern verbosity_level_t g_verbosity;

/* Non-zero while progress_update() has left an unterminated status line on
 * stderr. Logging macros close that line before writing an error/warning. */
extern int g_progress_active;

/* Fade curve names */
extern const char *FADE_CURVE_NAMES[];

/* ============================================================================
 * Logging Macros
 * ============================================================================ */

#define LOG_ERROR(...) do { \
    if (g_progress_active) { \
        fputc('\n', stderr); \
        g_progress_active = 0; \
    } \
    fprintf(stderr, __VA_ARGS__); \
} while(0)

#define LOG_WARN(...) do { \
    if (g_verbosity >= VERBOSITY_NORMAL) { \
        if (g_progress_active) { \
            fputc('\n', stderr); \
            g_progress_active = 0; \
        } \
        fprintf(stderr, "Warning: " __VA_ARGS__); \
    } \
} while(0)

#define LOG_INFO(...) do { \
    if (g_verbosity >= VERBOSITY_NORMAL) \
        printf(__VA_ARGS__); \
} while(0)

#define LOG_VERBOSE(...) do { \
    if (g_verbosity >= VERBOSITY_VERBOSE) \
        printf(__VA_ARGS__); \
} while(0)

/* ============================================================================
 * Utility Functions
 * ============================================================================ */

/**
 * Safely add two integers, detecting overflow.
 *
 * @param a First integer
 * @param b Second integer
 * @param result Pointer to store result
 * @return 1 on success, 0 if overflow would occur
 */
static inline int safe_add_int(int a, int b, int *result) {
    if (b > 0 && a > INT_MAX - b) {
        return 0;  /* Overflow */
    }
    if (b < 0 && a < INT_MIN - b) {
        return 0;  /* Underflow */
    }
    *result = a + b;
    return 1;
}

/**
 * Safely multiply two integers, detecting overflow.
 *
 * @param a First integer
 * @param b Second integer
 * @param result Pointer to store result
 * @return 1 on success, 0 if overflow/underflow would occur
 */
static inline int safe_mul_int(int a, int b, int *result) {
    int64_t wide = (int64_t)a * (int64_t)b;
    if (wide > INT_MAX || wide < INT_MIN) {
        return 0;
    }
    *result = (int)wide;
    return 1;
}

/**
 * Get the path separator character for this platform.
 *
 * @return Path separator ('\\' for Windows, '/' for Unix)
 */
static inline char get_path_separator(void) {
#ifdef _WIN32
    return '\\';
#else
    return '/';
#endif
}

/**
 * Get the program name from argv[0].
 *
 * @param argv0 The argv[0] value
 * @return Pointer to program name within argv0 string (not a copy)
 */
static inline const char *get_program_name(const char *argv0) {
    char separator;
    const char *name;
    if (argv0 == NULL || *argv0 == '\0') {
        return "audiofader";
    }
    separator = get_path_separator();
    name = strrchr(argv0, separator);
    return (name != NULL) ? name + 1 : argv0;
}

#endif /* AUDIOFADER_COMMON_H */
