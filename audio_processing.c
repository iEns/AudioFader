/*
 * AudioFader - Audio Processing Module
 *
 * Functions for trimming, fading, and padding audio data.
 *
 * Copyright (c) 2020-2026 Jens Sandalgaard
 * Licensed under MIT License
 */

#include "audio_processing.h"

#include <math.h>

/* ============================================================================
 * Sample I/O Functions
 * ============================================================================ */

int32_t read_sample(const unsigned char *buffer, int index,
                    int bytes_per_sample, int buffer_size) {
    if (buffer == NULL || index < 0 || bytes_per_sample < 1 ||
        bytes_per_sample > 4) {
        return 0;
    }

    /* 64-bit offset so index * bytes_per_sample cannot overflow before
     * the bounds check. */
    int64_t byte_offset = (int64_t)index * bytes_per_sample;
    if (byte_offset + bytes_per_sample > (int64_t)buffer_size) {
        return 0;  /* Out of bounds */
    }

    const unsigned char *ptr = buffer + (size_t)byte_offset;
    int32_t sample = 0;

    switch (bytes_per_sample) {
        case 1:
            sample = *ptr;
            break;
        case 2: {
            /* Explicit unsigned composition: avoids implementation-defined
             * out-of-range cast on platforms with 16-bit int. */
            uint32_t u = (uint32_t)ptr[0] | ((uint32_t)ptr[1] << 8);
            sample = (u >= 0x8000u) ? (int32_t)(u - 0x10000u) : (int32_t)u;
            break;
        }
        case 3: {
            /* Portable 24-bit little-endian sign extension (no GCC bitfield). */
            int32_t v = (int32_t)((uint32_t)ptr[0] |
                                  ((uint32_t)ptr[1] << 8) |
                                  ((uint32_t)ptr[2] << 16));
            if (v & 0x00800000) {
                v |= (int32_t)(~0x00FFFFFF);
            }
            sample = v;
            break;
        }
        case 4: {
            /* Explicit little-endian decode: host-endian independent. */
            uint32_t u = (uint32_t)ptr[0] |
                         ((uint32_t)ptr[1] << 8) |
                         ((uint32_t)ptr[2] << 16) |
                         ((uint32_t)ptr[3] << 24);
            sample = (int32_t)u;
            break;
        }
        default:
            return 0;
    }

    return sample;
}

int write_sample(unsigned char *buffer, int index, int bytes_per_sample,
                 int buffer_size, int32_t value) {
    if (buffer == NULL || index < 0 || bytes_per_sample < 1 ||
        bytes_per_sample > 4) {
        return 0;
    }

    /* 64-bit offset so index * bytes_per_sample cannot overflow before
     * the bounds check. */
    int64_t byte_offset = (int64_t)index * bytes_per_sample;
    if (byte_offset + bytes_per_sample > (int64_t)buffer_size) {
        return 0;  /* Out of bounds */
    }

    unsigned char *ptr = buffer + (size_t)byte_offset;

    switch (bytes_per_sample) {
        case 1:
            *ptr = (unsigned char)value;
            break;
        case 2:
            ptr[0] = (unsigned char)(value & 0xFF);
            ptr[1] = (unsigned char)((value >> 8) & 0xFF);
            break;
        case 3:
            ptr[0] = (unsigned char)(value & 0xFF);
            ptr[1] = (unsigned char)((value >> 8) & 0xFF);
            ptr[2] = (unsigned char)((value >> 16) & 0xFF);
            break;
        case 4: {
            /* Explicit little-endian encode: host-endian independent. */
            uint32_t u = (uint32_t)value;
            ptr[0] = (unsigned char)(u & 0xFFu);
            ptr[1] = (unsigned char)((u >> 8) & 0xFFu);
            ptr[2] = (unsigned char)((u >> 16) & 0xFFu);
            ptr[3] = (unsigned char)((u >> 24) & 0xFFu);
            break;
        }
        default:
            return 0;
    }

    return 1;  /* Success */
}

int32_t calculate_threshold(int bytes_per_sample, double threshold_percent) {
    int32_t max_value = 0;

    switch (bytes_per_sample) {
        /* 8-bit PCM is unsigned around silence 128: magnitude range is
         * 0..128 (sample 0 -> |-128|), not 0..127. */
        case 1: max_value = INT8_MAX_MAGNITUDE; break;
        /* 16/24-bit minimum samples have magnitude 2^15 / 2^23. Using the
         * positive maximum here would leave negative full-scale samples
         * above a 100% trim threshold. */
        case 2: max_value = INT16_MAX_MAGNITUDE; break;
        case 3: max_value = INT24_MAX_MAGNITUDE; break;
        case 4: max_value = INT32_MAX_SAMPLE; break;
    }

    return (int32_t)((double)max_value * threshold_percent / 100.0);
}

int duration_to_samples(int duration_ms, int sample_rate) {
    if (duration_ms < 0 || sample_rate <= 0) {
        LOG_ERROR("Error: Invalid duration (%d ms) or sample rate (%d Hz)\n",
                  duration_ms, sample_rate);
        return -1;
    }

    /* Use 64-bit arithmetic to detect overflow */
    int64_t samples = ((int64_t)duration_ms * sample_rate) / 1000;

    if (samples > INT_MAX) {
        LOG_ERROR("Error: Duration too long for sample rate (%d ms at %d Hz)\n",
                  duration_ms, sample_rate);
        return -1;
    }

    return (int)samples;
}

/* ============================================================================
 * Trim Boundary Detection
 * ============================================================================ */

/**
 * Magnitude of a sample for silence detection.
 *
 * Signed formats (16/24/32-bit): absolute value (INT32_MIN-safe).
 * Unsigned 8-bit PCM: distance from silence center (128).
 */
static int32_t sample_magnitude(int32_t sample, int bytes_per_sample) {
    if (bytes_per_sample == 1) {
        int32_t centered = sample - 128;
        return centered < 0 ? -centered : centered;
    }
    if (sample == INT32_MIN) {
        return INT32_MAX;
    }
    return sample < 0 ? -sample : sample;
}

/**
 * Round a sample index down to its channel-frame start.
 */
static int align_frame_start(int index, int num_channels) {
    return index - (index % num_channels);
}

/**
 * Round a sample index up to the exclusive end of its channel frame.
 * Result is clamped to total_samples by the caller.
 */
static int align_frame_end_exclusive(int index, int num_channels, int total_samples) {
    int end = align_frame_start(index, num_channels) + num_channels;
    return end > total_samples ? total_samples : end;
}

int find_first_above_threshold(const unsigned char *buffer, int buffer_size,
                               int total_samples, int bytes_per_sample,
                               int32_t threshold, int sample_rate,
                               int num_channels) {
    /* Exactness over speed (per review decision): always a linear scan so
     * single-sample peaks are never missed. A 2 GiB 8-bit file is ~2B
     * iterations worst-case — acceptable for a CLI batch tool. */
    (void)sample_rate;
    if (buffer == NULL || total_samples <= 0 || num_channels <= 0) {
        return -1;
    }
    for (int i = 0; i < total_samples; i++) {
        int32_t sample = read_sample(buffer, i, bytes_per_sample, buffer_size);
        if (sample_magnitude(sample, bytes_per_sample) > threshold) {
            /* Align to channel boundary */
            return align_frame_start(i, num_channels);
        }
    }
    return -1;
}

int find_last_above_threshold(const unsigned char *buffer, int buffer_size,
                              int total_samples, int bytes_per_sample,
                              int32_t threshold, int sample_rate,
                              int num_channels) {
    /* Exact linear scan from the end (see find_first_above_threshold). */
    (void)sample_rate;
    if (buffer == NULL || total_samples <= 0 || num_channels <= 0) {
        return -1;
    }
    for (int i = total_samples - 1; i >= 0; i--) {
        int32_t sample = read_sample(buffer, i, bytes_per_sample, buffer_size);
        if (sample_magnitude(sample, bytes_per_sample) > threshold) {
            /* Exclusive end of the frame containing the last loud sample */
            return align_frame_end_exclusive(i, num_channels, total_samples);
        }
    }
    return -1;
}

int find_trim_boundaries(const wav_header_t *header,
                         const unsigned char *buffer, int buffer_size,
                         double trim_start_percent, double trim_end_percent,
                         int *first_sample_index, int *last_sample_index) {
    int bytes_per_sample;
    int total_samples;

    if (header == NULL || buffer == NULL || first_sample_index == NULL ||
        last_sample_index == NULL || buffer_size <= 0 ||
        (header->bits_per_sample != 8 && header->bits_per_sample != 16 &&
         header->bits_per_sample != 24 && header->bits_per_sample != 32) ||
        (header->num_channels != 1 && header->num_channels != 2) ||
        header->sample_rate <= 0 ||
        !isfinite(trim_start_percent) || !isfinite(trim_end_percent) ||
        trim_start_percent < 0 || trim_start_percent > MAX_TRIM_PERCENT ||
        trim_end_percent < 0 || trim_end_percent > MAX_TRIM_PERCENT) {
        LOG_ERROR("Error: Invalid arguments for trim detection\n");
        return 1;
    }

    bytes_per_sample = header->bits_per_sample / 8;
    if (buffer_size % (bytes_per_sample * header->num_channels) != 0) {
        LOG_ERROR("Error: Audio data is not aligned to frame boundaries\n");
        return 1;
    }
    total_samples = buffer_size / bytes_per_sample;

    *first_sample_index = 0;
    *last_sample_index = total_samples;

    /* Find first sample above threshold */
    if (trim_start_percent > 0) {
        int32_t threshold = calculate_threshold(bytes_per_sample, trim_start_percent);
        int first = find_first_above_threshold(buffer, buffer_size, total_samples,
                                               bytes_per_sample, threshold,
                                               header->sample_rate,
                                               header->num_channels);
        /* No sample above threshold: the whole file is below the trim
         * threshold, so trimming from the start removes all of it. */
        *first_sample_index = (first < 0) ? total_samples : first;
    }

    /* Find last sample above threshold */
    if (trim_end_percent > 0) {
        int32_t threshold = calculate_threshold(bytes_per_sample, trim_end_percent);
        int last = find_last_above_threshold(buffer, buffer_size, total_samples,
                                             bytes_per_sample, threshold,
                                             header->sample_rate,
                                             header->num_channels);
        /* No sample above threshold: trimming from the end removes all of it. */
        *last_sample_index = (last < 0) ? 0 : last;
    }

    return 0;
}

/* ============================================================================
 * Fade Functions
 * ============================================================================ */

double *create_fade_lut(int fade_samples, int curve_type, int direction) {
    /* FIX #3: Handle edge case where fade_samples <= 1 */
    if (fade_samples <= 1) {
        return NULL;  /* No fade needed for 0 or 1 samples */
    }
    if ((size_t)fade_samples > SIZE_MAX / sizeof(double)) {
        return NULL;  /* Allocation size would overflow size_t */
    }

    double *lut = (double *)malloc((size_t)fade_samples * sizeof(double));
    if (lut == NULL) {
        return NULL;
    }

    for (int i = 0; i < fade_samples; i++) {
        double fade_index = (double)i / (double)(fade_samples - 1);

        /* Invert for fade-out */
        if (direction == FADE_DIRECTION_OUT) {
            fade_index = 1.0 - fade_index;
        }

        /* Calculate curve value */
        switch (curve_type) {
            case FADE_CURVE_LINEAR:
                lut[i] = fade_index;
                break;
            case FADE_CURVE_BEZIER:
                lut[i] = fade_index * fade_index * (3.0 - 2.0 * fade_index);
                break;
            case FADE_CURVE_LOGARITHMIC:
                /* Simplified from fade_index / (1.0 + (1.0 - fade_index)) */
                lut[i] = fade_index / (2.0 - fade_index);
                break;
            default:
                lut[i] = fade_index;
                break;
        }
    }

    return lut;
}

int apply_fade(const wav_header_t *header, unsigned char *buffer,
               int buffer_size, int fade_duration, int direction,
               int curve_type) {
    if (header == NULL || buffer == NULL) {
        LOG_ERROR("Error: Invalid parameters for fade\n");
        return 1;
    }
    if (direction != FADE_DIRECTION_IN &&
        direction != FADE_DIRECTION_OUT) {
        LOG_ERROR("Error: Invalid fade direction (%d)\n", direction);
        return 1;
    }
    if (curve_type < 0 || curve_type >= NUM_FADE_CURVES) {
        LOG_ERROR("Error: Invalid fade curve type (%d)\n", curve_type);
        return 1;
    }

    int fade_samples = duration_to_samples(fade_duration, header->sample_rate);
    if (fade_samples < 0) {
        LOG_ERROR("Error: Fade duration calculation failed\n");
        return 1;
    }

    if ((header->bits_per_sample != 8 && header->bits_per_sample != 16 &&
         header->bits_per_sample != 24 && header->bits_per_sample != 32) ||
        (header->num_channels != 1 && header->num_channels != 2) ||
        buffer_size <= 0) {
        LOG_ERROR("Error: Invalid audio geometry for fade\n");
        return 1;
    }
    int bytes_per_sample = header->bits_per_sample / 8;
    if (buffer_size % (bytes_per_sample * header->num_channels) != 0) {
        LOG_ERROR("Error: Audio data is not aligned to frame boundaries\n");
        return 1;
    }
    int total_samples = buffer_size / bytes_per_sample;

    /* 64-bit channel multiplication: fade_samples can approach INT_MAX at
     * high sample rates, so fade_samples * num_channels may overflow int. */
    int64_t fade_wc_64 = (int64_t)fade_samples * (int64_t)header->num_channels;
    int fade_samples_with_channels;
    if (fade_wc_64 > total_samples) {
        LOG_WARN("Fade duration (%d ms) exceeds audio length, clamping to fit\n",
                 fade_duration);
        fade_samples_with_channels = total_samples;
        fade_samples = fade_samples_with_channels / header->num_channels;
    } else {
        fade_samples_with_channels = (int)fade_wc_64;
    }

    /* 0 or 1 frame: nothing to fade. This also keeps create_fade_lut's
     * (fade_samples - 1) denominator safe. */
    if (fade_samples <= 1) {
        return 0;
    }

    /* Pre-calculate fade curve lookup table - major performance optimization */
    double *fade_lut = create_fade_lut(fade_samples, curve_type, direction);
    if (fade_lut == NULL) {
        LOG_ERROR("Error: Cannot allocate fade lookup table\n");
        return 1;
    }

    int fade_start, fade_end;
    if (direction == FADE_DIRECTION_IN) {
        fade_start = 0;
        fade_end = fade_samples_with_channels;
    } else {
        fade_start = total_samples - fade_samples_with_channels;
        if (fade_start < 0) {
            fade_start = 0;  /* Clamp to buffer start */
        }
        fade_end = total_samples;
    }

    /* Apply fade using pre-calculated lookup table - no per-sample math! */
    for (int i = fade_start; i < fade_end; i++) {
        /* Look up pre-calculated fade factor from table */
        int lut_index = (i - fade_start) / header->num_channels;
        if (lut_index >= fade_samples) {
            lut_index = fade_samples - 1;  /* Safety clamp */
        }
        double fade_factor = fade_lut[lut_index];

        /* Read, apply fade, and write back */
        int32_t original_sample = read_sample(buffer, i, bytes_per_sample, buffer_size);

        /* Handle 8-bit unsigned offset (silence = 128) */
        if (bytes_per_sample == 1) {
            original_sample -= 128;
            int32_t faded_sample = (int32_t)(original_sample * fade_factor);
            if (!write_sample(buffer, i, bytes_per_sample, buffer_size,
                              faded_sample + 128)) {
                free(fade_lut);
                LOG_ERROR("Error: Failed to write faded sample\n");
                return 1;
            }
        } else {
            int32_t faded_sample = (int32_t)(original_sample * fade_factor);
            if (!write_sample(buffer, i, bytes_per_sample, buffer_size,
                              faded_sample)) {
                free(fade_lut);
                LOG_ERROR("Error: Failed to write faded sample\n");
                return 1;
            }
        }
    }

    free(fade_lut);
    return 0;
}

/* ============================================================================
 * Padding Functions
 * ============================================================================ */

unsigned char *create_padded_buffer(const unsigned char *input, int input_size,
                                    const wav_header_t *header, int pad_start_ms,
                                    int pad_end_ms, int *output_size) {
    if (header == NULL || output_size == NULL) {
        LOG_ERROR("Error: Invalid arguments for padding\n");
        return NULL;
    }
    if (input == NULL || input_size <= 0) {
        LOG_ERROR("Error: Cannot pad zero-length audio data\n");
        return NULL;
    }
    if (pad_start_ms < 0 || pad_end_ms < 0) {
        LOG_ERROR("Error: Padding duration cannot be negative\n");
        return NULL;
    }
    if ((header->num_channels != 1 && header->num_channels != 2) ||
        (header->bits_per_sample != 8 && header->bits_per_sample != 16 &&
         header->bits_per_sample != 24 && header->bits_per_sample != 32) ||
        header->sample_rate <= 0) {
        LOG_ERROR("Error: Invalid audio geometry for padding\n");
        return NULL;
    }
    int64_t frame_bytes_64 = (int64_t)header->num_channels *
                             (int64_t)(header->bits_per_sample / 8);
    if (frame_bytes_64 <= 0 || frame_bytes_64 > INT_MAX) {
        LOG_ERROR("Error: Invalid frame size for padding\n");
        return NULL;
    }
    if (input_size % (int)frame_bytes_64 != 0) {
        LOG_ERROR("Error: Audio data is not aligned to frame boundaries\n");
        return NULL;
    }

    int pad_start_samples = duration_to_samples(pad_start_ms, header->sample_rate);
    if (pad_start_samples < 0) {
        LOG_ERROR("Error: Padding start duration calculation failed (overflow at %d ms)\n",
                  pad_start_ms);
        return NULL;
    }
    /* 64-bit: pad samples (~2B) * frame bytes can exceed int range. */
    int64_t pad_start_bytes_64 = (int64_t)pad_start_samples * frame_bytes_64;
    if (pad_start_bytes_64 > INT_MAX) {
        LOG_ERROR("Error: Padding start (%d ms) is too large\n", pad_start_ms);
        return NULL;
    }

    int pad_end_samples = duration_to_samples(pad_end_ms, header->sample_rate);
    if (pad_end_samples < 0) {
        LOG_ERROR("Error: Padding end duration calculation failed (overflow at %d ms)\n",
                  pad_end_ms);
        return NULL;
    }
    int64_t pad_end_bytes_64 = (int64_t)pad_end_samples * frame_bytes_64;
    if (pad_end_bytes_64 > INT_MAX) {
        LOG_ERROR("Error: Padding end (%d ms) is too large\n", pad_end_ms);
        return NULL;
    }

    int pad_start_bytes = (int)pad_start_bytes_64;
    int pad_end_bytes = (int)pad_end_bytes_64;

    /* Check for integer overflow in output size calculation */
    int temp_size;
    if (!safe_add_int(input_size, pad_start_bytes, &temp_size) ||
        !safe_add_int(temp_size, pad_end_bytes, output_size)) {
        LOG_ERROR("Error: Total padding (%d + %d ms) would cause buffer size overflow\n",
                  pad_start_ms, pad_end_ms);
        return NULL;
    }
    if ((int64_t)*output_size > MAX_AUDIO_SIZE) {
        LOG_ERROR("Error: Padded audio size (%d bytes) exceeds maximum allowed (%lld bytes)\n",
                  *output_size, (long long)MAX_AUDIO_SIZE);
        return NULL;
    }

    /* *output_size > 0 here (input_size > 0, pads >= 0), cast is safe */
    unsigned char *padded_buffer = (unsigned char *)calloc(1, (size_t)*output_size);
    if (padded_buffer == NULL) {
        LOG_ERROR("Error: Cannot allocate %d bytes for padded buffer (out of memory?)\n",
                  *output_size);
        return NULL;
    }

    /* 8-bit PCM is unsigned: silence is 128, not 0 (calloc default). */
    if (header->bits_per_sample == 8) {
        memset(padded_buffer, 128, (size_t)*output_size);
    }

    /* Copy input data into middle of padded buffer */
    memcpy(padded_buffer + pad_start_bytes, input, (size_t)input_size);

    return padded_buffer;
}

/* ============================================================================
 * Main Processing Pipeline
 * ============================================================================ */

int validate_options_with_audio(const options_t *options, const wav_header_t *header) {
    if (options == NULL || header == NULL) {
        LOG_ERROR("Error: Invalid arguments for validation\n");
        return 1;
    }

    int sample_rate = header->sample_rate;
    if (sample_rate <= 0 ||
        (header->num_channels != 1 && header->num_channels != 2) ||
        header->subchunk2_size <= 0 ||
        (header->bits_per_sample != 8 && header->bits_per_sample != 16 &&
         header->bits_per_sample != 24 && header->bits_per_sample != 32)) {
        LOG_ERROR("Error: Invalid audio geometry for validation\n");
        return 1;
    }
    /* 64-bit: total_samples * 1000 overflows int for large files. */
    int64_t bytes_per_sample_64 = header->bits_per_sample / 8;
    if (header->subchunk2_size %
        (int)(bytes_per_sample_64 * header->num_channels) != 0) {
        LOG_ERROR("Error: Audio data size is not aligned to frame boundaries\n");
        return 1;
    }
    int64_t total_samples_64 = (int64_t)header->subchunk2_size /
                               bytes_per_sample_64 / header->num_channels;
    int64_t duration_64 = total_samples_64 * 1000 / sample_rate;
    if (duration_64 > INT_MAX) {
        LOG_ERROR("Error: Audio duration exceeds supported range\n");
        return 1;
    }
    int duration_ms = (int)duration_64;
    int total_samples = (total_samples_64 > INT_MAX) ? INT_MAX : (int)total_samples_64;

    LOG_VERBOSE("Audio duration: %d ms (%d samples at %d Hz)\n",
                duration_ms, total_samples, sample_rate);

    /* Check fade durations don't exceed audio length. Use 64-bit sums so
     * direct API callers cannot overflow signed int. */
    int64_t combined_fade_ms = (int64_t)options->fade_in + (int64_t)options->fade_out;
    if (combined_fade_ms > duration_ms) {
        LOG_ERROR("Error: Combined fade duration (%lld ms) exceeds audio length (%d ms)\n",
                  (long long)combined_fade_ms, duration_ms);
        return 1;
    }

    /* Warn about extreme trimming */
    if (options->trim_start >= 50 || options->trim_end >= 50) {
        LOG_WARN("Trim threshold %.2f%% is very high and may remove most/all audio\n",
                 (options->trim_start > options->trim_end) ? options->trim_start : options->trim_end);
    }

    /* Check padding doesn't exceed reasonable limits */
    int64_t total_pad_ms = (int64_t)options->pad_start + (int64_t)options->pad_end;
    if (total_pad_ms > MAX_DURATION_MS / 2) {
        LOG_WARN("Total padding (%lld ms) is very large\n", (long long)total_pad_ms);
    }

    return 0;
}

int process_audio(audio_fader_context_t *ctx, const wav_header_t *header,
                  const unsigned char *input_data, int input_size,
                  unsigned char **output_data, int *output_size) {
    unsigned char *working_buffer = NULL;
    const unsigned char *current_buffer = input_data;
    int current_size = input_size;
    int bytes_per_sample;
    int total_samples;

    if (ctx == NULL || header == NULL || input_data == NULL ||
        output_data == NULL || output_size == NULL || input_size <= 0) {
        LOG_ERROR("Error: Invalid audio data for processing\n");
        return 1;
    }
    *output_data = NULL;
    *output_size = 0;

    if ((header->num_channels != 1 && header->num_channels != 2) ||
        header->sample_rate <= 0 ||
        (header->bits_per_sample != 8 && header->bits_per_sample != 16 &&
         header->bits_per_sample != 24 && header->bits_per_sample != 32)) {
        LOG_ERROR("Error: Invalid audio geometry for processing\n");
        return 1;
    }

    bytes_per_sample = header->bits_per_sample / 8;
    total_samples = input_size / bytes_per_sample;
    if (total_samples <= 0 ||
        input_size % (bytes_per_sample * header->num_channels) != 0) {
        LOG_ERROR("Error: Audio data is not aligned to frame boundaries\n");
        return 1;
    }

    /* Phase 1: Trim (only allocate if actually trimming) */
    int first_sample = 0, last_sample = 0;
    int needs_trim = (ctx->options.trim_start > 0 || ctx->options.trim_end > 0);

    if (needs_trim) {
        if (find_trim_boundaries(header, input_data, input_size,
                                ctx->options.trim_start, ctx->options.trim_end,
                                &first_sample, &last_sample) != 0) {
            return 1;
        }

        /* Validate trim didn't remove everything */
        int trimmed_samples = last_sample - first_sample;
        if (trimmed_samples <= 0) {
            LOG_ERROR("Error: Trimming removed all audio (threshold too high?)\n");
            LOG_ERROR("       Trim thresholds: start=%.2f%%, end=%.2f%%\n",
                      ctx->options.trim_start, ctx->options.trim_end);
            LOG_ERROR("       Detected range: sample %d to %d (of %d total)\n",
                      first_sample, last_sample, total_samples);
            return 1;
        }

        /* FIX #8: Check minimum audio length (at least one channel frame) */
        if (trimmed_samples < header->num_channels) {
            LOG_ERROR("Error: Trimmed audio (%d samples) is less than one channel frame\n",
                      trimmed_samples);
            return 1;
        }

        /* Warn if very little audio remains */
        if (trimmed_samples < 100) {
            LOG_WARN("Only %d samples remain after trimming (from %d)\n",
                     trimmed_samples, total_samples);
        }

        /* Only allocate and copy if we're actually trimming */
        if (first_sample != 0 || last_sample != total_samples) {
            int trimmed_size;
            int first_offset;
            if (!safe_mul_int(trimmed_samples, bytes_per_sample, &trimmed_size) ||
                !safe_mul_int(first_sample, bytes_per_sample, &first_offset)) {
                LOG_ERROR("Error: Trimmed size calculation overflow\n");
                return 1;
            }
            working_buffer = (unsigned char *)malloc((size_t)trimmed_size);
            if (working_buffer == NULL) {
                LOG_ERROR("Error: Cannot allocate %d bytes for trimmed buffer (out of memory?)\n",
                          trimmed_size);
                return 1;
            }
            memcpy(working_buffer, input_data + first_offset, (size_t)trimmed_size);
            current_buffer = working_buffer;
            current_size = trimmed_size;
        }
    }

    /* Phase 2: Fade. Fades must fit within the (possibly trimmed) audio;
     * the earlier option validation only knows the original file duration. */
    int needs_fade = (ctx->options.fade_in > 0 || ctx->options.fade_out > 0);
    if (needs_fade) {
        int64_t frames = (int64_t)current_size / bytes_per_sample /
                         header->num_channels;
        int64_t duration_ms = frames * 1000 / header->sample_rate;
        int64_t combined_fade_ms = (int64_t)ctx->options.fade_in +
                                   (int64_t)ctx->options.fade_out;
        if (combined_fade_ms > duration_ms) {
            LOG_ERROR("Error: Combined fade duration (%lld ms) exceeds trimmed audio length (%lld ms)\n",
                      (long long)combined_fade_ms, (long long)duration_ms);
            if (working_buffer != NULL) {
                free(working_buffer);
            }
            return 1;
        }

        /* Fades modify the buffer in place. Never write into the caller's
         * const input: allocate a private copy when trim did not already
         * provide one. */
        if (working_buffer == NULL) {
            unsigned char *copy = (unsigned char *)malloc((size_t)current_size);
            if (copy == NULL) {
                LOG_ERROR("Error: Cannot allocate %d bytes for fade buffer (out of memory?)\n",
                          current_size);
                return 1;
            }
            memcpy(copy, current_buffer, (size_t)current_size);
            working_buffer = copy;
            current_buffer = working_buffer;
        }

        if (ctx->options.fade_in > 0) {
            if (apply_fade(header, working_buffer, current_size,
                           ctx->options.fade_in, FADE_DIRECTION_IN,
                           ctx->options.fade_curve) != 0) {
                free(working_buffer);
                return 1;
            }
        }

        if (ctx->options.fade_out > 0) {
            if (apply_fade(header, working_buffer, current_size,
                           ctx->options.fade_out, FADE_DIRECTION_OUT,
                           ctx->options.fade_curve) != 0) {
                free(working_buffer);
                return 1;
            }
        }
    }

    /* Phase 3: Pad (only allocate if actually padding) */
    int needs_pad = (ctx->options.pad_start > 0 || ctx->options.pad_end > 0);

    if (needs_pad) {
        int padded_size;
        unsigned char *padded_buffer = create_padded_buffer(current_buffer, current_size, header,
                                                            ctx->options.pad_start, ctx->options.pad_end,
                                                            &padded_size);
        if (padded_buffer == NULL) {
            free(working_buffer);
            return 1;
        }

        free(working_buffer);

        *output_data = padded_buffer;
        *output_size = padded_size;
    } else {
        /* No padding needed */
        if (working_buffer != NULL) {
            /* We allocated a trimmed/faded buffer, use it */
            *output_data = working_buffer;
            *output_size = current_size;
        } else {
            /* No trim or pad - need to copy input to output */
            unsigned char *output_copy = (unsigned char *)malloc((size_t)current_size);
            if (output_copy == NULL) {
                LOG_ERROR("Error: Cannot allocate %d bytes for output buffer (out of memory?)\n",
                          current_size);
                return 1;
            }
            memcpy(output_copy, current_buffer, (size_t)current_size);
            *output_data = output_copy;
            *output_size = current_size;
        }
    }

    return 0;
}
