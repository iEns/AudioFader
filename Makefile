# =============================================================================
# AudioFader Makefile
# Cross-platform build system for macOS, Linux, and Windows
# =============================================================================

# Project information
PROJECT = audiofader
VERSION = 1.0.5

# Source files (multi-file structure)
SRCS = audiofader.c wav_io.c audio_processing.c options.c ui.c
HDRS = common.h wav_io.h audio_processing.h options.h ui.h

# Platform detection
# Determine whether POSIX shell tools are available (MinGW/MSYS/Cygwin) so the
# Windows block can pick recipes that match the shell actually running them.
UNAME_RAW := $(shell uname -s 2>/dev/null)
ifeq ($(OS),Windows_NT)
    UNAME_S := Windows
    ifeq ($(UNAME_RAW),)
        WIN_SHELL := cmd
    else
        WIN_SHELL := posix
    endif
else
    ifeq ($(UNAME_RAW),)
        UNAME_S := Windows
        WIN_SHELL := cmd
    else
        UNAME_S := $(UNAME_RAW)
    endif
endif
ifneq (,$(filter MINGW% MSYS% CYGWIN%,$(UNAME_RAW)))
    UNAME_S := Windows
    WIN_SHELL := posix
endif
UNAME_M := $(shell uname -m 2>/dev/null || echo unknown)

# =============================================================================
# Compiler Configuration
# =============================================================================

# Default compiler (command-line `make CC=...` still overrides this)
CC = gcc

# Common compiler flags
CFLAGS_COMMON = -std=c99 -Wall -Wextra -Wpedantic
CFLAGS_RELEASE = -O2 -DNDEBUG
CFLAGS_DEBUG = -O0 -g -DDEBUG

# Platform-specific settings
ifeq ($(UNAME_S),Darwin)
    # macOS
    PLATFORM = macOS
    TARGET = $(PROJECT)
    CFLAGS_PLATFORM =
    LDFLAGS = -lm
    INSTALL_DIR = /usr/local/bin
    RM = rm -f
    MKDIR = mkdir -p
endif

ifeq ($(UNAME_S),Linux)
    # Linux
    PLATFORM = Linux
    TARGET = $(PROJECT)
    CFLAGS_PLATFORM = -D_POSIX_C_SOURCE=200809L -D_XOPEN_SOURCE=700
    LDFLAGS = -lm
    INSTALL_DIR = /usr/local/bin
    RM = rm -f
    MKDIR = mkdir -p
endif

ifeq ($(UNAME_S),Windows)
    # Windows (MinGW)
    PLATFORM = Windows
    TARGET = $(PROJECT).exe
    CFLAGS_PLATFORM = -D_WIN32
    LDFLAGS =
    INSTALL_DIR = C:/Program Files/AudioFader
    ifeq ($(WIN_SHELL),cmd)
        RM = del /Q
        MKDIR = mkdir
    else
        RM = rm -f
        MKDIR = mkdir -p
    endif
endif

# Build type (default: release)
BUILD_TYPE ?= release

ifeq ($(BUILD_TYPE),debug)
    CFLAGS = $(CFLAGS_COMMON) $(CFLAGS_DEBUG) $(CFLAGS_PLATFORM)
    BUILD_DIR = build/debug
else
    CFLAGS = $(CFLAGS_COMMON) $(CFLAGS_RELEASE) $(CFLAGS_PLATFORM)
    BUILD_DIR = build/release
endif

# =============================================================================
# Targets
# =============================================================================

.PHONY: all clean debug release info install uninstall help check test FORCE

# Default target
all: info $(TARGET)

# Build the executable. Always relink because CC/CFLAGS are not represented
# in target timestamps; otherwise `make debug`, `make release`, or
# `make CC=clang` would silently reuse a binary built with different flags.
$(TARGET): $(SRCS) $(HDRS) FORCE
	@echo "Building $(PROJECT) v$(VERSION) for $(PLATFORM) ($(BUILD_TYPE))..."
	$(CC) $(CFLAGS) -o $(TARGET) $(SRCS) $(LDFLAGS)
	@echo "Build complete: $(TARGET)"

FORCE:

# Debug build
debug:
	@$(MAKE) BUILD_TYPE=debug

# Release build (explicit)
release:
	@$(MAKE) BUILD_TYPE=release

# Display build information
info:
	@echo "==================================================================="
	@echo "  AudioFader Build System"
	@echo "==================================================================="
	@echo "  Version:      $(VERSION)"
	@echo "  Platform:     $(PLATFORM) ($(UNAME_M))"
	@echo "  Compiler:     $(CC)"
	@echo "  Build Type:   $(BUILD_TYPE)"
	@echo "  Target:       $(TARGET)"
	@echo "  Source Files: $(SRCS)"
	@echo "  CFLAGS:       $(CFLAGS)"
	@echo "  LDFLAGS:      $(LDFLAGS)"
	@echo "==================================================================="
	@echo ""

# Clean build artifacts
clean:
	@echo "Cleaning build artifacts..."
	-$(RM) $(PROJECT) $(PROJECT).exe
	-$(RM) *.o *.obj
ifeq ($(WIN_SHELL),cmd)
	-@if exist build rmdir /S /Q build
else
	-$(RM) -r build
endif
	-$(RM) tests/test_trim tests/test_trim.exe
	-$(RM) tests/tmp_io_test.wav tests/tmp_exists_guard.wav tests/tmp_odd_pad.wav tests/tmp_fmt18.wav
	-$(RM) tests/tmp_leading_chunk.wav tests/tmp_riff_bad.wav tests/tmp_exists_probe.wav
	-$(RM) tests/tmp_force_existing.wav tests/tmp_force_new.wav
	-$(RM) tests/tmp_force_existing.wav.audiofader.tmp tests/tmp_force_new.wav.audiofader.tmp
	-$(RM) tests/tmp_force_symlink_target.wav tests/tmp_force_symlink.wav
	@echo "Clean complete."

# Install to system
install: $(TARGET)
	@echo "Installing $(TARGET) to $(INSTALL_DIR)..."
ifeq ($(WIN_SHELL),cmd)
	@if not exist "$(INSTALL_DIR)" $(MKDIR) "$(INSTALL_DIR)"
	copy $(TARGET) "$(INSTALL_DIR)"
else ifeq ($(UNAME_S),Windows)
	$(MKDIR) "$(INSTALL_DIR)"
	cp -f $(TARGET) "$(INSTALL_DIR)/$(TARGET)"
else
	$(MKDIR) $(INSTALL_DIR)
	install -m 755 $(TARGET) $(INSTALL_DIR)/$(TARGET)
endif
	@echo "Installation complete."
	@echo "Run 'audiofader' from anywhere to use the tool."

# Uninstall from system
uninstall:
	@echo "Uninstalling $(PROJECT)..."
ifeq ($(WIN_SHELL),cmd)
	-$(RM) "$(INSTALL_DIR)\$(TARGET)"
else
	-$(RM) $(INSTALL_DIR)/$(TARGET)
endif
	@echo "Uninstall complete."

# Static analysis (if available)
analyze:
	@echo "Running static analysis..."
	@which cppcheck >/dev/null 2>&1 && cppcheck --enable=all --suppress=missingIncludeSystem $(SRCS) || echo "cppcheck not found, skipping..."

# Format code (if clang-format available)
format:
	@echo "Formatting code..."
	@which clang-format >/dev/null 2>&1 && clang-format -i $(SRCS) $(HDRS) || echo "clang-format not found, skipping..."

# Unit tests (no external dependencies, C99 only)
check:
	@echo "Building and running unit tests..."
	$(CC) $(CFLAGS) -o tests/test_trim tests/test_trim.c audio_processing.c wav_io.c options.c ui.c $(LDFLAGS)
	./tests/test_trim

# Smoke test: unit tests + build + --help (no fixture WAV required)
test: check $(TARGET)
	@echo "Running basic functionality test..."
	./$(TARGET) --help >/dev/null && echo "help smoke test: ok"

# Help message
help:
	@echo "AudioFader Makefile - Available targets:"
	@echo ""
	@echo "  make              - Build release version (default)"
	@echo "  make all          - Same as 'make'"
	@echo "  make release      - Build optimized release version"
	@echo "  make debug        - Build debug version with symbols"
	@echo "  make clean        - Remove build artifacts"
	@echo "  make install      - Install to system (may require sudo)"
	@echo "  make uninstall    - Remove from system (may require sudo)"
	@echo "  make info         - Display build configuration"
	@echo "  make analyze      - Run static analysis (requires cppcheck)"
	@echo "  make format       - Format source code (requires clang-format)"
	@echo "  make check        - Build and run unit tests"
	@echo "  make test         - Run unit tests + basic functionality test"
	@echo "  make help         - Display this help message"
	@echo ""
	@echo "Build options:"
	@echo "  CC=<compiler>     - Set compiler (default: gcc)"
	@echo "  BUILD_TYPE=debug  - Build with debug symbols"
	@echo ""
	@echo "Examples:"
	@echo "  make                          # Build release version"
	@echo "  make debug                    # Build debug version"
	@echo "  make CC=clang                 # Use clang compiler"
	@echo "  make clean && make            # Clean rebuild"
	@echo "  sudo make install             # Install to /usr/local/bin"
	@echo ""
