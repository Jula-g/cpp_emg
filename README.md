# High-Performance C++20 EMG Signal Processing Pipeline

A high-performance, multithreaded C++20 implementation of the biomedical Electromyography (EMG) data processing and sleep architecture analysis module.

This project translates and optimizes the Python analysis pipeline ([data/EMG.py](data/EMG.py)) into clean, modular, and heavily optimized modern C++, achieving a **~25× to 30× speedup** (~15 seconds vs ~7 minutes in Python) while maintaining **100% numerical equivalence** across all 18 participants and metrics.

---

## Libraries Used

| Library | Type | Purpose & Justification |
| :--- | :--- | :--- |
| **C++20 Standard Library** | Built-in | Uses modern standard features: `std::span` for zero-copy memory views, `<thread>` and `<atomic>` for multi-core parallelism, `std::filesystem` for portable path handling, and `<complex>` / `<numeric>` for mathematical transforms. |
| **PocketFFT** (`pocketfft_hdronly.h`) | External (Header-Only) | A fast, lightweight, header-only Fast Fourier Transform library developed by Martin Reinecke. It powers:<ul><li>**Frequency-domain signal resampling**: Band-limited resampling matching `scipy.signal.resample` and MNE with power-of-two reflection padding.</li><li>**Spectral analysis**: Real-to-complex FFT transforms of 512-sample Hamming-windowed windows to compute the median power frequency.</li></ul> |
| **Native EDF Parser** (Custom C++20) | Internal (`src/io.cpp`) | Replaced `EDFlib` due to `EDFlib` rejecting files with format variations (`ins1.edf`, `ins9.edf`) and empty unit fields (`n13.edf`). The native reader handles standard and non-standard EDF formats, performs 8 MB block buffering, unpacked 16-bit signed integer streaming, and fused scale/offset transformations with zero memory overhead. |

---

## File Structure & Function Descriptions

```text
emg_cpp20/
├── CMakeLists.txt            # CMake build configuration
├── README.md                 # Project documentation
├── AGENTS.md                 # Project rules and context specification
├── include/
│   └── emg/
│       ├── types.hpp         # Domain data types, constants, and stage classifications
│       ├── fft.hpp           # FFT-based resampling and median frequency interfaces
│       ├── analysis.hpp      # Signal feature extraction and sleep analysis interfaces
│       └── io.hpp            # EDF, TXT, and CSV I/O interfaces
├── src/
│   ├── io.cpp                # Native EDF file reading, TXT parsing, and CSV export
│   ├── fft.cpp               # PocketFFT integration, signal resampling, and windowing
│   ├── analysis.cpp          # RMS, Sample Entropy, and sleep architecture calculations
│   └── main.cpp              # Multithreaded command-line entry point
├── tests/
│   └── test_analysis.cpp     # Unit test suite verifying core algorithms
├── tools/
│   ├── compare_csv.py        # Automated numerical validation between Python and C++ CSVs
│   └── benchmark_python.py   # High-resolution benchmark script for Python execution time
└── data/                     # Dataset (EDF recordings, TXT staging, and reference CSVs)
```

### 1. `include/emg/` (Header Interfaces)

- **[include/emg/types.hpp](include/emg/types.hpp)**:
  - Defines fundamental project constants: `sample_rate = 128` Hz, `epoch_seconds = 30` s, `epoch_length = 3840` samples, `window_length = 512` samples (4 s), and `window_step = 256` samples (50% overlap).
  - Defines core data models:
    - `Recording`: Holds the rectified EMG signal (in $\mu\text{V}$) and recording start time.
    - `Stage`: Enum class representing sleep stages (`wake`, `n1`, `n2`, `n3`, `nrem`, `rem`) along with inline classifier helpers (`is_rem`, `is_nrem`, `is_wake`, `is_sleep`).
    - `SleepEpoch`: Maps a sleep stage to its timestamp.
    - `Results`: Aggregated metrics container for mean RMS, median frequency, sample entropy, sleep-stage specific metrics, awakenings, and sleep efficiency.

- **[include/emg/fft.hpp](include/emg/fft.hpp)**:
  - `resample_fft(...)`: Declares Fourier-domain signal resampling with optional reflection padding.
  - `median_frequency(...)`: Declares the median frequency computation for a 512-sample window.

- **[include/emg/analysis.hpp](include/emg/analysis.hpp)**:
  - `rms(...)`: Declares Root Mean Square computation over a signal slice.
  - `EntropyWorkspace`: Reusable per-thread scratchpad avoiding memory allocations in tight loops.
  - `sample_entropy(...)`: Declares the Sample Entropy ($m=2, r=0.2\sigma$) algorithm.
  - `analyze_recording(...)`: Declares full-signal 4 s sliding-window feature extraction.
  - `analyze_sleep(...)`: Declares REM vs. NREM feature separation and sleep architecture analysis.

- **[include/emg/io.hpp](include/emg/io.hpp)**:
  - `load_recording(...)`: Declares EDF reading and channel selection.
  - `load_sleep_stages(...)`: Declares TXT hypnogram parsing.
  - `write_csv_header(...)` and `write_csv_row(...)`: Declare standardized CSV export functions.

---

### 2. `src/` (Implementation Files)

- **[src/io.cpp](src/io.cpp)**:
  - `load_recording(path)`:
    - Reads the 256-byte primary header and per-channel header records.
    - Automatically locates EMG channels (`EMG`, `EMG1-EMG2`, or differential pair `CHIN1` and `CHIN2`).
    - Precomputes physical gains (`eff_scale`, `eff_offset`) for physical dimension conversion ($\mu\text{V}$, $\text{mV}$, $\text{V}$).
    - Streams records in 8 MB chunks, unpacking 16-bit signed digital values with zero heap reallocation.
    - Upsamples channels to the record's maximum sampling frequency if needed, then resamples to 128 Hz.
    - Rectifies the EMG signal ($\lvert\text{EMG}\rvert$) in microvolts.
  - `load_sleep_stages(path)`:
    - Parses tab-separated 30-second sleep stage events (`W`, `S0`, `S1`, `S2`, `S3`, `S4`, `R`, `REM`).
    - Converts `HH:MM:SS` timestamps to seconds elapsed since midnight.
  - `write_csv_header(out)` & `write_csv_row(...)`:
    - Streams CSV rows using classic `C` locale and 17-digit floating point precision.

- **[src/fft.cpp](src/fft.cpp)**:
  - Implements `resample_fft` using `pocketfft::r2c` and `pocketfft::c2r`.
  - Implements power-of-two boundary reflection padding to minimize edge filter transients.
  - Handles Nyquist bin adjustment when altering sample rates.
  - `median_frequency`: Precomputes a 512-point Hamming window table, computes the one-sided power spectrum via real-to-complex FFT, and determines the frequency dividing spectral energy in half.

- **[src/analysis.cpp](src/analysis.cpp)**:
  - `rms`: Vectorized sum-of-squares calculation over a contiguous span.
  - `sample_entropy`:
    - Fast Sample Entropy implementation using sorted contiguous arrays (`sorted_a`, `sorted_b`, `sorted_c`).
    - Applies a two-level early exit: breaks out of inner loops as soon as the coordinate difference exceeds tolerance $r$.
    - Performs branchless matches for dimensions $m=2$ and $m=3$.
  - `analyze_recording`:
    - Slides a 4-second (512 samples) window with 50% overlap (256 samples step) across the recording.
    - Aggregates mean RMS, mean median frequency, and mean sample entropy.
  - `analyze_sleep`:
    - Aligns EDF recording start time with the first TXT epoch.
    - Evaluates 3840-sample epochs sequentially for REM and NREM RMS and sample entropy.
    - Computes sleep architecture: sleep efficiency, awakenings count, and REM / NREM / Wake percentages based on recording duration.

- **[src/main.cpp](src/main.cpp)**:
  - Application entry point.
  - Manages a thread pool utilizing all available CPU logical cores via an atomic task counter.
  - Each thread instantiates a private `EntropyWorkspace` to process participants concurrently without lock contention.
  - Writes results deterministically in standard participant order.
---

### 3. `tools/`

- **[tools/compare_csv.py](tools/compare_csv.py)**:
  - Automated verification script checking all rows and fields between Python output and C++ output with strict tolerances (`rtol=1e-4`, `atol=1e-6`).
---

## Build & Run Instructions

### Prerequisites
- C++20 compliant compiler (GCC 11+, Clang 13+, or MSVC 2019+)
- CMake 3.21+
- Ninja (recommended) or Make

### 1. Build
```powershell
# From project root:
cmake -B cmake-build-debug -G Ninja
ninja -C cmake-build-debug
```

### 2. Run
```powershell
# Syntax: .\cmake-build-debug\emg.exe [data_directory] [output_csv_path]
.\cmake-build-debug\emg.exe data emg_results_cpp.csv
```
---