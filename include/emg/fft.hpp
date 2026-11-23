#pragma once

#include <span>
#include <vector>

namespace emg {

// FFT-based resampling matching scipy.signal.resample / MNE (with reflection padding when auto_pad is true).
std::vector<double> resample_fft(std::vector<double> samples, double ratio, bool auto_pad = true);

// Median power frequency [Hz] for a single Hamming-windowed 512-sample window.
double median_frequency(std::span<const double> window);

} // namespace emg
