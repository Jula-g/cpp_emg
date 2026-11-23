#pragma once

#include <cstddef>
#include <limits>
#include <vector>

namespace emg {

inline constexpr int sample_rate = 128;                          // Hz
inline constexpr int epoch_seconds = 30;                         // AASM sleep epoch
inline constexpr std::size_t epoch_length = epoch_seconds * sample_rate;
inline constexpr std::size_t window_length = 4 * sample_rate;    // 512 samples (4 s)
inline constexpr std::size_t window_step = window_length / 2;    // 50% overlap
inline constexpr int day_seconds = 24 * 60 * 60;
inline constexpr double nan = std::numeric_limits<double>::quiet_NaN();

struct Recording {
    std::vector<double> signal; // rectified EMG [uV] at sample_rate
    int start_seconds = 0;      // seconds since midnight
};

enum class Stage { wake, nrem, rem };

struct SleepEpoch {
    Stage stage;
    int clock_seconds = 0; // seconds since midnight
};

struct Results {
    double mean_rms = nan;         // [uV]
    double median_frequency = nan; // [Hz]
    double sample_entropy = nan;   // [-]
    double rem_rms = nan;          // [uV]
    double nrem_rms = nan;         // [uV]
    double rem_entropy = nan;      // [-]
    double nrem_entropy = nan;     // [-]
    double sleep_efficiency = nan; // [%]
    double awakenings = nan;       // [count]
    double rem_percent = nan;      // [%]
    double nrem_percent = nan;     // [%]
    double wake_percent = nan;     // [%]
};

} // namespace emg
