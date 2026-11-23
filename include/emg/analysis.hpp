#pragma once

#include "emg/types.hpp"
#include <span>

namespace emg {

double rms(std::span<const double> x);
double sample_entropy(std::span<const double> x);
Results analyze_recording(const Recording& recording);
void analyze_sleep(const Recording& recording, std::span<const SleepEpoch> epochs, Results& results);

} // namespace emg
