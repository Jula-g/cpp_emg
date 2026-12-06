#include "emg/analysis.hpp"
#include "emg/fft.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace emg {
namespace {

/**
 * @brief Akumulator średniej arytmetycznej pomijający wartości `NaN`.
 */
struct Mean {
    double sum = 0.0;      ///< Suma dodanych wartości skończonych/nie-NaN.
    std::size_t count = 0; ///< Liczba zliczonych wartości.

    /// @brief Dodaje wartość do średniej, jeśli nie jest `NaN`.
    void add(double value) noexcept {
        if (!std::isnan(value)) {
            sum += value;
            ++count;
        }
    }

    /// @brief Zwraca obliczoną średnią lub @ref nan przy braku danych.
    double value() const noexcept {
        return count == 0 ? nan : sum / static_cast<double>(count);
    }
};

/**
 * @brief Bufor roboczy wielokrotnego użytku (per wątek) dla obliczania entropii próbkowej.
 *
 * Przechowuje indeksy sortowania oraz posortowane trójki kolejnych próbek, aby uniknąć
 * ponownych alokacji sterty pomiędzy kolejnymi oknami.
 */
struct EntropyWorkspace {
    std::vector<std::size_t> order; ///< Indeksy wektora wejściowego posortowane po pierwszej próbce.
    std::vector<double> sorted_a;   ///< Pierwsze elementy trójek w kolejności posortowanej.
    std::vector<double> sorted_b;   ///< Drugie elementy trójek w kolejności posortowanej.
    std::vector<double> sorted_c;   ///< Trzecie elementy trójek w kolejności posortowanej.
};

}

double rms(std::span<const double> x) {
    if (x.empty()) return nan;
    double sum_sq = 0.0;
    for (double v : x) {
        sum_sq += v * v;
    }
    return std::sqrt(sum_sq / static_cast<double>(x.size()));
}

double sample_entropy(std::span<const double> x) {
    const std::size_t length = x.size();
    if (length < 4) return nan;

    double sum = 0.0;
    for (double v : x) sum += v;
    const double mean = sum / static_cast<double>(length);

    double sum_sq_diff = 0.0;
    for (double v : x) {
        const double diff = v - mean;
        sum_sq_diff += diff * diff;
    }
    const double tolerance = 0.2 * std::sqrt(sum_sq_diff / static_cast<double>(length));
    if (tolerance == 0.0 || !std::isfinite(tolerance)) return nan;

    const std::size_t count = length - 2;

    thread_local EntropyWorkspace ws;
    ws.order.resize(count);
    std::iota(ws.order.begin(), ws.order.end(), std::size_t{0});
    std::sort(ws.order.begin(), ws.order.end(), [&](std::size_t a, std::size_t b) {
        return x[a] < x[b];
    });

    ws.sorted_a.resize(count);
    ws.sorted_b.resize(count);
    ws.sorted_c.resize(count);
    for (std::size_t i = 0; i < count; ++i) {
        const auto k = ws.order[i];
        ws.sorted_a[i] = x[k];
        ws.sorted_b[i] = x[k + 1];
        ws.sorted_c[i] = x[k + 2];
    }

    std::size_t pairs_of_two = 0;
    std::size_t pairs_of_three = 0;

    for (std::size_t i = 0; i < count; ++i) {
        const double a_i = ws.sorted_a[i];
        const double b_i = ws.sorted_b[i];
        const double c_i = ws.sorted_c[i];

        const double* ptr_a = ws.sorted_a.data() + (i + 1);
        const double* ptr_b = ws.sorted_b.data() + (i + 1);
        const double* ptr_c = ws.sorted_c.data() + (i + 1);
        const std::size_t remaining = count - (i + 1);

        for (std::size_t j = 0; j < remaining; ++j) {
            if (ptr_a[j] - a_i >= tolerance) {
                break;
            }
            const bool match_m2 = std::abs(b_i - ptr_b[j]) < tolerance;
            pairs_of_two += match_m2;
            pairs_of_three += match_m2 & (std::abs(c_i - ptr_c[j]) < tolerance);
        }
    }

    if (pairs_of_two == 0) return nan;
    if (pairs_of_three == 0) return std::numeric_limits<double>::infinity();
    return -std::log(static_cast<double>(pairs_of_three) / static_cast<double>(pairs_of_two));
}

Results analyze_recording(const Recording& recording) {
    const auto complete_samples = recording.signal.size() / epoch_length * epoch_length;
    Mean rms_mean, frequency_mean, entropy_mean;

    for (std::size_t start = 0; start + window_length <= complete_samples; start += window_step) {
        const std::span<const double> window{recording.signal.data() + start, window_length};
        rms_mean.add(rms(window));
        frequency_mean.add(median_frequency(window));
        entropy_mean.add(sample_entropy(window));
    }

    Results results;
    results.mean_rms = rms_mean.value();
    results.median_frequency = frequency_mean.value();
    results.sample_entropy = entropy_mean.value();
    return results;
}

void analyze_sleep(const Recording& recording, std::span<const SleepEpoch> epochs, Results& results) {
    if (epochs.empty()) {
        throw std::runtime_error("Brak epok snu w pliku TXT");
    }

    const int first_time = epochs.front().clock_seconds;
    int offset_seconds = first_time - recording.start_seconds;
    if (offset_seconds < 0) {
        offset_seconds += day_seconds;
    }

    const auto offset = std::min(recording.signal.size(),
                                 static_cast<std::size_t>(offset_seconds) * sample_rate);
    const auto aligned_epochs = std::min(epochs.size(), (recording.signal.size() - offset) / epoch_length);

    Mean rem_rms, nrem_rms, rem_entropy, nrem_entropy;

    for (std::size_t i = 0; i < aligned_epochs; ++i) {
        const auto stage = epochs[i].stage;
        if (stage == Stage::wake) {
            continue;
        }
        const std::span epoch{recording.signal.data() + offset + i * epoch_length, epoch_length};
        auto& rms_target = (stage == Stage::rem) ? rem_rms : nrem_rms;
        auto& entropy_target = (stage == Stage::rem) ? rem_entropy : nrem_entropy;
        rms_target.add(rms(epoch));
        entropy_target.add(sample_entropy(epoch));
    }

    results.rem_rms = rem_rms.value();
    results.nrem_rms = nrem_rms.value();
    results.rem_entropy = rem_entropy.value();
    results.nrem_entropy = nrem_entropy.value();

    std::size_t rem = 0, nrem = 0, wake = 0, awakenings = 0;
    Stage previous = Stage::wake;
    for (const auto& epoch : epochs) {
        rem += (epoch.stage == Stage::rem);
        nrem += (epoch.stage == Stage::nrem);
        wake += (epoch.stage == Stage::wake);
        awakenings += (epoch.stage == Stage::wake && previous != Stage::wake);
        previous = epoch.stage;
    }

    int duration = epochs.back().clock_seconds - first_time;
    if (duration < 0) {
        duration += day_seconds;
    }
    duration += epoch_seconds;

    const double percent_per_epoch = 100.0 * epoch_seconds / duration;
    results.sleep_efficiency = 100.0 * (rem + nrem) / epochs.size();
    results.awakenings = static_cast<double>(awakenings);
    results.rem_percent = rem * percent_per_epoch;
    results.nrem_percent = nrem * percent_per_epoch;
    results.wake_percent = wake * percent_per_epoch;
}

}