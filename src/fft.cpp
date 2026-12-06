#include "emg/fft.hpp"
#include "emg/types.hpp"

#define POCKETFFT_CACHE_SIZE 4
#define POCKETFFT_NO_MULTITHREADING
#include "pocketfft_hdronly.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <stdexcept>

namespace emg {
namespace {

using Spectrum = std::complex<double>;

const pocketfft::stride_t real_stride{sizeof(double)};
const pocketfft::stride_t complex_stride{sizeof(Spectrum)};

/**
 * @brief Oblicza jednowymiarową transformatę rzeczywistą FFT (r2c) za pomocą PocketFFT.
 *
 * @param samples Wskaźnik na bufor próbek rzeczywistych wejścia.
 * @param length Liczba próbek wejściowych.
 * @param[out] spectrum Bufor wyjściowy widma zespolonego o rozmiarze co najmniej `length / 2 + 1`.
 */
void real_fft(const double* samples, std::size_t length, Spectrum* spectrum) {
    pocketfft::r2c({length}, real_stride, complex_stride, 0,
                   pocketfft::FORWARD, samples, spectrum, 1.0);
}

}

std::vector<double> resample_fft(std::vector<double> samples, double ratio, bool auto_pad) {
    const std::size_t length = samples.size();
    if (ratio == 1.0 || length == 0) {
        return samples;
    }

    const auto scaled = [ratio](std::size_t count) {
        return static_cast<std::size_t>(std::nearbyint(ratio * static_cast<double>(count)));
    };

    std::size_t left = 0;
    if (auto_pad) {
        const std::size_t minimum = length + 2 * std::min<std::size_t>(length / 8, 100);
        std::size_t padded_length = 1;
        while (padded_length < minimum) {
            if (padded_length > samples.max_size() / 2) {
                throw std::length_error("Nagranie jest zbyt długie na dopełnienie FFT");
            }
            padded_length *= 2;
        }
        left = (padded_length - length) / 2;
        const std::size_t right = padded_length - length - left;

        std::vector<double> padded(padded_length);
        std::copy_n(samples.data(), length, padded.data() + left);
        for (std::size_t i = 1; i <= std::min(left, length - 1); ++i) {
            padded[left - i] = 2.0 * samples.front() - samples[i];
        }
        for (std::size_t i = 1; i <= std::min(right, length - 1); ++i) {
            padded[left + length - 1 + i] = 2.0 * samples.back() - samples[length - 1 - i];
        }
        samples = std::move(padded);
    }

    const std::size_t input_length = samples.size();
    const std::size_t output_length = std::max<std::size_t>(scaled(input_length), 1);
    std::vector<Spectrum> spectrum(input_length / 2 + 1);

    real_fft(samples.data(), input_length, spectrum.data());
    std::vector<double>().swap(samples);

    spectrum.resize(output_length / 2 + 1);
    const std::size_t shared_length = std::min(input_length, output_length);

    if (shared_length % 2 == 0 && input_length != output_length) {
        spectrum[shared_length / 2] *= (output_length < input_length ? 2.0 : 0.5);
    }

    std::vector<double> output(output_length);
    pocketfft::c2r({output_length}, complex_stride, real_stride, 0, pocketfft::BACKWARD,
                   spectrum.data(), output.data(), 1.0 / static_cast<double>(input_length));

    const std::size_t trim_left = scaled(left);
    const std::size_t final_length = std::max<std::size_t>(scaled(length), 1);
    if (trim_left != 0) {
        std::move(output.begin() + trim_left, output.begin() + trim_left + final_length, output.begin());
    }
    output.resize(final_length);
    return output;
}

double median_frequency(std::span<const double> window) {
    if (window.size() != window_length) {
        throw std::invalid_argument("Obliczanie mediany częstotliwości wymaga okna o długości 512 próbek");
    }

    static const auto hamming = [] {
        std::array<double, window_length> weights{};
        const double pi = std::acos(-1.0);
        for (std::size_t i = 0; i < weights.size(); ++i) {
            weights[i] = 0.54 - 0.46 * std::cos(2.0 * pi * i / (weights.size() - 1));
        }
        return weights;
    }();

    std::array<double, window_length> windowed{};
    for (std::size_t i = 0; i < window_length; ++i) {
        windowed[i] = window[i] * hamming[i];
    }

    std::array<Spectrum, window_length / 2 + 1> spectrum{};
    real_fft(windowed.data(), windowed.size(), spectrum.data());

    std::array<double, window_length / 2 + 1> power{};
    double total_power = 0.0;
    for (std::size_t k = 0; k < spectrum.size(); ++k) {
        power[k] = std::norm(spectrum[k]);
        total_power += power[k];
    }

    const double half_power = total_power * 0.5;
    double cumulative = 0.0;
    for (std::size_t k = 0; k < power.size(); ++k) {
        cumulative += power[k];
        if (cumulative >= half_power) {
            return static_cast<double>(k) * sample_rate / window_length;
        }
    }
    return nan;
}

}
