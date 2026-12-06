#pragma once

#include <cstddef>
#include <limits>
#include <vector>

namespace emg {

inline constexpr int sample_rate = 128;                       ///< Docelowa częstotliwość próbkowania sygnału EMG [Hz].
inline constexpr int epoch_seconds = 30;                      ///< Czas trwania pojedynczej epoki snu [s].
inline constexpr std::size_t epoch_length = epoch_seconds * sample_rate; ///< Liczba próbek w jednej epoce snu (3840).
inline constexpr std::size_t window_length = 4 * sample_rate; ///< Długość przesuwnego okna analizy (4 s = 512 próbek).
inline constexpr std::size_t window_step = window_length / 2; ///< Krok przesuwnego okna analizy (50% zakładki = 256 próbek).
inline constexpr int day_seconds = 24 * 60 * 60;              ///< Liczba sekund w dobie.
inline constexpr double nan = std::numeric_limits<double>::quiet_NaN(); ///< Wartość NaN oznaczająca brak lub nieokreśloną metrykę.

/**
 * @brief Wczytane i przetworzone wstępnie nagranie sygnału EMG.
 */
struct Recording {
    std::vector<double> signal; ///< Wyprostowany sygnał EMG [uV] próbkowany z częstotliwością @ref sample_rate.
    int start_seconds = 0;      ///< Czas rozpoczęcia nagrania jako liczba sekund od północy.
};

/**
 * @brief Uproszczona klasyfikacja stadium snu w 30-sekundowej epoce.
 */
enum class Stage {
    wake, ///< Czuwanie (etykiety W, S0).
    nrem, ///< Sen NREM (etykiety S1–S4).
    rem   ///< Sen REM (etykiety R, REM).
};

/**
 * @brief Pojedyncza 30-sekundowa epoka snu odczytana z hipnogramu.
 */
struct SleepEpoch {
    Stage stage;           ///< Faza snu przypisana do epoki.
    int clock_seconds = 0; ///< Czas rozpoczęcia epoki jako liczba sekund od północy.
};

/**
 * @brief Zbiorcze wyniki analizy sygnału EMG oraz architektury snu.
 *
 * Pola, których nie udało się obliczyć (np. z powodu braku pliku TXT lub
 * braku epok danej fazy), zachowują wartość @ref nan.
 */
struct Results {
    double mean_rms = nan;         ///< Średnia wartość skuteczna (RMS) w oknach 4 s [uV].
    double median_frequency = nan; ///< Średnia mediana częstotliwości widma mocy w oknach 4 s [Hz].
    double sample_entropy = nan;   ///< Średnia entropia próbkowa sygnału w oknach 4 s [-].
    double rem_rms = nan;          ///< Średnie RMS sygnału w epokach fazy REM [uV].
    double nrem_rms = nan;         ///< Średnie RMS sygnału w epokach fazy NREM [uV].
    double rem_entropy = nan;      ///< Średnia entropia próbkowa w epokach fazy REM [-].
    double nrem_entropy = nan;     ///< Średnia entropia próbkowa w epokach fazy NREM [-].
    double sleep_efficiency = nan; ///< Efektywność snu (udział epok REM i NREM wśród wszystkich epok) [%].
    double awakenings = nan;       ///< Liczba wybudzeń (przejść ze snu do czuwania) [szt.].
    double rem_percent = nan;      ///< Procentowy udział fazy REM w czasie trwania zapisu snu [%].
    double nrem_percent = nan;     ///< Procentowy udział fazy NREM w czasie trwania zapisu snu [%].
    double wake_percent = nan;     ///< Procentowy udział czuwania w czasie trwania zapisu snu [%].
};

}
