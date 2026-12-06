#pragma once

#include "emg/types.hpp"
#include <span>

namespace emg {

/**
 * @brief Oblicza wartość skuteczną (RMS) fragmentu sygnału.
 *
 * @param x Widok próbek sygnału wejściowego.
 * @return Wartość RMS w jednostkach sygnału wejściowego lub @ref nan dla pustego bufora.
 */
double rms(std::span<const double> x);

/**
 * @brief Oblicza entropię próbkową (Sample Entropy) dla parametrów `m = 2` oraz `r = 0.2 * std(x)`.
 *
 * @param x Widok próbek sygnału wejściowego.
 * @return Wartość entropii próbkowej [-]; @ref nan, gdy długość jest mniejsza niż 4,
 *         odchylenie standardowe wynosi 0 lub brak dopasowań długości 2; `+inf`, gdy brak
 *         dopasowań długości 3.
 */
double sample_entropy(std::span<const double> x);

/**
 * @brief Wyznacza uśrednione cechy EMG całego nagrania w przesuwnym oknie 4-sekundowym z 50% zakładką.
 *
 * Analiza obejmuje pełne 30-sekundowe epoki sygnału i wypełnia pola `mean_rms`,
 * `median_frequency` oraz `sample_entropy`.
 *
 * @param recording Wczytane i wyprostowane nagranie EMG.
 * @return Struktura @ref Results z obliczonymi metrykami ogólnymi.
 */
Results analyze_recording(const Recording& recording);

/**
 * @brief Analizuje cechy EMG z podziałem na fazy snu (REM/NREM) oraz wyznacza architekturę snu.
 *
 * Wyrównuje czas rozpoczęcia nagrania EDF z pierwszą epoką hypnogramu (z uwzględnieniem
 * przejścia przez północ), oblicza średnie RMS i entropię dla epok REM/NREM oraz efektywność
 * snu, liczbę wybudzeń i udziały procentowe faz.
 *
 * @param recording Wczytane i wyprostowane nagranie EMG.
 * @param epochs Sekwencja 30-sekundowych epok snu z hipnogramu.
 * @param[in,out] results Struktura wynikowa, w której zapisywane są metryki snu.
 * @throws std::runtime_error Gdy lista epok snu jest pusta.
 */
void analyze_sleep(const Recording& recording, std::span<const SleepEpoch> epochs, Results& results);

}
