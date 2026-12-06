#pragma once

#include <span>
#include <vector>

namespace emg {

/**
 * @brief Przepróbkowuje sygnał w dziedzinie częstotliwości (FFT) zgodnie z `scipy.signal.resample` / MNE.
 *
 * @param samples Sygnał wejściowy (przekazywany przez wartość w celu uniknięcia dodatkowych kopii).
 * @param ratio Współczynnik zmiany częstotliwości próbkowania (`nowa_fs / stara_fs`).
 * @param auto_pad Czy dopełnić sygnał odbiciem brzegowym (odd reflection) do potęgi dwójki
 *                 w celu ograniczenia artefaktów brzegowych.
 * @return Przepróbkowany sygnał.
 * @throws std::length_error Gdy sygnał jest zbyt długi na dopełnienie do potęgi dwójki.
 */
std::vector<double> resample_fft(std::vector<double> samples, double ratio, bool auto_pad = true);

/**
 * @brief Oblicza medianę częstotliwości widma mocy dla pojedynczego okna sygnału z oknem Hamminga.
 *
 * @param window Okno sygnału o długości dokładnie @ref window_length (512 próbek).
 * @return Mediana częstotliwości [Hz] dzieląca całkowitą moc widma na połowę lub @ref nan
 *         dla danych nieskończonych/NaN.
 * @throws std::invalid_argument Gdy rozmiar okna jest różny od @ref window_length.
 */
double median_frequency(std::span<const double> window);

} // namespace emg
