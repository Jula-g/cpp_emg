#pragma once

#include "emg/types.hpp"
#include <filesystem>
#include <iosfwd>
#include <string_view>
#include <vector>

namespace emg {

/**
 * @brief Wczytuje sygnał EMG z 16-bitowego pliku EDF, przepróbkowuje go do 128 Hz i prostuje.
 *
 * Automatycznie wybiera kanał zawierający `emg` w nazwie lub parę różnicową `chin1`–`chin2`,
 * przelicza próbki cyfrowe na wartości fizyczne, przepróbkowuje sygnał metodą FFT do
 * @ref sample_rate i zwraca jego wartość bezwzględną w mikrowoltach.
 *
 * @param file Ścieżka do pliku `.edf`.
 * @return Wczytane nagranie EMG wraz z czasem rozpoczęcia w sekundach od północy.
 * @throws std::runtime_error W przypadku błędu otwarcia/odczytu, nieobsługiwanego formatu
 *                            lub nieprawidłowego nagłówka pliku EDF.
 */
Recording load_recording(const std::filesystem::path& file);

/**
 * @brief Wczytuje 30-sekundowe epoki snu z pliku tekstowego (hypnogramu) rozdzielanego tabulatorami.
 *
 * Filtruje wiersze ze zdarzeniami rozpoczynającymi się od `SLEEP` o czasie trwania 30 s
 * i mapuje etykiety (`W`/`S0`, `R`/`REM`, `S1`–`S4`) na wartości @ref Stage.
 *
 * @param file Ścieżka do pliku `.txt` ze stadiami snu.
 * @return Wektor sparsowanych epok snu w kolejności występowania w pliku.
 * @throws std::runtime_error Gdy nie można otworzyć pliku lub format czasu jest nieprawidłowy.
 */
std::vector<SleepEpoch> load_sleep_stages(const std::filesystem::path& file);

/**
 * @brief Zapisuje nagłówek pliku wynikowego CSV (rozdzielanego średnikami).
 *
 * @param out Strumień wyjściowy.
 */
void write_csv_header(std::ostream& out);

/**
 * @brief Zapisuje pojedynczy wiersz wyników uczestnika w formacie CSV.
 *
 * Wartości `NaN` są zapisywane jako puste pola.
 *
 * @param out Strumień wyjściowy.
 * @param id Identyfikator badanego (np. `"ins1"`, `"n1"`).
 * @param group Nazwa grupy badawczej (np. `"Insomnia"`, `"Control"`).
 * @param result Obliczone metryki EMG i architektury snu.
 */
void write_csv_row(std::ostream& out, std::string_view id,
                   std::string_view group, const Results& result);

}
