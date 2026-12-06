#include "emg/io.hpp"
#include "emg/fft.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace fs = std::filesystem;

namespace emg {
namespace {

/// @brief Usuwa początkowe i końcowe białe znaki z widoku napisu.
std::string_view trim(std::string_view value) noexcept {
    constexpr std::string_view whitespace = " \t\r\n\v\f";
    const auto first = value.find_first_not_of(whitespace);
    if (first == std::string_view::npos) return {};
    return value.substr(first, value.find_last_not_of(whitespace) - first + 1);
}

/**
 * @brief Dzieli napis względem pojedynczego znaku separatora i przycina białe znaki pól.
 *
 * @param value Napis wejściowy.
 * @param separator Znak rozdzielający pola.
 * @return Wektor przyciętych pól.
 */
std::vector<std::string_view> split(std::string_view value, char separator) {
    std::vector<std::string_view> fields;
    auto end = value.find(separator);
    while (end != std::string_view::npos) {
        fields.push_back(trim(value.substr(0, end)));
        value.remove_prefix(end + 1);
        end = value.find(separator);
    }
    fields.push_back(trim(value));
    return fields;
}

/**
 * @brief Konwertuje zapis godziny w formacie `HH<sep>MM<sep>SS` na liczbę sekund od północy.
 *
 * @param time Napis ze znacznikiem czasu.
 * @param separator Znak oddzielający godziny, minuty i sekundy (np. `.` w EDF lub `:` w TXT).
 * @return Liczba sekund od północy z zakresu `[0, 86399]`.
 * @throws std::runtime_error Gdy format czasu jest niepoprawny lub wartości są poza zakresem.
 */
int clock_seconds(std::string_view time, char separator) {
    const auto fields = split(time, separator);
    if (fields.size() != 3) {
        throw std::runtime_error("Nieprawidłowy format czasu rejestracji");
    }
    const int hours = std::stoi(std::string(fields[0]));
    const int minutes = std::stoi(std::string(fields[1]));
    const int seconds = std::stoi(std::string(fields[2]));
    if (hours < 0 || hours > 23 || minutes < 0 || minutes > 59 ||
        seconds < 0 || seconds > 59) {
        throw std::runtime_error("Wartości czasu wykraczają poza dopuszczalny zakres");
    }
    return hours * 3600 + minutes * 60 + seconds;
}

/// @brief Zamienia wielkie litery ASCII na małe.
std::string lowercase_ascii(std::string value) {
    for (char& c : value) {
        if (c >= 'A' && c <= 'Z') {
            c = static_cast<char>(c - 'A' + 'a');
        }
    }
    return value;
}

/**
 * @brief Odczytuje dokładnie zadaną liczbę bajtów ze strumienia binarnego EDF.
 *
 * @param input Strumień wejściowy.
 * @param[out] destination Docelowy bufor pamięci.
 * @param bytes Liczba bajtów do odczytania.
 * @throws std::runtime_error Gdy strumień zakończy się przed odczytaniem wszystkich bajtów.
 */
void read_exact(std::istream& input, char* destination, std::size_t bytes) {
    if (!input.read(destination, static_cast<std::streamsize>(bytes))) {
        throw std::runtime_error("Nieoczekiwany koniec pliku EDF");
    }
}

/**
 * @brief Metadane pojedynczego kanału odczytane z nagłówka pliku EDF.
 */
struct Channel {
    std::string name;            ///< Nazwa kanału zapisana małymi literami ASCII.
    std::size_t samples = 0;     ///< Liczba próbek kanału w pojedynczym rekordzie danych.
    std::size_t byte_offset = 0; ///< Przesunięcie bajtowe kanału wewnątrz rekordu danych.
    double eff_scale = 1.0;      ///< Łączny współczynnik skalowania wartości cyfrowej na wolty.
    double eff_offset = 0.0;     ///< Łączne przesunięcie (offset) przeliczenia na wolty.
};

/**
 * @brief Zwraca mnożnik konwersji jednostki fizycznej EDF na wolty.
 *
 * @param unit Etykieta jednostki z nagłówka kanału (np. `uV`, `mV`, `V` lub pusta).
 * @return Wartość mnożnika (`1e-6` dla mikrowoltów, `1e-3` dla miliwoltów, `1.0` w przeciwnym razie).
 */
double volts_per_unit(std::string_view unit) noexcept {
    if (unit == "uV" || unit == "UV" || unit == "\xb5V" || unit == "\xc2\xb5V" ||
        unit == "\xce\xbcV" || unit == "\x83\xcaV") {
        return 1e-6;
    }
    if (unit == "mV") {
        return 1e-3;
    }
    // MNE leaves empty units (CHIN1/CHIN2 in n13) unscaled (1.0).
    return 1.0;
}

/**
 * @brief Rozpakowuje 16-bitowe próbki kanału z rekordu EDF i przelicza je na wartości fizyczne [V].
 *
 * @param record Wskaźnik na początek bufora binarnego rekordu EDF.
 * @param channel Metadane odczytywanego kanału.
 * @param[out] output Bufor docelowy o rozmiarze co najmniej `channel.samples`.
 */
void read_channel(const char* record, const Channel& channel, double* output) {
    const auto* bytes = record + channel.byte_offset;
    const double eff_scale = channel.eff_scale;
    const double eff_offset = channel.eff_offset;

    for (std::size_t i = 0; i < channel.samples; ++i) {
        std::int16_t digital;
        std::memcpy(&digital, bytes + 2 * i, sizeof(digital));
        output[i] = static_cast<double>(digital) * eff_scale + eff_offset;
    }
}

}

Recording load_recording(const fs::path& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) {
        throw std::runtime_error("Nie można otworzyć pliku EDF: " + path.string());
    }

    std::string header(256, '\0');
    read_exact(input, header.data(), header.size());

    const auto field = [&header](std::size_t start, std::size_t length) {
        return std::string(trim(std::string_view(header).substr(start, length)));
    };

    if (field(0, 8) != "0") {
        throw std::runtime_error("Oczekiwano standardowego 16-bitowego pliku EDF: " + path.string());
    }

    const int start_seconds = clock_seconds(field(176, 8), '.');
    const std::size_t header_bytes = std::stoul(field(184, 8));
    const double record_seconds = std::stod(field(244, 8));
    const std::size_t channel_count = std::stoul(field(252, 4));

    if (channel_count == 0 || header_bytes != 256 * (channel_count + 1) ||
        !std::isfinite(record_seconds) || record_seconds <= 0) {
        throw std::runtime_error("Nieprawidłowy nagłówek pliku EDF: " + path.string());
    }

    std::string channel_header(header_bytes - header.size(), '\0');
    read_exact(input, channel_header.data(), channel_header.size());

    std::vector<Channel> channels;
    channels.reserve(channel_count);
    std::size_t record_bytes = 0;
    std::size_t max_samples = 0;

    for (std::size_t i = 0; i < channel_count; ++i) {
        const auto channel_field = [&](std::size_t preceding_width, std::size_t width) {
            const auto offset = preceding_width * channel_count + i * width;
            return std::string(trim(std::string_view(channel_header).substr(offset, width)));
        };

        std::string name = lowercase_ascii(channel_field(0, 16));
        const double gain = volts_per_unit(channel_field(96, 8));
        const double physical_min = std::stod(channel_field(104, 8));
        const double physical_max = std::stod(channel_field(112, 8));
        const double digital_min = std::stod(channel_field(120, 8));
        const double digital_max = std::stod(channel_field(128, 8));
        const auto samples = static_cast<std::size_t>(std::stoul(channel_field(216, 8)));

        const double physical_range = physical_max - physical_min;
        const double digital_range = digital_max - digital_min;
        const double scale = (physical_range == 0 ? 1.0 : physical_range) /
                             (digital_range == 0 ? 1.0 : digital_range);
        const double offset = physical_min - digital_min * scale;

        channels.push_back({std::move(name), samples, record_bytes, scale * gain, offset * gain});
        record_bytes += 2 * samples;

        const auto& stored_name = channels.back().name;
        if (stored_name != "edf annotations" && stored_name != "status" && stored_name != "trigger") {
            max_samples = std::max(max_samples, samples);
        }
    }

    const auto find_channel = [&](std::string_view label, bool partial) -> const Channel* {
        for (const auto& ch : channels) {
            if (partial ? ch.name.find(label) != std::string::npos : ch.name == label) {
                return &ch;
            }
        }
        return nullptr;
    };

    const Channel* first = find_channel("emg", true);
    const Channel* second = nullptr;
    if (!first) {
        first = find_channel("chin1", false);
        second = find_channel("chin2", false);
    }

    const auto file_bytes = fs::file_size(path);
    if (record_bytes == 0 || max_samples == 0 || file_bytes < header_bytes ||
        first->samples == 0 || (second && second->samples == 0)) {
        throw std::runtime_error("Nieprawidłowy rozmiar danych pliku EDF: " + path.string());
    }

    const auto records = (file_bytes - header_bytes) / record_bytes;
    std::vector<double> first_signal(records * first->samples);
    std::vector<double> second_signal(second ? records * second->samples : 0);

    const std::size_t block_records = std::max<std::size_t>(1, (8 * 1024 * 1024) / record_bytes);
    std::vector<char> buffer(block_records * record_bytes);

    for (std::size_t start = 0; start < records; start += block_records) {
        const auto count = std::min(block_records, records - start);
        read_exact(input, buffer.data(), count * record_bytes);
        for (std::size_t i = 0; i < count; ++i) {
            const auto* record = buffer.data() + i * record_bytes;
            read_channel(record, *first, first_signal.data() + (start + i) * first->samples);
            if (second) {
                read_channel(record, *second, second_signal.data() + (start + i) * second->samples);
            }
        }
    }

    const auto at_target_rate = [&](std::vector<double> signal, const Channel& channel) {
        if (max_samples != channel.samples) {
            signal = resample_fft(std::move(signal), static_cast<double>(max_samples) / channel.samples, false);
        }
        return resample_fft(std::move(signal), (sample_rate * record_seconds) / max_samples, true);
    };

    auto emg = at_target_rate(std::move(first_signal), *first);
    if (second) {
        const auto chin2 = at_target_rate(std::move(second_signal), *second);
        for (std::size_t i = 0; i < emg.size(); ++i) {
            emg[i] -= chin2[i];
        }
    }

    for (double& sample : emg) {
        sample = std::abs(sample) * 1e6;
    }

    return {std::move(emg), start_seconds};
}

std::vector<SleepEpoch> load_sleep_stages(const fs::path& path) {
    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("Nie można otworzyć pliku TXT: " + path.string());
    }

    std::vector<SleepEpoch> epochs;
    std::size_t column_count = 0;
    std::size_t time_column = 0;
    std::size_t event_column = 0;
    std::size_t duration_column = 0;

    for (std::string line; std::getline(input, line);) {
        const auto fields = split(trim(line), '\t');
        if (fields.empty()) continue;

        if (fields.front() == "Sleep Stage") {
            const auto column = [&fields](std::string_view label) {
                const auto it = std::find(fields.begin(), fields.end(), label);
                return static_cast<std::size_t>(it - fields.begin());
            };
            time_column = column("Time [hh:mm:ss]");
            event_column = column("Event");
            duration_column = column("Duration[s]");
            column_count = fields.size();
            continue;
        }

        if (column_count == 0 || fields.size() < column_count ||
            time_column >= column_count || event_column >= column_count ||
            duration_column >= column_count ||
            !fields[event_column].starts_with("SLEEP") ||
            fields[duration_column] != "30") {
            continue;
        }

        const auto label = fields.front();
        Stage stage;
        if (label == "W" || label == "S0") {
            stage = Stage::wake;
        } else if (label == "R" || label == "REM") {
            stage = Stage::rem;
        } else if (label == "S1" || label == "S2" || label == "S3" || label == "S4") {
            stage = Stage::nrem;
        } else {
            continue;
        }

        epochs.push_back({stage, clock_seconds(fields[time_column], ':')});
    }

    return epochs;
}

void write_csv_header(std::ostream& out) {
    out << "ID;Group;Mean_RMS_[uV];Median_Frequency_[Hz];Sample_Entropy_[-];"
           "REM_RMS_[uV];NREM_RMS_[uV];REM_Entropy_[-];NREM_Entropy_[-];"
           "Sleep_Efficiency_[%];Awakenings_[count];REM_[%];NREM_[%];Wake_[%]\n";
}

void write_csv_row(std::ostream& out, std::string_view id,
                   std::string_view group, const Results& r) {
    out << id << ';' << group;
    for (const double val : {r.mean_rms, r.median_frequency, r.sample_entropy,
                             r.rem_rms, r.nrem_rms, r.rem_entropy, r.nrem_entropy,
                             r.sleep_efficiency, r.awakenings, r.rem_percent,
                             r.nrem_percent, r.wake_percent}) {
        out << ';';
        if (!std::isnan(val)) {
            out << val;
        }
    }
    out << '\n';
}

}
