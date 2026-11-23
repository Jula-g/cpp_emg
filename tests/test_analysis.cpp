#include "emg/analysis.hpp"
#include "emg/fft.hpp"
#include "emg/io.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#define CHECK(...) do { if (!(__VA_ARGS__)) throw std::runtime_error("Test nie powiódł się: " #__VA_ARGS__); } while (false)

namespace {

bool eq(double a, double b, double eps = 1e-10) {
    return std::abs(a - b) <= eps;
}

struct TempFile {
    std::filesystem::path path;
    ~TempFile() {
        std::error_code ec;
        std::filesystem::remove(path, ec);
    }
};

struct SyntheticChannel {
    std::string label;
    std::string unit;
    double pmin, pmax, dmin, dmax;
    std::vector<std::int16_t> samples_per_record;
};

void write_field(std::string& buf, std::size_t pos, std::size_t width, std::string_view value) {
    std::copy_n(value.data(), std::min(width, value.size()), buf.data() + pos);
}

void write_synthetic_edf(const std::filesystem::path& path,
                         std::string_view start_time,
                         std::string_view num_records_str,
                         int num_records,
                         const std::vector<SyntheticChannel>& channels) {
    const std::size_t nch = channels.size();
    std::string header(256, ' ');
    write_field(header, 0, 8, "0");
    write_field(header, 168, 8, "01.01.06");
    write_field(header, 176, 8, start_time);
    write_field(header, 184, 8, std::to_string(256 * (nch + 1)));
    write_field(header, 236, 8, num_records_str);
    write_field(header, 244, 8, "1");
    write_field(header, 252, 4, std::to_string(nch));

    std::string ch_header(256 * nch, ' ');
    for (std::size_t i = 0; i < nch; ++i) {
        const auto& c = channels[i];
        write_field(ch_header, 0 * nch + i * 16, 16, c.label);
        write_field(ch_header, 96 * nch + i * 8, 8, c.unit);
        write_field(ch_header, 104 * nch + i * 8, 8, std::to_string(c.pmin));
        write_field(ch_header, 112 * nch + i * 8, 8, std::to_string(c.pmax));
        write_field(ch_header, 120 * nch + i * 8, 8, std::to_string(c.dmin));
        write_field(ch_header, 128 * nch + i * 8, 8, std::to_string(c.dmax));
        write_field(ch_header, 216 * nch + i * 8, 8, std::to_string(c.samples_per_record.size()));
    }

    std::ofstream f(path, std::ios::binary);
    f.write(header.data(), static_cast<std::streamsize>(header.size()));
    f.write(ch_header.data(), static_cast<std::streamsize>(ch_header.size()));
    for (int r = 0; r < num_records; ++r) {
        for (const auto& c : channels) {
            f.write(reinterpret_cast<const char*>(c.samples_per_record.data()),
                    static_cast<std::streamsize>(c.samples_per_record.size() * sizeof(std::int16_t)));
        }
    }
}

} // namespace

int main() {
    using namespace emg;
    const double pi = std::acos(-1.0);

    // 1. RMS
    CHECK(eq(rms(std::vector<double>{3.0, 4.0}), std::sqrt(12.5)));
    CHECK(std::isnan(rms(std::span<const double>{})));

    // 2. Sample Entropy (degenerate + exact closed-form values)
    CHECK(std::isnan(sample_entropy(std::vector<double>(512, 8.0))));
    CHECK(std::isnan(sample_entropy(std::vector<double>{1.0, 2.0, 3.0})));
    // Alternating [0,1,0,1,0,1]: 2 matches of len 2, 2 of len 3 -> -ln(2/2) = 0
    CHECK(eq(sample_entropy(std::vector<double>{0.0, 1.0, 0.0, 1.0, 0.0, 1.0}), 0.0));
    // [0,1,0,1,0,2]: 2 matches of len 2, 1 of len 3 -> -ln(1/2) = ln(2)
    CHECK(eq(sample_entropy(std::vector<double>{0.0, 1.0, 0.0, 1.0, 0.0, 2.0}), std::log(2.0)));

    // 3. Sleep analysis & architecture (including midnight wrap and non-zero offset)
    {
        Recording r;
        r.start_seconds = 23 * 3600 + 59 * 60 + 30;
        r.signal.resize(epoch_length * 4);
        std::fill_n(r.signal.data(), epoch_length, 3.0);
        std::fill_n(r.signal.data() + epoch_length, epoch_length, 8.0);
        std::fill_n(r.signal.data() + epoch_length * 2, epoch_length, 11.0);
        std::fill_n(r.signal.data() + epoch_length * 3, epoch_length, 5.0);

        std::vector<SleepEpoch> e = {
            {Stage::rem, 23 * 3600 + 59 * 60 + 30},
            {Stage::nrem, 0},
            {Stage::nrem, 30},
            {Stage::wake, 60}
        };

        Results results;
        analyze_sleep(r, e, results);
        CHECK(eq(results.rem_rms, 3.0));
        CHECK(eq(results.nrem_rms, 9.5));
        CHECK(eq(results.sleep_efficiency, 75.0));
        CHECK(eq(results.awakenings, 1.0));
        CHECK(eq(results.rem_percent, 25.0));
        CHECK(eq(results.nrem_percent, 50.0));
        CHECK(eq(results.wake_percent, 25.0));

        // First TXT epoch starts 30 s after EDF across midnight -> skips first epoch (3.0)
        std::vector<SleepEpoch> shifted = {
            {Stage::rem, 0},
            {Stage::nrem, 30}
        };
        Results shifted_res;
        analyze_sleep(r, shifted, shifted_res);
        CHECK(eq(shifted_res.rem_rms, 8.0));
        CHECK(eq(shifted_res.nrem_rms, 11.0));

        // 4. CSV formatting
        std::ostringstream csv;
        write_csv_header(csv);
        write_csv_row(csv, "n1", "Control", results);
        CHECK(csv.str().find("ID;Group;") == 0);
        CHECK(csv.str().find("n1;Control;") != std::string::npos);
    }

    // 5. Full recording analysis (1-epoch 12 Hz sine wave)
    {
        Recording r;
        r.signal.resize(epoch_length);
        for (std::size_t i = 0; i < r.signal.size(); ++i) {
            r.signal[i] = std::sin(2.0 * pi * 12.0 * static_cast<double>(i) / sample_rate);
        }
        const Results res = analyze_recording(r);
        CHECK(eq(res.mean_rms, std::sqrt(0.5), 1e-6));
        CHECK(std::abs(res.median_frequency - 12.0) < 0.5);
        CHECK(std::isfinite(res.sample_entropy));
    }

    // 6. TXT sleep stages parsing
    {
        TempFile tmp{std::filesystem::temp_directory_path() / "emg_cpp20_test_sleep.txt"};
        {
            std::ofstream f(tmp.path);
            f << "Sleep Stage\tTime [hh:mm:ss]\tEvent\tDuration[s]\n"
              << "R\t23:59:30\tSLEEP staging\t30\n"
              << "S2\t00:00:00\tSLEEP staging\t30\n"
              << "S4\t00:00:30\tSLEEP staging\t30\n"
              << "W\t00:01:00\tSLEEP staging\t30\n"
              << "S1\t00:01:30\tOTHER\t30\n";
        }
        const auto parsed = load_sleep_stages(tmp.path);
        CHECK(parsed.size() == 4);
        CHECK(parsed[0].stage == Stage::rem);
        CHECK(parsed[1].stage == Stage::nrem);
        CHECK(parsed[2].stage == Stage::nrem);
        CHECK(parsed[3].stage == Stage::wake);
    }

    // 7. FFT resampling (no-pad constant + auto_pad sine downsampling 256 Hz -> 128 Hz)
    {
        auto changed_rate = resample_fft(std::vector<double>(10, 7.0), 2.0, false);
        CHECK(changed_rate.size() == 20);
        for (double v : changed_rate) {
            CHECK(eq(v, 7.0, 1e-8));
        }

        std::vector<double> sine_256(512);
        for (std::size_t i = 0; i < sine_256.size(); ++i) {
            sine_256[i] = std::sin(2.0 * pi * 8.0 * static_cast<double>(i) / 256.0);
        }
        const auto sine_128 = resample_fft(std::move(sine_256), 0.5, true);
        CHECK(sine_128.size() == 256);
        for (std::size_t i = 32; i < 224; ++i) {
            const double expected = std::sin(2.0 * pi * 8.0 * static_cast<double>(i) / 128.0);
            CHECK(eq(sine_128[i], expected, 1e-3));
        }
    }

    // 8. Median frequency (12 Hz sine wave)
    {
        std::vector<double> signal(window_length);
        for (std::size_t i = 0; i < signal.size(); ++i) {
            signal[i] = std::sin(2.0 * pi * 12.0 * static_cast<double>(i) / sample_rate);
        }
        CHECK(std::abs(median_frequency(signal) - 12.0) < 0.5);
    }

    // 9. Synthetic EDF parsing (single uV channel + differential CHIN1/CHIN2 mV with num_records=-1)
    {
        TempFile edf1{std::filesystem::temp_directory_path() / "emg_cpp20_test_single.edf"};
        write_synthetic_edf(edf1.path, "22.15.30", "2", 2, {
            {"EMG1-EMG2", "uV", -100.0, 100.0, -1000.0, 1000.0, std::vector<std::int16_t>(256, -250)}
        });
        const auto rec1 = load_recording(edf1.path);
        CHECK(rec1.start_seconds == 22 * 3600 + 15 * 60 + 30);
        CHECK(rec1.signal.size() == 256);
        for (double v : rec1.signal) {
            CHECK(eq(v, 25.0, 1e-6));
        }

        TempFile edf2{std::filesystem::temp_directory_path() / "emg_cpp20_test_chin.edf"};
        write_synthetic_edf(edf2.path, "00.05.00", "-1", 1, {
            {"CHIN1", "mV", -1.0, 1.0, -1000.0, 1000.0, std::vector<std::int16_t>(128, 20)},
            {"CHIN2", "mV", -1.0, 1.0, -1000.0, 1000.0, std::vector<std::int16_t>(128, -5)}
        });
        const auto rec2 = load_recording(edf2.path);
        CHECK(rec2.start_seconds == 5 * 60);
        CHECK(rec2.signal.size() == 128);
        for (double v : rec2.signal) {
            CHECK(eq(v, 25.0, 1e-6));
        }
    }

    std::cout << "Wszystkie testy jednostkowe zakończyły się pomyślnie.\n";
    return 0;
}
