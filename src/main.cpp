#include "emg/analysis.hpp"
#include "emg/io.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <locale>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

namespace fs = std::filesystem;

namespace {

/**
 * @brief Opis pojedynczego zadania przetwarzania danych uczestnika.
 */
struct SubjectTask {
    const char* id;    ///< Identyfikator badanego (baza nazw plików `.edf` i `.txt`).
    const char* group; ///< Nazwa grupy badawczej zapisywana w pliku CSV.
};

/**
 * @brief Funkcja robocza wątku pobierająca i przetwarzająca zadania z kolejki atomowej.
 *
 * Dla każdego zadania wczytuje plik `.edf`, wykonuje analizę ogólną EMG, a następnie
 * opcjonalnie wczytuje plik `.txt` i oblicza metryki snu.
 *
 * @param directory Katalog z plikami wejściowymi `.edf` oraz `.txt`.
 * @param tasks Lista zadań uczestników do przetworzenia.
 * @param task_counter Wspólny licznik atomowy indeksów kolejnych zadań.
 * @param[out] results Bufor wynikowy indeksowany zgodnie z @p tasks.
 * @param[out] success Flagi powodzenia przetwarzania dla każdego zadania (`1` = sukces).
 * @param print_mutex Muteks synchronizujący wpisy na standardowe wyjście i wyjście błędów.
 */
void run_worker(const fs::path& directory,
                const std::vector<SubjectTask>& tasks,
                std::atomic<std::size_t>& task_counter,
                std::vector<emg::Results>& results,
                std::vector<char>& success,
                std::mutex& print_mutex) {
    while (true) {
        const std::size_t idx = task_counter.fetch_add(1, std::memory_order_relaxed);
        if (idx >= tasks.size()) {
            break;
        }

        const auto& task = tasks[idx];
        try {
            const auto edf_path = directory / (std::string(task.id) + ".edf");
            const auto txt_path = directory / (std::string(task.id) + ".txt");

            const auto recording = emg::load_recording(edf_path);
            auto res = emg::analyze_recording(recording);

            try {
                const auto stages = emg::load_sleep_stages(txt_path);
                emg::analyze_sleep(recording, stages, res);
            } catch (const std::exception& sleep_err) {
                std::lock_guard lock(print_mutex);
                std::cerr << "OSTRZEŻENIE " << task.id << ": pominięto analizę snu: " << sleep_err.what() << '\n';
            }

            results[idx] = res;
            success[idx] = 1;

            {
                std::lock_guard<std::mutex> lock(print_mutex);
                std::cout << "Przetworzono: " << task.id << std::endl;
            }
        } catch (const std::exception& err) {
            std::lock_guard<std::mutex> lock(print_mutex);
            std::cerr << "BŁĄD " << task.id << ": " << err.what() << '\n';
        }
    }
}

/**
 * @brief Uruchamia wielowątkowe przetwarzanie wszystkich uczestników i zapisuje wyniki do CSV.
 *
 * @param argc Liczba argumentów wywołania programu (do walidacji składni).
 * @param directory Katalog zawierający pliki danych `.edf` i `.txt`.
 * @param output Ścieżka docelowego pliku wynikowego CSV.
 * @return Kod wyjścia (`0`, gdy przetworzono wszystkie zadania; `1` w przypadku błędu lub braków).
 */
int run(int argc, const fs::path& directory, const fs::path& output) {
    if (argc > 3) {
        std::cerr << "Sposób użycia: emg [katalog_danych [wyniki.csv]]\n";
        return 1;
    }

    if (!fs::is_directory(directory)) {
        std::cerr << "Katalog danych nie istnieje: " << directory.string() << '\n';
        return 1;
    }

    const auto parent = output.parent_path();
    if (!parent.empty()) {
        std::error_code ec;
        fs::create_directories(parent, ec);
    }

    std::ofstream csv(output);
    if (!csv) {
        std::cerr << "Nie można utworzyć pliku wyjściowego CSV: " << output.string() << '\n';
        return 1;
    }
    csv.imbue(std::locale::classic());
    csv << std::setprecision(17);
    emg::write_csv_header(csv);

    constexpr std::array insomnia{"ins1", "ins2", "ins3", "ins4", "ins6", "ins7", "ins8", "ins9"};
    constexpr std::array control{"n1", "n2", "n3", "n5", "n6", "n7", "n9", "n10", "n11", "n13"};

    std::vector<SubjectTask> tasks;
    tasks.reserve(insomnia.size() + control.size());
    for (const char* id : insomnia) tasks.push_back({id, "Insomnia"});
    for (const char* id : control) tasks.push_back({id, "Control"});

    const std::size_t total_tasks = tasks.size();
    std::vector<emg::Results> results(total_tasks);
    std::vector<char> success(total_tasks, 0);

    const unsigned int hw_concurrency = std::thread::hardware_concurrency();
    const unsigned int thread_count = std::max(1u, std::min(hw_concurrency, static_cast<unsigned int>(total_tasks)));

    std::atomic<std::size_t> task_counter{0};
    std::mutex print_mutex;
    std::vector<std::thread> workers;
    workers.reserve(thread_count);

    const auto t_start = std::chrono::steady_clock::now();

    for (unsigned int t = 0; t < thread_count; ++t) {
        workers.emplace_back(run_worker,
                             std::cref(directory),
                             std::cref(tasks),
                             std::ref(task_counter),
                             std::ref(results),
                             std::ref(success),
                             std::ref(print_mutex));
    }

    for (auto& w : workers) {
        w.join();
    }

    const auto t_end = std::chrono::steady_clock::now();
    const double elapsed_sec = std::chrono::duration<double>(t_end - t_start).count();

    std::size_t rows_written = 0;
    for (std::size_t i = 0; i < total_tasks; ++i) {
        if (success[i]) {
            emg::write_csv_row(csv, tasks[i].id, tasks[i].group, results[i]);
            ++rows_written;
        }
    }
    csv.close();
    if (!csv) {
        std::cerr << "Błąd zapisu pliku wyjściowego CSV: " << output.string() << '\n';
        return 1;
    }

    std::cout << "Zapisano wierszy: " << rows_written << " w czasie "
              << std::fixed << std::setprecision(2) << elapsed_sec << "s ("
              << thread_count << " wątków)\n";

    return rows_written == total_tasks ? 0 : 1;
}

} 

/**
 * @brief Punkt wejścia aplikacji analizy sygnałów EMG.
 *
 * Składnia: `emg [katalog_danych [wyniki.csv]]`.
 *
 * @param argc Liczba argumentów wiersza poleceń.
 * @param argv Tablica argumentów wiersza poleceń.
 * @return Kod wyjścia programu (`0` przy powodzeniu, `1` przy błędzie).
 */
int main(int argc, char* argv[]) {
    try {
        const fs::path directory = argc >= 2 ? fs::path(argv[1]) : fs::current_path();
        const fs::path output = argc >= 3 ? fs::path(argv[2]) : fs::current_path() / "emg_results_cpp.csv";
        return run(argc, directory, output);
    } catch (const std::exception& error) {
        std::cerr << "BŁĄD KRYTYCZNY: " << error.what() << '\n';
        return 1;
    }
}
