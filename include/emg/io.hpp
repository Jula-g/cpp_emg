#pragma once

#include "emg/types.hpp"
#include <filesystem>
#include <iosfwd>
#include <string_view>
#include <vector>

namespace emg {

Recording load_recording(const std::filesystem::path& file);
std::vector<SleepEpoch> load_sleep_stages(const std::filesystem::path& file);

void write_csv_header(std::ostream& out);
void write_csv_row(std::ostream& out, std::string_view id,
                   std::string_view group, const Results& result);

} // namespace emg
