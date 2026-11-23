cmake_minimum_required(VERSION 3.21)
project(EMG_CPP VERSION 1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Place dependencies under external/ to build without internet. Otherwise,
# CMake fetches PocketFFT's upstream C++ header on first build.
include(FetchContent)
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/external/pocketfft/pocketfft_hdronly.h")
    set(POCKETFFT_DIR "${CMAKE_CURRENT_SOURCE_DIR}/external/pocketfft")
else()
    FetchContent_Declare(pocketfft
        URL https://github.com/mreineck/pocketfft/archive/refs/heads/cpp.zip
        DOWNLOAD_EXTRACT_TIMESTAMP TRUE
        SOURCE_SUBDIR no_cmake_in_this_dependency)
    FetchContent_MakeAvailable(pocketfft)
    set(POCKETFFT_DIR "${pocketfft_SOURCE_DIR}")
endif()

add_library(emg_core STATIC src/io.cpp src/fft.cpp src/analysis.cpp)
target_include_directories(emg_core PUBLIC include PRIVATE "${POCKETFFT_DIR}")

if(MSVC)
    target_compile_options(emg_core PUBLIC $<$<NOT:$<CONFIG:Debug>>:/O2> /W4 /permissive-)
else()
    target_compile_options(emg_core PUBLIC $<$<NOT:$<CONFIG:Debug>>:-O3> -Wall -Wextra -Wpedantic)
endif()

add_executable(emg src/main.cpp)
target_link_libraries(emg PRIVATE emg_core)

include(CTest)
if(BUILD_TESTING)
    add_executable(emg_tests tests/test_analysis.cpp)
    target_link_libraries(emg_tests PRIVATE emg_core)
    add_test(NAME emg_tests COMMAND emg_tests)
endif()
