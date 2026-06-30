cmake_minimum_required(VERSION 3.16)
project(RadarToolkit LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

add_compile_options(-Wall -Wextra)

# --- Core library -----------------------------------------------------
add_library(radar_toolkit_lib
    src/fft.cpp
    src/signal_generator.cpp
    src/signal_processor.cpp
    src/signal_analyzer.cpp
    src/cfar.cpp
    src/file_io.cpp
)
target_include_directories(radar_toolkit_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
find_package(Threads REQUIRED)
target_link_libraries(radar_toolkit_lib PUBLIC Threads::Threads)

# --- CLI executable -----------------------------------------------------
add_executable(radar_toolkit src/main.cpp)
target_link_libraries(radar_toolkit PRIVATE radar_toolkit_lib)

# --- Tests --------------------------------------------------------------
option(RADAR_TOOLKIT_BUILD_TESTS "Build unit tests" ON)
if(RADAR_TOOLKIT_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()
