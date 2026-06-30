include(FetchContent)
FetchContent_Declare(
    googletest
    URL https://github.com/google/googletest/archive/refs/tags/v1.15.2.zip
)
# Prevent overriding parent project's compiler/linker settings on Windows
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

add_executable(radar_toolkit_tests
    test_fft.cpp
    test_cfar.cpp
)

target_link_libraries(radar_toolkit_tests PRIVATE radar_toolkit_lib GTest::gtest_main)
target_include_directories(radar_toolkit_tests PRIVATE ${CMAKE_SOURCE_DIR}/include)

include(GoogleTest)
gtest_discover_tests(radar_toolkit_tests)
