#include <gtest/gtest.h>
#include "../include/fft.hpp"
#include "../include/signal_processor.h"

using namespace radar_toolkit;

TEST(Fft, PowerOfTwoDetection) {
    EXPECT_TRUE(fft::is_power_of_two(1));
    EXPECT_TRUE(fft::is_power_of_two(2));
    EXPECT_TRUE(fft::is_power_of_two(64));
    EXPECT_FALSE(fft::is_power_of_two(0));
    EXPECT_FALSE(fft::is_power_of_two(7));
    EXPECT_FALSE(fft::is_power_of_two(100));
}

TEST(Fft, NextPowerOfTwo) {
    EXPECT_EQ(fft::next_power_of_two(1), 1u);
    EXPECT_EQ(fft::next_power_of_two(5), 8u);
    EXPECT_EQ(fft::next_power_of_two(64), 64u);
    EXPECT_EQ(fft::next_power_of_two(65), 128u);
}

TEST(Fft, ForwardInverseRoundTripRadix2) {
    ComplexVec data = {{1, 0}, {2, 1}, {-1, 0.5}, {0, -1}, {3, 0}, {0, 0}, {-2, 2}, {1, 1}};
    ComplexVec original = data;

    fft::fft_radix2(data, false);
    fft::fft_radix2(data, true);

    ASSERT_EQ(data.size(), original.size());
    for (std::size_t i = 0; i < data.size(); ++i) {
        EXPECT_NEAR(data[i].real(), original[i].real(), 1e-9);
        EXPECT_NEAR(data[i].imag(), original[i].imag(), 1e-9);
    }
}

TEST(Fft, ArbitraryLengthRoundTrip) {
    // Non-power-of-two length: exercises the Bluestein path, which the
    // original toolkit's basic FFT could not handle correctly.
    ComplexVec data = {{1, 0}, {2, -1}, {0.5, 0.5}, {-1, 3}, {2, 2}, {0, 0}, {-3, 1}};
    ComplexVec spectrum = fft::fft(data, false);
    ComplexVec back = fft::fft(spectrum, true);

    ASSERT_EQ(back.size(), data.size());
    for (std::size_t i = 0; i < data.size(); ++i) {
        EXPECT_NEAR(back[i].real(), data[i].real(), 1e-6);
        EXPECT_NEAR(back[i].imag(), data[i].imag(), 1e-6);
    }
}

TEST(Fft, DcComponentMatchesSum) {
    ComplexVec data = {{1, 0}, {2, 0}, {3, 0}, {4, 0}, {5, 0}};
    ComplexVec spectrum = fft::fft(data, false);
    EXPECT_NEAR(spectrum[0].real(), 15.0, 1e-9);
    EXPECT_NEAR(spectrum[0].imag(), 0.0, 1e-9);
}

TEST(Fft, RadixTwoThrowsOnNonPowerOfTwo) {
    ComplexVec data(5, Complex(1.0, 0.0));
    EXPECT_THROW(fft::fft_radix2(data, false), std::invalid_argument);
}

TEST(Fft, EmptyInputReturnsEmpty) {
    ComplexVec empty;
    EXPECT_TRUE(fft::fft(empty, false).empty());
}

TEST(Fft, SignalProcessorForwardBin) {
    // One positive cycle in four samples peaks in bin 1, not its mirror in bin 3.
    const ComplexVec tone = {{1, 0}, {0, 1}, {-1, 0}, {0, -1}};
    const auto map = RadarToolkit::SignalProcessor::rangeDopplerMap({tone}, 1.0, 4.0);
    ASSERT_EQ(map.size(), 1u);
    ASSERT_EQ(map[0].size(), tone.size());
    EXPECT_NEAR(map[0][1], 4.0, 1e-9);
    EXPECT_NEAR(map[0][3], 0.0, 1e-9);
}
