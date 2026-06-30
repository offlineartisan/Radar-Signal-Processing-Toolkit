#pragma once

#include <complex>
#include <vector>
#include <string>

namespace radar_toolkit {

using Complex = std::complex<double>;
using ComplexVec = std::vector<Complex>;

/// A sampled radar signal (I/Q samples) plus the metadata needed to
/// interpret it (sample rate). Carrying the sample rate alongside the
/// data removes a whole class of bugs present in the original toolkit,
/// where Fs had to be passed around separately and could get out of sync
/// with the data it described.
struct Signal {
    ComplexVec samples;
    double sample_rate_hz = 1.0;

    [[nodiscard]] std::size_t size() const noexcept { return samples.size(); }
    [[nodiscard]] bool empty() const noexcept { return samples.empty(); }

    [[nodiscard]] double duration_s() const noexcept {
        return sample_rate_hz > 0.0 ? static_cast<double>(samples.size()) / sample_rate_hz : 0.0;
    }
};

/// Parameters describing a radar waveform / scenario. Centralizing these
/// (rather than scattering primitives through function signatures, as in
/// the original toolkit) makes batch configuration and validation much
/// simpler.
struct RadarParameters {
    double center_frequency_hz = 1.0e9;   // 1 GHz
    double bandwidth_hz = 100.0e6;        // 100 MHz
    double pulse_width_s = 10.0e-6;       // 10 us
    double sample_rate_hz = 200.0e6;      // 200 MHz
    double prf_hz = 5000.0;               // pulse repetition frequency
    int num_pulses = 64;                  // pulses per CPI for Doppler processing

    [[nodiscard]] bool valid() const noexcept {
        return center_frequency_hz > 0 && bandwidth_hz > 0 && pulse_width_s > 0 &&
               sample_rate_hz > 2.0 * bandwidth_hz && prf_hz > 0 && num_pulses > 0;
    }
};

/// A single detection produced by CFAR processing.
struct Detection {
    std::size_t range_index = 0;
    double range_m = 0.0;
    double amplitude = 0.0;
    double threshold = 0.0;
    int doppler_index = -1;     // -1 if Doppler processing was not performed
    double velocity_mps = 0.0;
};

enum class WindowType { None, Hann, Hamming, Blackman };

} // namespace radar_toolkit