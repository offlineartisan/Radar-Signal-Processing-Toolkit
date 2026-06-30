#pragma once

#include "types.hpp"

namespace radar_toolkit::fft {

/// In-place iterative radix-2 Cooley-Tukey FFT. Requires data.size() to be
/// a power of two. This replaces the original toolkit's basic recursive
/// FFT: it is iterative (no recursion overhead / stack depth limits),
/// uses precomputed twiddle factors and bit-reversal permutation, and is
/// noticeably faster for large pulse counts / range-Doppler maps.
void fft_radix2(ComplexVec& data, bool inverse = false);

/// Forward/inverse FFT for ARBITRARY length N (not just powers of two),
/// implemented via the Bluestein chirp-z transform. The original toolkit
/// only worked correctly for power-of-two sizes, silently truncating or
/// zero-padding otherwise; this directly addresses that limitation.
ComplexVec fft(const ComplexVec& data, bool inverse = false);

/// Convenience: zero-pad (or truncate) to the next power of two and run
/// the fast radix-2 path. Useful when exact bin alignment with the input
/// length doesn't matter (e.g. quick spectral estimates).
ComplexVec fft_pow2_padded(const ComplexVec& data, bool inverse = false);

[[nodiscard]] bool is_power_of_two(std::size_t n) noexcept;
[[nodiscard]] std::size_t next_power_of_two(std::size_t n) noexcept;

} // namespace radar_toolkit::fft