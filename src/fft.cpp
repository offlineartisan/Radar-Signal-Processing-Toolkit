#include "../include/fft.hpp"

#include <cmath>
#include <stdexcept>

namespace radar_toolkit::fft {

bool is_power_of_two(std::size_t n) noexcept {
    return n != 0 && (n & (n - 1)) == 0;
}

std::size_t next_power_of_two(std::size_t n) noexcept {
    std::size_t p = 1;
    while (p < n) p <<= 1;
    return p;
}

void fft_radix2(ComplexVec& data, bool inverse) {
    const std::size_t n = data.size();
    if (n == 0) return;
    if (!is_power_of_two(n)) {
        throw std::invalid_argument("fft_radix2: size must be a power of two");
    }

    // Bit-reversal permutation
    for (std::size_t i = 1, j = 0; i < n; ++i) {
        std::size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(data[i], data[j]);
    }

    const double sign = inverse ? 1.0 : -1.0;
    for (std::size_t len = 2; len <= n; len <<= 1) {
        const double angle = sign * 2.0 * M_PI / static_cast<double>(len);
        const Complex wlen(std::cos(angle), std::sin(angle));
        for (std::size_t i = 0; i < n; i += len) {
            Complex w(1.0, 0.0);
            for (std::size_t k = 0; k < len / 2; ++k) {
                Complex u = data[i + k];
                Complex v = data[i + k + len / 2] * w;
                data[i + k] = u + v;
                data[i + k + len / 2] = u - v;
                w *= wlen;
            }
        }
    }

    if (inverse) {
        for (auto& x : data) x /= static_cast<double>(n);
    }
}

ComplexVec fft_pow2_padded(const ComplexVec& data, bool inverse) {
    const std::size_t padded = next_power_of_two(data.size() == 0 ? 1 : data.size());
    ComplexVec out(padded, Complex(0.0, 0.0));
    std::copy(data.begin(), data.end(), out.begin());
    fft_radix2(out, inverse);
    return out;
}

// Bluestein's algorithm: turns an arbitrary-length DFT into a power-of-two
// convolution, allowing correct FFTs for any N (not just powers of two).
ComplexVec fft(const ComplexVec& data, bool inverse) {
    const std::size_t n = data.size();
    if (n == 0) return {};
    if (is_power_of_two(n)) {
        ComplexVec out = data;
        fft_radix2(out, inverse);
        return out;
    }

    const double sign = inverse ? 1.0 : -1.0;

    // Precompute chirp: w[k] = exp(sign * i * pi * k^2 / n)
    ComplexVec chirp(n);
    for (std::size_t k = 0; k < n; ++k) {
        // Use (k*k) mod (2n) to keep the angle numerically well-behaved.
        const double angle = sign * M_PI * (static_cast<double>((k * k) % (2 * n))) / static_cast<double>(n);
        chirp[k] = Complex(std::cos(angle), std::sin(angle));
    }

    const std::size_t m = next_power_of_two(2 * n - 1);
    ComplexVec a(m, Complex(0.0, 0.0));
    ComplexVec b(m, Complex(0.0, 0.0));

    for (std::size_t k = 0; k < n; ++k) {
        a[k] = data[k] * chirp[k];
    }
    b[0] = std::conj(chirp[0]);
    for (std::size_t k = 1; k < n; ++k) {
        b[k] = b[m - k] = std::conj(chirp[k]);
    }

    fft_radix2(a, false);
    fft_radix2(b, false);
    for (std::size_t i = 0; i < m; ++i) a[i] *= b[i];
    fft_radix2(a, true);

    ComplexVec result(n);
    for (std::size_t k = 0; k < n; ++k) {
        result[k] = a[k] * chirp[k];
    }

    if (inverse) {
        for (auto& x : result) x /= static_cast<double>(n);
    }
    return result;
}

} // namespace radar_toolkit::fft
