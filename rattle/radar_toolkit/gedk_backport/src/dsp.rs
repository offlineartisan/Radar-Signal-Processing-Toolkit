use std::cell::RefCell;
use std::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Sub};

#[derive(Default)]
struct RadarScratch {
    #[cfg(feature = "rattle")]
    idx_buf: Vec<u32>,
    sig_re: Vec<f64>,
    sig_im: Vec<f64>,
    ref_re: Vec<f64>,
    ref_im: Vec<f64>,
    out_re: Vec<f64>,
    out_im: Vec<f64>,
    // Cached iterative radix-2 twiddles for power-of-2 length `fft_n` (forward +2*pi/len)
    fft_n: usize,
    bitrev: Vec<usize>,
    stage_tw_re: Vec<Vec<f64>>,
    stage_tw_im: Vec<Vec<f64>>,
}

impl RadarScratch {
    fn ensure_fft(&mut self, n: usize) {
        if self.fft_n == n {
            return;
        }
        self.fft_n = n;
        self.bitrev.resize(n, 0);
        let mut j = 0usize;
        self.bitrev[0] = 0;
        for i in 1..n {
            let mut bit = n >> 1;
            while (j & bit) != 0 {
                j ^= bit;
                bit >>= 1;
            }
            j ^= bit;
            self.bitrev[i] = j;
        }
        self.stage_tw_re.clear();
        self.stage_tw_im.clear();
        let mut len = 2usize;
        while len <= n {
            let half = len / 2;
            let angle = 2.0 * PI / (len as f64);
            let wn = Complex::new(angle.cos(), angle.sin());
            let mut tw_re = Vec::with_capacity(half);
            let mut tw_im = Vec::with_capacity(half);
            let mut w = Complex::new(1.0, 0.0);
            for _ in 0..half {
                tw_re.push(w.re);
                tw_im.push(w.im);
                w *= wn;
            }
            self.stage_tw_re.push(tw_re);
            self.stage_tw_im.push(tw_im);
            len <<= 1;
        }
    }
}

thread_local! {
    static RADAR_SCRATCH: RefCell<RadarScratch> = RefCell::new(RadarScratch::default());
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn cfar_detect_rust_avx2(
    profile: &[f64],
    g: usize,
    t: usize,
    alpha: f64,
    method: CfarMethod,
    out: &mut Vec<u32>,
) {
    let n = profile.len();
    let window = g + t;
    let end_cut = n - window;
    let denom_ca = (2 * t) as f64;
    let denom_t = t as f64;
    let mut cut = window;
    while cut + 4 <= end_cut {
        let th: [f64; 4] = match method {
            CfarMethod::CellAveraging => {
                let mut sum = [0.0_f64; 4];
                for k in 1..=t {
                    let s = &profile[cut + g + k..cut + g + k + 4];
                    for l in 0..4 {
                        sum[l] += s[l];
                    }
                }
                for k in 1..=t {
                    let s = &profile[cut - g - k..cut - g - k + 4];
                    for l in 0..4 {
                        sum[l] += s[l];
                    }
                }
                [
                    alpha * (sum[0] / denom_ca),
                    alpha * (sum[1] / denom_ca),
                    alpha * (sum[2] / denom_ca),
                    alpha * (sum[3] / denom_ca),
                ]
            }
            CfarMethod::GreatestOf | CfarMethod::SmallestOf => {
                let mut lead = [0.0_f64; 4];
                let mut lag = [0.0_f64; 4];
                for k in 1..=t {
                    let s1 = &profile[cut + g + k..cut + g + k + 4];
                    let s2 = &profile[cut - g - k..cut - g - k + 4];
                    for l in 0..4 {
                        lead[l] += s1[l];
                        lag[l] += s2[l];
                    }
                }
                let mut out_th = [0.0_f64; 4];
                for l in 0..4 {
                    let lm = lead[l] / denom_t;
                    let gm = lag[l] / denom_t;
                    let noise = if method == CfarMethod::GreatestOf {
                        if lm < gm { gm } else { lm }
                    } else if gm < lm {
                        gm
                    } else {
                        lm
                    };
                    out_th[l] = alpha * noise;
                }
                out_th
            }
            CfarMethod::OrderStatistic => unreachable!(),
        };
        for l in 0..4 {
            if profile[cut + l] > th[l] {
                out.push((cut + l) as u32);
            }
        }
        cut += 4;
    }
    while cut < end_cut {
        let noise = match method {
            CfarMethod::CellAveraging => {
                let mut sum = 0.0;
                for k in 1..=t {
                    sum += profile[cut + g + k];
                }
                for k in 1..=t {
                    sum += profile[cut - g - k];
                }
                sum / denom_ca
            }
            CfarMethod::GreatestOf => {
                let (lm, gm) = leading_lagging_means(profile, cut, g, t);
                if lm < gm { gm } else { lm }
            }
            CfarMethod::SmallestOf => {
                let (lm, gm) = leading_lagging_means(profile, cut, g, t);
                if gm < lm { gm } else { lm }
            }
            CfarMethod::OrderStatistic => unreachable!(),
        };
        if profile[cut] > alpha * noise {
            out.push(cut as u32);
        }
        cut += 1;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn matched_filter_rust_avx2(
    sig_re: &[f64],
    sig_im: &[f64],
    ref_re: &[f64],
    ref_im: &[f64],
    output: &mut [Complex],
) {
    let sig_len = sig_re.len();
    let ref_len = ref_re.len();
    let prefix_end = ref_len.min(sig_len);
    for i in 0..prefix_end {
        let mut ar = 0.0_f64;
        let mut ai = 0.0_f64;
        for j in 0..=i {
            let sr = sig_re[i - j];
            let si = sig_im[i - j];
            let rr = ref_re[j];
            let nr = -ref_im[j];
            ar += sr * rr - si * nr;
            ai += sr * nr + si * rr;
        }
        output[i] = Complex::new(ar, ai);
    }
    let mut i = prefix_end;
    while i + 4 <= sig_len {
        let mut ar = [0.0_f64; 4];
        let mut ai = [0.0_f64; 4];
        for j in 0..ref_len {
            let sr = &sig_re[i - j..i - j + 4];
            let si = &sig_im[i - j..i - j + 4];
            let rr = ref_re[j];
            let nr = -ref_im[j];
            for l in 0..4 {
                ar[l] += sr[l] * rr - si[l] * nr;
                ai[l] += sr[l] * nr + si[l] * rr;
            }
        }
        for l in 0..4 {
            output[i + l] = Complex::new(ar[l], ai[l]);
        }
        i += 4;
    }
    while i < sig_len {
        let mut ar = 0.0_f64;
        let mut ai = 0.0_f64;
        for j in 0..ref_len {
            let sr = sig_re[i - j];
            let si = sig_im[i - j];
            let rr = ref_re[j];
            let nr = -ref_im[j];
            ar += sr * rr - si * nr;
            ai += sr * nr + si * rr;
        }
        output[i] = Complex::new(ar, ai);
        i += 1;
    }
}

pub const PI: f64 = 3.141_592_653_589_793;
pub const SPEED_OF_LIGHT: f64 = 3.0e8;

/// Interleaved IEEE-754 `f64` complex sample matching `std::complex<double>`.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Complex {
    pub re: f64,
    pub im: f64,
}

impl Complex {
    #[inline]
    pub const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    #[inline]
    pub const fn zero() -> Self {
        Self { re: 0.0, im: 0.0 }
    }

    #[inline]
    pub fn conj(self) -> Self {
        Self {
            re: self.re,
            im: -self.im,
        }
    }

    /// Squared magnitude, matching `std::norm`.
    #[inline]
    pub fn norm(self) -> f64 {
        self.re * self.re + self.im * self.im
    }

    /// Magnitude, matching `std::abs(std::complex<double>)`.
    #[inline]
    pub fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }

    #[inline]
    pub fn is_finite(self) -> bool {
        self.re.is_finite() && self.im.is_finite()
    }
}

impl Add for Complex {
    type Output = Self;

    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self {
            re: self.re + rhs.re,
            im: self.im + rhs.im,
        }
    }
}

impl AddAssign for Complex {
    #[inline]
    fn add_assign(&mut self, rhs: Self) {
        self.re += rhs.re;
        self.im += rhs.im;
    }
}

impl Sub for Complex {
    type Output = Self;

    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self {
            re: self.re - rhs.re,
            im: self.im - rhs.im,
        }
    }
}

impl Mul for Complex {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        Self {
            re: self.re * rhs.re - self.im * rhs.im,
            im: self.re * rhs.im + self.im * rhs.re,
        }
    }
}

impl MulAssign for Complex {
    #[inline]
    fn mul_assign(&mut self, rhs: Self) {
        *self = *self * rhs;
    }
}

impl Div<f64> for Complex {
    type Output = Self;

    #[inline]
    fn div(self, rhs: f64) -> Self {
        Self {
            re: self.re / rhs,
            im: self.im / rhs,
        }
    }
}

impl DivAssign<f64> for Complex {
    #[inline]
    fn div_assign(&mut self, rhs: f64) {
        self.re /= rhs;
        self.im /= rhs;
    }
}

/// CFAR variant matching `radar_toolkit::CfarMethod`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CfarMethod {
    CellAveraging,
    OrderStatistic,
    GreatestOf,
    SmallestOf,
}

/// CFAR configuration matching `radar_toolkit::CfarParameters`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CfarParameters {
    pub num_guard_cells: usize,
    pub num_training_cells: usize,
    pub pfa: f64,
    pub method: CfarMethod,
    pub os_rank_percentile: i32,
}

impl Default for CfarParameters {
    fn default() -> Self {
        Self {
            num_guard_cells: 2,
            num_training_cells: 8,
            pfa: 1e-4,
            method: CfarMethod::CellAveraging,
            os_rank_percentile: 75,
        }
    }
}

/// A single detection produced by CFAR processing (`radar_toolkit::Detection`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Detection {
    pub range_index: usize,
    pub range_m: f64,
    pub amplitude: f64,
    pub threshold: f64,
    pub doppler_index: i32,
    pub velocity_mps: f64,
}

/// CFAR detector matching `radar_toolkit::CfarDetector`.
#[derive(Clone, Copy, Debug)]
pub struct CfarDetector {
    params: CfarParameters,
}

impl Default for CfarDetector {
    fn default() -> Self {
        Self::new(CfarParameters::default())
    }
}

impl CfarDetector {
    pub const fn new(params: CfarParameters) -> Self {
        Self { params }
    }

    pub const fn parameters(&self) -> &CfarParameters {
        &self.params
    }

    pub fn set_parameters(&mut self, params: CfarParameters) {
        self.params = params;
    }

    #[inline]
    pub fn threshold_factor(&self, num_training: usize) -> f64 {
        if num_training == 0 {
            return 1.0;
        }
        let n = num_training as f64;
        n * (self.params.pfa.powf(-1.0 / n) - 1.0)
    }

    /// Detects targets in `range_profile`, returning full `Detection` records.
    pub fn detect(&self, range_profile: &[f64], range_resolution_m: f64) -> Vec<Detection> {
        let mut detections = Vec::new();
        self.detect_into(range_profile, range_resolution_m, &mut detections);
        detections
    }

    /// Detects targets in `range_profile` and appends full `Detection` records to `out`.
    pub fn detect_into(
        &self,
        range_profile: &[f64],
        range_resolution_m: f64,
        out: &mut Vec<Detection>,
    ) {
        let n = range_profile.len();
        let g = self.params.num_guard_cells;
        let t = self.params.num_training_cells;
        let window = g + t;

        if n == 0 || t == 0 || n <= 2 * window {
            return;
        }

        let alpha = self.threshold_factor(t);
        let mut os_scratch = if self.params.method == CfarMethod::OrderStatistic {
            Vec::with_capacity(2 * t)
        } else {
            Vec::new()
        };

        for cut in window..(n - window) {
            let noise_estimate = self.estimate_noise(range_profile, cut, g, t, &mut os_scratch);
            let threshold = alpha * noise_estimate;
            let cell_value = range_profile[cut];
            if cell_value > threshold {
                out.push(Detection {
                    range_index: cut,
                    range_m: (cut as f64) * range_resolution_m,
                    amplitude: cell_value,
                    threshold,
                    doppler_index: -1,
                    velocity_mps: 0.0,
                });
            }
        }
    }

    /// Detects targets in `range_profile` and writes matching cell indices into `out`.
    pub fn detect_indices_into(&self, range_profile: &[f64], out: &mut Vec<u32>) {
        out.clear();
        let n = range_profile.len();
        let g = self.params.num_guard_cells;
        let t = self.params.num_training_cells;
        let window = g + t;

        if n == 0 || t == 0 || n <= 2 * window {
            return;
        }

        let alpha = self.threshold_factor(t);

        if self.params.method != CfarMethod::OrderStatistic {
            #[cfg(feature = "rattle")]
            {
                let mode = crate::rattle_bridge::current_mode();
                if mode != crate::rattle_bridge::RattleMode::Rust {
                    let m_code = match self.params.method {
                        CfarMethod::CellAveraging => 0,
                        CfarMethod::GreatestOf => 1,
                        CfarMethod::SmallestOf => 2,
                        CfarMethod::OrderStatistic => unreachable!(),
                    };
                    RADAR_SCRATCH.with(|cell| {
                        let mut sc = cell.borrow_mut();
                        if sc.idx_buf.len() < n {
                            sc.idx_buf.resize(n, 0);
                        }
                        let cnt = crate::rattle_bridge::cfar_detect(
                            mode,
                            range_profile,
                            &mut sc.idx_buf[..n],
                            g,
                            t,
                            alpha,
                            m_code,
                        );
                        out.extend_from_slice(&sc.idx_buf[..cnt]);
                    });
                    return;
                }
            }
            #[cfg(target_arch = "x86_64")]
            if std::arch::is_x86_feature_detected!("avx2") {
                unsafe { cfar_detect_rust_avx2(range_profile, g, t, alpha, self.params.method, out) };
                return;
            }
        }

        let mut os_scratch = if self.params.method == CfarMethod::OrderStatistic {
            Vec::with_capacity(2 * t)
        } else {
            Vec::new()
        };

        for cut in window..(n - window) {
            let noise_estimate = self.estimate_noise(range_profile, cut, g, t, &mut os_scratch);
            let threshold = alpha * noise_estimate;
            if range_profile[cut] > threshold {
                out.push(cut as u32);
            }
        }
    }

    #[inline]
    fn estimate_noise(
        &self,
        range_profile: &[f64],
        cut: usize,
        g: usize,
        t: usize,
        os_scratch: &mut Vec<f64>,
    ) -> f64 {
        match self.params.method {
            CfarMethod::CellAveraging => {
                // Match upstream summation order: leading[0..t] then lagging[0..t].
                let mut sum = 0.0;
                for k in 1..=t {
                    sum += range_profile[cut + g + k];
                }
                for k in 1..=t {
                    sum += range_profile[cut - g - k];
                }
                sum / ((2 * t) as f64)
            }
            CfarMethod::GreatestOf => {
                let (lead_mean, lag_mean) = leading_lagging_means(range_profile, cut, g, t);
                if lead_mean < lag_mean {
                    lag_mean
                } else {
                    lead_mean
                }
            }
            CfarMethod::SmallestOf => {
                let (lead_mean, lag_mean) = leading_lagging_means(range_profile, cut, g, t);
                if lag_mean < lead_mean {
                    lag_mean
                } else {
                    lead_mean
                }
            }
            CfarMethod::OrderStatistic => {
                os_scratch.clear();
                for k in 1..=t {
                    os_scratch.push(range_profile[cut + g + k]);
                }
                for k in 1..=t {
                    os_scratch.push(range_profile[cut - g - k]);
                }
                os_scratch.sort_by(f64::total_cmp);
                let pct = self.params.os_rank_percentile.clamp(0, 100) as f64;
                let rank = (pct / 100.0 * ((os_scratch.len() - 1) as f64)) as usize;
                os_scratch[rank]
            }
        }
    }
}

#[inline]
fn leading_lagging_means(range_profile: &[f64], cut: usize, g: usize, t: usize) -> (f64, f64) {
    let mut lead_sum = 0.0;
    let mut lag_sum = 0.0;
    for k in 1..=t {
        lead_sum += range_profile[cut + g + k];
        lag_sum += range_profile[cut - g - k];
    }
    let denom = t as f64;
    (lead_sum / denom, lag_sum / denom)
}

/// Slice-oriented CFAR detection entry point matching `radar_toolkit::CfarDetector`.
pub fn cfar_detect_indices_into(
    range_profile: &[f64],
    guard_cells: usize,
    training_cells: usize,
    pfa: f64,
    method: CfarMethod,
    out: &mut Vec<u32>,
) {
    let det = CfarDetector::new(CfarParameters {
        num_guard_cells: guard_cells,
        num_training_cells: training_cells,
        pfa,
        method,
        os_rank_percentile: 75,
    });
    det.detect_indices_into(range_profile, out);
}

#[inline]
pub fn is_power_of_two(n: usize) -> bool {
    n != 0 && (n & (n - 1)) == 0
}

#[inline]
pub fn next_power_of_two(n: usize) -> usize {
    let mut p = 1usize;
    while p < n {
        p <<= 1;
    }
    p
}

/// In-place iterative radix-2 Cooley-Tukey FFT matching `radar_toolkit::fft::fft_radix2`.
pub fn fft_radix2(data: &mut [Complex], inverse: bool) {
    let n = data.len();
    if n == 0 {
        return;
    }
    assert!(
        is_power_of_two(n),
        "fft_radix2: size must be a power of two"
    );

    // Bit-reversal permutation.
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while (j & bit) != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            data.swap(i, j);
        }
    }

    let sign = if inverse { 1.0 } else { -1.0 };
    let mut len = 2usize;
    while len <= n {
        let angle = sign * 2.0 * PI / (len as f64);
        let wlen = Complex::new(angle.cos(), angle.sin());
        let half = len / 2;
        let mut i = 0usize;
        while i < n {
            let mut w = Complex::new(1.0, 0.0);
            for k in 0..half {
                let u = data[i + k];
                let v = data[i + k + half] * w;
                data[i + k] = u + v;
                data[i + k + half] = u - v;
                w *= wlen;
            }
            i += len;
        }
        len <<= 1;
    }

    if inverse {
        let denom = n as f64;
        for x in data.iter_mut() {
            *x /= denom;
        }
    }
}

/// Zero-padded radix-2 FFT matching `radar_toolkit::fft::fft_pow2_padded`.
pub fn fft_pow2_padded(data: &[Complex], inverse: bool) -> Vec<Complex> {
    let padded = next_power_of_two(if data.is_empty() { 1 } else { data.len() });
    let mut out = vec![Complex::zero(); padded];
    out[..data.len()].copy_from_slice(data);
    fft_radix2(&mut out, inverse);
    out
}

/// Arbitrary-length FFT via Bluestein's algorithm matching `radar_toolkit::fft::fft`.
pub fn fft(data: &[Complex], inverse: bool) -> Vec<Complex> {
    let n = data.len();
    if n == 0 {
        return Vec::new();
    }
    if is_power_of_two(n) {
        let mut out = data.to_vec();
        fft_radix2(&mut out, inverse);
        return out;
    }

    let sign = if inverse { 1.0 } else { -1.0 };
    let mut chirp = vec![Complex::zero(); n];
    for (k, c) in chirp.iter_mut().enumerate() {
        let rem = (k * k) % (2 * n);
        let angle = sign * PI * (rem as f64) / (n as f64);
        *c = Complex::new(angle.cos(), angle.sin());
    }

    let m = next_power_of_two(2 * n - 1);
    let mut a = vec![Complex::zero(); m];
    let mut b = vec![Complex::zero(); m];

    for k in 0..n {
        a[k] = data[k] * chirp[k];
    }
    b[0] = chirp[0].conj();
    for k in 1..n {
        let c = chirp[k].conj();
        b[k] = c;
        b[m - k] = c;
    }

    fft_radix2(&mut a, false);
    fft_radix2(&mut b, false);
    for (ai, bi) in a.iter_mut().zip(b.iter()) {
        *ai *= *bi;
    }
    fft_radix2(&mut a, true);

    let mut result = vec![Complex::zero(); n];
    for k in 0..n {
        result[k] = a[k] * chirp[k];
    }
    if inverse {
        let denom = n as f64;
        for x in &mut result {
            *x /= denom;
        }
    }
    result
}

/// Recursive radix-2 FFT matching `RadarToolkit::SignalProcessor::fft`.
///
/// NOTE: Unlike `radar_toolkit::fft::fft_radix2`, the upstream `SignalProcessor::fft`
/// uses `+2*pi/n` for `inverse == false` and `-2*pi/n` for `inverse == true`, with no
/// `1/n` normalization on inverse. Preserved verbatim for Regime B oracle parity.
pub fn signal_processor_fft(data: &mut [Complex], inverse: bool) {
    let n = data.len();
    if n <= 1 {
        return;
    }
    let half = n / 2;
    let mut even = Vec::with_capacity(half);
    let mut odd = Vec::with_capacity(half);
    for i in 0..half {
        even.push(data[i * 2]);
        odd.push(data[i * 2 + 1]);
    }

    signal_processor_fft(&mut even, inverse);
    signal_processor_fft(&mut odd, inverse);

    let angle = 2.0 * PI / (n as f64) * if inverse { -1.0 } else { 1.0 };
    let mut w = Complex::new(1.0, 0.0);
    let wn = Complex::new(angle.cos(), angle.sin());
    for i in 0..half {
        let t = w * odd[i];
        data[i] = even[i] + t;
        data[i + half] = even[i] - t;
        w *= wn;
    }
}

/// Matched filter matching `RadarToolkit::SignalProcessor::matchedFilter`.
pub fn matched_filter(signal: &[Complex], reference: &[Complex]) -> Vec<Complex> {
    let mut output = vec![Complex::zero(); signal.len()];
    matched_filter_into(signal, reference, &mut output);
    output
}

/// Slice-oriented matched filter writing into `output` (`output.len() >= signal.len()`).
pub fn matched_filter_into(signal: &[Complex], reference: &[Complex], output: &mut [Complex]) {
    assert!(output.len() >= signal.len());
    let sig_len = signal.len();
    let ref_len = reference.len();
    if sig_len == 0 {
        return;
    }
    RADAR_SCRATCH.with(|cell| {
        let mut sc = cell.borrow_mut();
        if sc.sig_re.len() < sig_len {
            sc.sig_re.resize(sig_len, 0.0);
            sc.sig_im.resize(sig_len, 0.0);
            sc.out_re.resize(sig_len, 0.0);
            sc.out_im.resize(sig_len, 0.0);
        }
        if sc.ref_re.len() < ref_len {
            sc.ref_re.resize(ref_len, 0.0);
            sc.ref_im.resize(ref_len, 0.0);
        }
        for i in 0..sig_len {
            sc.sig_re[i] = signal[i].re;
            sc.sig_im[i] = signal[i].im;
        }
        for j in 0..ref_len {
            sc.ref_re[j] = reference[j].re;
            sc.ref_im[j] = reference[j].im;
        }

        #[cfg(feature = "rattle")]
        {
            let mode = crate::rattle_bridge::current_mode();
            if mode != crate::rattle_bridge::RattleMode::Rust {
                let RadarScratch {
                    sig_re,
                    sig_im,
                    ref_re,
                    ref_im,
                    out_re,
                    out_im,
                    ..
                } = &mut *sc;
                crate::rattle_bridge::matched_filter(
                    mode,
                    &sig_re[..sig_len],
                    &sig_im[..sig_len],
                    &ref_re[..ref_len],
                    &ref_im[..ref_len],
                    &mut out_re[..sig_len],
                    &mut out_im[..sig_len],
                );
                for i in 0..sig_len {
                    output[i] = Complex::new(out_re[i], out_im[i]);
                }
                return;
            }
        }

        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            unsafe {
                matched_filter_rust_avx2(
                    &sc.sig_re[..sig_len],
                    &sc.sig_im[..sig_len],
                    &sc.ref_re[..ref_len],
                    &sc.ref_im[..ref_len],
                    &mut output[..sig_len],
                );
            }
            return;
        }

        for i in 0..sig_len {
            let mut acc = Complex::zero();
            let taps = ref_len.min(i + 1);
            for j in 0..taps {
                acc += signal[i - j] * reference[j].conj();
            }
            output[i] = acc;
        }
    });
}

/// Complex CA-CFAR matching `RadarToolkit::SignalProcessor::cfarDetection`.
pub fn cfar_detection_complex(
    signal: &[Complex],
    guard_cells: usize,
    training_cells: usize,
    pfa: f64,
) -> Vec<usize> {
    let mut detections = Vec::new();
    let window = guard_cells + training_cells;
    if training_cells == 0 || signal.len() <= 2 * window {
        return detections;
    }
    let threshold_factor = pfa.powf(-1.0 / (training_cells as f64)) - 1.0;

    for i in window..(signal.len() - window) {
        let mut noise_power = 0.0;
        let mut count = 0usize;

        for s in &signal[(i - window)..(i - guard_cells)] {
            noise_power += s.norm();
            count += 1;
        }
        for s in &signal[(i + guard_cells + 1)..=(i + window)] {
            noise_power += s.norm();
            count += 1;
        }

        noise_power /= count as f64;
        let threshold = noise_power * threshold_factor;
        if signal[i].norm() > threshold {
            detections.push(i);
        }
    }
    detections
}

/// Doppler filter matching `RadarToolkit::SignalProcessor::computeDoppler`.
pub fn compute_doppler(signal: &[Complex], f0: f64, fs: f64, velocity: f64) -> Vec<Complex> {
    let mut spectrum = signal.to_vec();
    signal_processor_fft(&mut spectrum, false);
    let doppler_shift = 2.0 * velocity * f0 / SPEED_OF_LIGHT;
    let n = spectrum.len();
    let bin_hz = fs / (n as f64);
    let mut result = vec![Complex::zero(); n];
    for (i, out_i) in result.iter_mut().enumerate() {
        let freq = (i as f64) * fs / (n as f64);
        if (freq - doppler_shift).abs() < bin_hz {
            *out_i = spectrum[i];
        }
    }
    result
}

/// Range-Doppler map matching `RadarToolkit::SignalProcessor::rangeDopplerMap`.
pub fn range_doppler_map(pulses: &[Vec<Complex>], _f0: f64, _fs: f64) -> Vec<Vec<f64>> {
    if pulses.is_empty() {
        return Vec::new();
    }
    let mut map = Vec::with_capacity(pulses.len());
    for pulse in pulses {
        let mut spectrum = pulse.clone();
        signal_processor_fft(&mut spectrum, false);
        map.push(spectrum.into_iter().map(Complex::abs).collect());
    }
    map
}

/// Flat row-major Range-Doppler map matching `RadarToolkit::SignalProcessor::rangeDopplerMap`.
pub fn range_doppler_map_flat_into(
    pulses: &[Complex],
    npulses: usize,
    nsamples: usize,
    out: &mut [f64],
) {
    assert_eq!(pulses.len(), npulses * nsamples);
    assert_eq!(out.len(), npulses * nsamples);
    if npulses == 0 || nsamples == 0 {
        return;
    }
    if !is_power_of_two(nsamples) {
        let mut spectrum = vec![Complex::zero(); nsamples];
        for p in 0..npulses {
            let base = p * nsamples;
            spectrum.copy_from_slice(&pulses[base..base + nsamples]);
            signal_processor_fft(&mut spectrum, false);
            for (j, s) in spectrum.iter().enumerate() {
                out[base + j] = s.abs();
            }
        }
        return;
    }

    RADAR_SCRATCH.with(|cell| {
        let mut sc = cell.borrow_mut();
        sc.ensure_fft(nsamples);
        if sc.sig_re.len() < nsamples {
            sc.sig_re.resize(nsamples, 0.0);
            sc.sig_im.resize(nsamples, 0.0);
        }
        #[cfg(feature = "rattle")]
        let use_rattle_opt =
            crate::rattle_bridge::current_mode() == crate::rattle_bridge::RattleMode::Opt;
        #[cfg(not(feature = "rattle"))]
        let use_rattle_opt = false;

        let n_stages = sc.stage_tw_re.len();
        for p in 0..npulses {
            let base = p * nsamples;
            let row = &pulses[base..base + nsamples];
            // Bit-reversed copy into SoA buffers (zero allocations).
            for i in 0..nsamples {
                let rev = sc.bitrev[i];
                sc.sig_re[i] = row[rev].re;
                sc.sig_im[i] = row[rev].im;
            }
            if use_rattle_opt {
                #[cfg(feature = "rattle")]
                {
                    let RadarScratch {
                        sig_re,
                        sig_im,
                        stage_tw_re,
                        stage_tw_im,
                        ..
                    } = &mut *sc;
                    for s_idx in 0..n_stages {
                        let half = 1usize << s_idx;
                        crate::rattle_bridge::radix2_stage_opt(
                            &mut sig_re[..nsamples],
                            &mut sig_im[..nsamples],
                            &stage_tw_re[s_idx],
                            &stage_tw_im[s_idx],
                            nsamples,
                            half,
                        );
                    }
                    crate::rattle_bridge::cpx_mag_batch_opt(
                        &sig_re[..nsamples],
                        &sig_im[..nsamples],
                        &mut out[base..base + nsamples],
                        nsamples,
                    );
                }
            } else {
                let RadarScratch {
                    sig_re,
                    sig_im,
                    stage_tw_re,
                    stage_tw_im,
                    ..
                } = &mut *sc;
                for s_idx in 0..n_stages {
                    let half = 1usize << s_idx;
                    let step = 2 * half;
                    let tw_re = &stage_tw_re[s_idx];
                    let tw_im = &stage_tw_im[s_idx];
                    let mut blk = 0usize;
                    while blk < nsamples {
                        for k in 0..half {
                            let i0 = blk + k;
                            let i1 = i0 + half;
                            let ur = sig_re[i0];
                            let ui = sig_im[i0];
                            let vr = sig_re[i1];
                            let vi = sig_im[i1];
                            let wr = tw_re[k];
                            let wi = tw_im[k];
                            let tr = wr * vr - wi * vi;
                            let ti = wr * vi + wi * vr;
                            sig_re[i0] = ur + tr;
                            sig_im[i0] = ui + ti;
                            sig_re[i1] = ur - tr;
                            sig_im[i1] = ui - ti;
                        }
                        blk += step;
                    }
                }
                for j in 0..nsamples {
                    out[base + j] = (sig_re[j] * sig_re[j] + sig_im[j] * sig_im[j]).sqrt();
                }
            }
        }
    });
}
