use std::fs;
use std::path::PathBuf;

use radar_toolkit_gedk::dsp::{
    CfarDetector, CfarMethod, CfarParameters, Complex, fft, fft_radix2, is_power_of_two,
    matched_filter, next_power_of_two, range_doppler_map_flat_into,
};

fn oracle_path(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("oracle")
        .join(rel)
}

fn read_f64_bin(rel: &str) -> Vec<f64> {
    let bytes = fs::read(oracle_path(rel)).expect("failed to read f64 fixture");
    assert_eq!(bytes.len() % 8, 0);
    bytes
        .chunks_exact(8)
        .map(|c| f64::from_le_bytes(c.try_into().unwrap()))
        .collect()
}

fn read_u32_bin(rel: &str) -> Vec<u32> {
    let bytes = fs::read(oracle_path(rel)).expect("failed to read u32 fixture");
    assert_eq!(bytes.len() % 4, 0);
    bytes
        .chunks_exact(4)
        .map(|c| u32::from_le_bytes(c.try_into().unwrap()))
        .collect()
}

fn read_cpx_bin(rel: &str) -> Vec<Complex> {
    let bytes = fs::read(oracle_path(rel)).expect("failed to read cpx64 fixture");
    assert_eq!(bytes.len() % 16, 0);
    bytes
        .chunks_exact(16)
        .map(|c| {
            let re = f64::from_le_bytes(c[0..8].try_into().unwrap());
            let im = f64::from_le_bytes(c[8..16].try_into().unwrap());
            Complex::new(re, im)
        })
        .collect()
}

fn max_ulp_diff_f64(a: f64, b: f64) -> u64 {
    if a == b {
        return 0;
    }
    let ua = a.to_bits() as i64;
    let ub = b.to_bits() as i64;
    let ua = if ua < 0 { i64::MIN - ua } else { ua };
    let ub = if ub < 0 { i64::MIN - ub } else { ub };
    ua.abs_diff(ub)
}

#[test]
fn cfar_oracle_parity() {
    let profile = read_f64_bin("inputs/cfar_profile_4096.f64.bin");
    assert_eq!(profile.len(), 4096);

    for (name, method, golden_rel) in [
        (
            "ca_cfar",
            CfarMethod::CellAveraging,
            "golden/ca_cfar_bins.u32.bin",
        ),
        (
            "go_cfar",
            CfarMethod::GreatestOf,
            "golden/go_cfar_bins.u32.bin",
        ),
        (
            "so_cfar",
            CfarMethod::SmallestOf,
            "golden/so_cfar_bins.u32.bin",
        ),
    ] {
        let golden = read_u32_bin(golden_rel);
        let det = CfarDetector::new(CfarParameters {
            num_guard_cells: 4,
            num_training_cells: 16,
            pfa: 1e-4,
            method,
            os_rank_percentile: 75,
        });
        let dets = det.detect(&profile, 1.5);
        let got: Vec<u32> = dets.iter().map(|d| d.range_index as u32).collect();
        let mut got_fast = Vec::new();
        det.detect_indices_into(&profile, &mut got_fast);

        let non_finite = dets
            .iter()
            .filter(|d| {
                !d.range_m.is_finite() || !d.amplitude.is_finite() || !d.threshold.is_finite()
            })
            .count();
        println!("{name}: detections={got:?} golden={golden:?} non_finite={non_finite}");
        assert_eq!(non_finite, 0, "{name} produced NaN/Inf");
        assert_eq!(got, golden, "{name} detect() mismatch");
        assert_eq!(got_fast, golden, "{name} detect_indices_into() mismatch");
    }
}

#[test]
fn matched_filter_oracle_parity() {
    let sig = read_cpx_bin("inputs/mf_sig_256.cpx64.bin");
    let reference = read_cpx_bin("inputs/mf_ref_32.cpx64.bin");
    let golden = read_cpx_bin("golden/mf_out_256.cpx64.bin");
    assert_eq!(sig.len(), 256);
    assert_eq!(reference.len(), 32);
    assert_eq!(golden.len(), 256);

    let got = matched_filter(&sig, &reference);
    assert_eq!(got.len(), golden.len());

    let mut max_abs_err = 0.0f64;
    let mut max_ulp = 0u64;
    let mut non_finite = 0usize;
    for (g, e) in got.iter().zip(golden.iter()) {
        if !g.is_finite() {
            non_finite += 1;
        }
        let re_err = (g.re - e.re).abs();
        let im_err = (g.im - e.im).abs();
        max_abs_err = max_abs_err.max(re_err).max(im_err);
        max_ulp = max_ulp
            .max(max_ulp_diff_f64(g.re, e.re))
            .max(max_ulp_diff_f64(g.im, e.im));
    }

    println!(
        "matched_filter: n={} max_abs_err={max_abs_err:.3e} max_ulp={max_ulp} non_finite={non_finite}",
        got.len()
    );
    assert_eq!(non_finite, 0, "matched_filter produced NaN/Inf");
    assert_eq!(
        max_abs_err, 0.0,
        "matched_filter expected 0.0 bit-exact error, got {max_abs_err:e} (max_ulp={max_ulp})"
    );
}

#[test]
fn range_doppler_map_oracle_parity() {
    let pulses = read_cpx_bin("inputs/rd_pulses_32x256.cpx64.bin");
    let golden = read_f64_bin("golden/rd_map_32x256.f64.bin");
    assert_eq!(pulses.len(), 32 * 256);
    assert_eq!(golden.len(), 32 * 256);

    let mut got = vec![0.0f64; 32 * 256];
    range_doppler_map_flat_into(&pulses, 32, 256, &mut got);

    let mut max_abs_err = 0.0f64;
    let mut max_ulp = 0u64;
    let mut non_finite = 0usize;
    for (&g, &e) in got.iter().zip(golden.iter()) {
        if !g.is_finite() {
            non_finite += 1;
        }
        max_abs_err = max_abs_err.max((g - e).abs());
        max_ulp = max_ulp.max(max_ulp_diff_f64(g, e));
    }

    println!(
        "range_doppler_map: n={} max_abs_err={max_abs_err:.3e} max_ulp={max_ulp} non_finite={non_finite}",
        got.len()
    );
    assert_eq!(non_finite, 0, "range_doppler_map produced NaN/Inf");
    assert!(
        max_abs_err <= 1e-12,
        "range_doppler_map error too high: {max_abs_err:e} (max_ulp={max_ulp})"
    );
}

#[test]
fn fft_radix2_and_bluestein_roundtrip() {
    assert!(is_power_of_two(1));
    assert!(is_power_of_two(256));
    assert!(!is_power_of_two(0));
    assert!(!is_power_of_two(30));
    assert_eq!(next_power_of_two(1), 1);
    assert_eq!(next_power_of_two(30), 32);

    // Power-of-two roundtrip
    let input_pow2: Vec<Complex> = (0..64)
        .map(|i| Complex::new((i as f64 * 0.3).cos(), (i as f64 * 0.7).sin()))
        .collect();
    let mut buf = input_pow2.clone();
    fft_radix2(&mut buf, false);
    fft_radix2(&mut buf, true);
    let max_err_pow2 = input_pow2
        .iter()
        .zip(buf.iter())
        .map(|(a, b)| (a.re - b.re).abs().max((a.im - b.im).abs()))
        .fold(0.0f64, f64::max);
    assert!(
        max_err_pow2 < 1e-12,
        "radix2 roundtrip err={max_err_pow2:e}"
    );

    // Non-power-of-two roundtrip (Bluestein)
    let input_arb: Vec<Complex> = (0..37)
        .map(|i| Complex::new((i as f64 * 0.2).sin(), (i as f64 * 0.5).cos()))
        .collect();
    let fwd = fft(&input_arb, false);
    let inv = fft(&fwd, true);
    let max_err_arb = input_arb
        .iter()
        .zip(inv.iter())
        .map(|(a, b)| (a.re - b.re).abs().max((a.im - b.im).abs()))
        .fold(0.0f64, f64::max);
    assert!(
        max_err_arb < 1e-12,
        "bluestein roundtrip err={max_err_arb:e}"
    );
}
