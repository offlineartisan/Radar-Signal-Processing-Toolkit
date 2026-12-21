use std::fs;
use std::hint::black_box;
use std::path::PathBuf;
use std::time::Instant;

use radar_toolkit_gedk::dsp::{
    CfarMethod, Complex, cfar_detect_indices_into, matched_filter_into, range_doppler_map_flat_into,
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

struct Stats {
    median_us: f64,
    p99_us: f64,
    min_us: f64,
}

fn bench_ns<F: FnMut()>(warmup: usize, rounds: usize, iters_per_round: usize, mut f: F) -> Stats {
    for _ in 0..warmup {
        f();
    }
    let mut samples_us = Vec::with_capacity(rounds);
    for _ in 0..rounds {
        let start = Instant::now();
        for _ in 0..iters_per_round {
            f();
        }
        let elapsed_ns = start.elapsed().as_nanos() as f64;
        samples_us.push(elapsed_ns / (iters_per_round as f64) / 1000.0);
    }
    samples_us.sort_by(f64::total_cmp);
    let min_us = samples_us[0];
    let median_us = samples_us[samples_us.len() / 2];
    let p99_idx = ((samples_us.len() - 1) * 99) / 100;
    let p99_us = samples_us[p99_idx];
    Stats {
        median_us,
        p99_us,
        min_us,
    }
}

fn main() {
    let profile = read_f64_bin("inputs/cfar_profile_4096.f64.bin");
    let mf_sig = read_cpx_bin("inputs/mf_sig_256.cpx64.bin");
    let mf_ref = read_cpx_bin("inputs/mf_ref_32.cpx64.bin");
    let rd_pulses = read_cpx_bin("inputs/rd_pulses_32x256.cpx64.bin");

    let mut cfar_out = Vec::with_capacity(64);
    let mut mf_out = vec![Complex::zero(); mf_sig.len()];
    let mut rd_out = vec![0.0f64; rd_pulses.len()];

    let warmup = 50;
    let rounds = 101;
    let iters = 50;

    println!("radar_toolkit GEDK baseline benchmark (pinned CPU recommended via taskset -c 0)");
    println!("config: warmup={warmup} rounds={rounds} iters_per_round={iters}");

    for (name, method) in [
        ("ca_cfar_4096", CfarMethod::CellAveraging),
        ("go_cfar_4096", CfarMethod::GreatestOf),
        ("so_cfar_4096", CfarMethod::SmallestOf),
    ] {
        let stats = bench_ns(warmup, rounds, iters, || {
            cfar_detect_indices_into(black_box(&profile), 4, 16, 1e-4, method, &mut cfar_out);
            black_box(&cfar_out);
        });
        let mcells_s = (profile.len() as f64) / stats.median_us;
        println!(
            "{name:20} median={:9.3} us  min={:9.3} us  p99={:9.3} us  throughput={:8.3} Mcells/s",
            stats.median_us, stats.min_us, stats.p99_us, mcells_s
        );
    }

    let mf_stats = bench_ns(warmup, rounds, iters, || {
        matched_filter_into(black_box(&mf_sig), black_box(&mf_ref), &mut mf_out);
        black_box(&mf_out);
    });
    let mf_mtaps_s = ((mf_sig.len() * mf_ref.len()) as f64) / mf_stats.median_us;
    println!(
        "{:20} median={:9.3} us  min={:9.3} us  p99={:9.3} us  throughput={:8.3} Mtaps/s",
        "matched_filter_256x32", mf_stats.median_us, mf_stats.min_us, mf_stats.p99_us, mf_mtaps_s
    );

    let rd_rounds = 51;
    let rd_iters = 5;
    let rd_stats = bench_ns(10, rd_rounds, rd_iters, || {
        range_doppler_map_flat_into(black_box(&rd_pulses), 32, 256, &mut rd_out);
        black_box(&rd_out);
    });
    let rd_melems_s = (rd_pulses.len() as f64) / rd_stats.median_us;
    println!(
        "{:20} median={:9.3} us  min={:9.3} us  p99={:9.3} us  throughput={:8.3} Melems/s",
        "range_doppler_32x256", rd_stats.median_us, rd_stats.min_us, rd_stats.p99_us, rd_melems_s
    );
}
