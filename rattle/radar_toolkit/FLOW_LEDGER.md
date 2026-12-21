# Rattle DSP Flow Ledger — `radar_toolkit`

- **Upstream:** `radar-toolkit` (commit `7af0d8f`), MIT
- **Target hardware:** `x86_64-linux`
- **Locked numerical contract:** **Regime B** (`0 ULP` Rattle vs pure-Rust; frozen `f64`/`u32` baselines for CA/GO/SO-CFAR, matched filter, and 32×256 range-Doppler map).

## Stage 1 — Oracle Freeze
- **Status:** `done` (lead coordinator)
- **Build:** `g++ -std=c++20 -O2 -fno-fast-math -I../upstream/include ../upstream/src/{cfar,fft,signal_processor}.cpp gen_oracle.cpp -lm`
- **Fixtures:** 4 inputs + 5 goldens under `dsp_flow/radar_toolkit/oracle/` (`manifest.json`, `sha256sums.txt`), verified deterministic across 2 runs, `0` NaN/Inf, all 4 targets `[300, 1200, 2500, 3800]` detected cleanly across CA/GO/SO-CFAR.

## Stage 2 — GEDK Pure-Rust Port
- **Status:** `done` (delegated to [stage2-gedk: radar_toolkit](t3-thread://v2/1b5c15e2-c8bc-4fd4-a262-ad855a7ed409/thread:delegated-task:command%3Amcp%3A96770c81-b5c7-41b6-8bb0-f05d99b43fa3%3Adelegate-task%3Ae94a501e-3cd6-43bd-9c82-c7b303e943b8))
- **Parity:** `4/4` tests passed; exact `[300, 1200, 2500, 3800]` across CA/GO/SO-CFAR, `0 ULP` / `0.000e0` on `mf_out_256` and `rd_map_32x256` (8,192 `f64`), `0` NaN/Inf.
- **Snapshot:** `gedk_app/orig_snapshot/dsp.rs` (`sha256: 9abc51a2...`).
- **Pinned baseline (`taskset -c 0`):** `ca_cfar_4096 = 47.401 us`, `go_cfar_4096 = 35.891 us`, `so_cfar_4096 = 39.147 us`, `matched_filter_256x32 = 5.690 us`, `range_doppler_32x256 = 303.823 us`.

## Stage 3 — Proved Rattle Baseline
- **Status:** `done` (lead coordinator)
- **Crates:** `prototypes/radar_toolkit/{base,opt,}` (`//radar_toolkit/base:radar_base`, `//radar_toolkit/opt:radar_opt`, `//radar_toolkit:libradar_toolkit_rattle.so`), `#![total]`, `proved = True`, **0 axioms / 0 postulates / 0 sorry / 0 admit / 0 unproved**.
- **Proved algebraic theorems (`RadarTheorems.antt`):** exact `ℚ` CA-CFAR symmetric window sum (`cfar_ca_sum_split`), complex conjugate-multiply real/imag norms (`cmul_conj_norm_sq`), and radix-2 butterfly Parseval energy conservation (`radix2_butterfly_energy`).
- **Verification:** `bazel test //radar_toolkit/... --nocache_test_results` (`2/2` passed); `RADAR_RATTLE={rust,base,opt,all}` all pass `4/4` oracle parity tests at exact **`0 ULP`** (`0` NaN/Inf).

## Stage 4 — Proved Rattle Optimization
- **Status:** `done` (lead coordinator)
- **Kernels (`radar_opt`):** 4-cut-wide `f64x4` AVX2 `cfar_detect_opt` (exact per-cut summation order), 4-output-wide `f64x4` `matched_filter_opt` (with proved lane-exact `cmul_f64x4`), zero-alloc precomputed-twiddle `radix2_stage_opt`, and 4-wide `f64x4::sqrt` `cpx_mag_batch_opt` (with proved lane-exact `mag_f64x4`).
- **Planted-bug rejections verified & restored:**
  1. `radar_base` (`while cut <= end_cut` off-by-one bounds bug in `cfar_detect_base`): rejected by AnTT (`cfar_detect_base-in_bounds-profile-goal`).
  2. `radar_opt` (`let r_re = p0 + p1;` sign bug in `cmul_f64x4`): rejected by AnTT (`record needs.cmul_f64x4-known-1`).
- **`objdump -d` audit (`libradar_toolkit_rattle.so`):** `185` `ymm` + `602` `xmm` vector instructions, `0` panic calls, `0` `ud2` in hot kernels.

## Stage 5 — Backport & 3-Way Benchmark
- **Status:** `done` (lead coordinator)
- **Bucket A pure-Rust backport (`gedk_app/src/dsp.rs`):** thread-local `RadarScratch` eliminating per-call allocations in Range-Doppler FFT & CFAR, cached iterative radix-2 twiddles + bit-reversal, `#[target_feature(enable = "avx2")]` 4-wide CA/GO/SO-CFAR and 4-wide complex matched filter (without FMA to preserve exact `0 ULP` parity). Default zero-Rattle build passes `4/4` tests with `0` crate warnings.
- **Unified seeded-shuffled 3-way pinned benchmark (`taskset -c 0`, 15 rounds, seed `20261221`, `bench/{timings.csv,run.json}`):**
  | Workload | `gedk-rust-orig` | `gedk-rattle-opt` | `gedk-rust-backport` | Rattle Speedup | Backport Speedup | Capture % |
  |---|---:|---:|---:|---:|---:|---:|
  | `ca_cfar_4096` | `47.58 us` | **`8.86 us`** | `16.95 us` | **`5.37×`** | `2.81×` | `79.1%` |
  | `go_cfar_4096` | `39.86 us` | **`9.03 us`** | `20.59 us` | **`4.41×`** | `1.94×` | `62.5%` |
  | `so_cfar_4096` | `37.63 us` | **`8.92 us`** | `20.32 us` | **`4.22×`** | `1.85×` | `60.3%` |
  | `matched_filter_256x32` | `5.59 us` | **`2.36 us`** | `4.68 us` | **`2.37×`** | `1.20×` | `28.3%` |
  | `range_doppler_32x256` | `296.39 us` | **`39.02 us`** | `101.20 us` | **`7.60×`** | `2.93×` | `75.8%` |
- **Gap attribution:** Bucket B (`f64x4` `from_slice_unchecked` + `copy_to_slice_unchecked` + whole-program `-O3` verified bounds elimination in `radar_opt` vs safe slice-indexed Rust in `gedk_app` default build) accounts for the remaining 21–72% advantage of `gedk-rattle-opt` over `gedk-rust-backport`.

## Stage 6 — Final Check
- **Status:** `done` (`./dsp_flow/radar_toolkit/check` exit `0`, `orig_snapshot/dsp.rs` intact, external `gedk` untouched).
