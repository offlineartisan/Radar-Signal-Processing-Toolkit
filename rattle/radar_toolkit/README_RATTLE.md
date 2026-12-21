# Rattle verified conversion — `radar_toolkit`
Upstream: https://github.com/abdulrahman-1212/Radar-Signal-Processing-Toolkit (see ledger for pinned commit).
This directory is additive: upstream sources are untouched.
- `gedk_backport/` — pure-Rust backport of the optimized kernels
  (drop-in replacement; see ledger benchmarks).
- `rattle_proofs/` — proved `#![total]` 0-axiom Rattle kernels
  (`prototypes/radar_toolkit/` from offlineartisan/rattle).
- `FLOW_LEDGER.md` — full audit trail (parity, benchmarks, planted-bug rejections).
- `bench/{run.json,timings.csv}` — 3-way benchmark (orig vs Rattle opt vs backport).
- `oracle/{sha256sums.txt,manifest.json}` — frozen oracle digests.
- `check` — end-to-end verification script (needs the rattle toolchain + gedk).

