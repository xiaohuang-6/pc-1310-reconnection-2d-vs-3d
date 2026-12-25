# Verification Log — PC-1310

- Retained all `7` original archived `.gz` files byte-for-byte unchanged (`problem.json.gz`, `solve.cpp.gz`, and `5` result shards `results_{0,1,2,3,12}.json.gz`, `46` records = `44` unique configurations).
- Recomputed `R_glob_max = max_t R_glob(t)` across all `46` records (`31/46` strictly higher than `summary.R_glob_peak`, `30/46` by `> 1e-4`, `30/44` unique; `Bg=2, L=2` excluded as non-growing `t=0` initial value `0.00533447`; `11` runs peak at `t_end=36`).
- Added `3` deterministic `gzip -9 -n` (`mtime=0`) archives: `solve_cli.cpp.gz` (CLI wrapper identical to `solve.cpp` through line 1115), `refinement_2d_3d.json.gz` (5x 2D `Bg=0` `128×64..384×192`, 2x coarse 3D `L=16`, 2x coarse 3D `L=32`, and 2x fine 3D `L=32` at `320×160×200` and `384×192×160`), and `bg_baselines.json.gz` (4x `unpert_bg` `eps_b=0` + 4x `bg_only` `eps_b=0.08` at `256×128`).
- Upgraded pure-stdlib `verify.py` to check all `10` manifest archives, duplicate-run agreement, `20` exact observable/refinement/mixing/patchy checks, and `6/6` fail-closed tamper tests.
- Confirmed byte-identical output across two consecutive `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` runs (`f7f7655b5df054005257ef0d73aefa2b21684941dfb39b142653508bbd711434`).
