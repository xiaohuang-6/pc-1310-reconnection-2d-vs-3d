# PC-1310 — Partial Computational Result

Machine-verified partial result for Physics Commons **`PC-1310`** (*When can a two-dimensional model predict a three-dimensional reconnection rate?*):

- **46 archived records (44 unique resistive-MHD runs, `eta_b=0.004, eta_0=0.036, di=0`, `Lz=48`)**
- **Corrected peak global rates `R_glob_max = max_t R_glob(t)`:** `[0.00541, 0.06855]` across the 45 growing records (`3D`: `[0.00541, 0.04511]`, `2D`: `[0.05473, 0.06855]`); `Bg=2, L=2` (`0.00533`) is strictly an initial `t=0` value and is excluded as a peak rate. `31/46` records (`30/46` by `> 1e-4`; `30/44` unique) exceed `summary.R_glob_peak` (which stores `R_glob` at peak `R_active`). `11` short-`L` runs hit `t_max = 36` (still rising).
- **Grid sensitivity (`Bg=0`):** Raw rates rise `+25.35%` (`2D`: `0.06855 -> 0.08592` at `384×192`) and `+13.01% / +22.67%` (`3D L=32`: `0.05098` at `320×160×200`, `0.05533` at `384×192×160`), so raw rates are **not** converged; the dimensionless ratio `R_3D / R_2D` shifts only `-0.0084` / `-0.0141` (`0.6581 -> 0.6497 -> 0.6440`; conservative uncertainty `±0.02`).
- **Partial answer (never pooled over `L` and `Bg`):** `R_3D / R_2D` closely tracks the imposed patch-fraction baseline `R_mix = (L_active/Lz) R_2D + (1 - L_active/Lz) R_bg`, with residuals `(R_3D - R_mix(unpert)) / R_2D` of `-0.002` to `-0.025` at `Bg=0` and up to `+0.049 / +0.080 / +0.104` at `Bg=0.5 / 1 / 2`. Across all 8 patchy layouts at fixed `L_tot=16` (`Bg=1`), `R_glob_max` varies by only `1.5%` (`0.02663–0.02703`; `M=3, seg=6, gap=4` has `L_tot=18`).
- See [`proof.md`](proof.md) for the complete 46-run peak audit, 2D/3D grid convergence tables, `Bg`-stratified `R_3D/R_2D` vs `R_mix` tables, patchy layout breakdown, and honest scope limits.
- Reproduce with `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (`check_output.txt` SHA-256 `f7f7655b5df054005257ef0d73aefa2b21684941dfb39b142653508bbd711434`, byte-identical twice, `6/6` tamper tests rejected).
