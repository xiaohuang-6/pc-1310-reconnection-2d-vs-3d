# PC-1310: 2D vs 3D Resistive Reconnection Rate Comparison — Corrected Peaks, Grid Refinement, and Mixing Decomposition

Partial computational result for Physics Commons problem **`PC-1310`** (*When can a two-dimensional model predict a three-dimensional reconnection rate?*).

> **Honest scope boundary:** Moderate-resolution compressible resistive-MHD (`di = 0`, `eta_b = 0.004`, `eta_0 = 0.036`, `nu = 0.004`, domain `51.2 × 25.6 × 48.0`, periodic in `z`, conducting wall in `y`, zero-gradient outflow in `x`) with an **imposed** localized resistivity patch of length `L`. This study does **not** resolve collisionless/Hall kinetic reconnection or asymptotic Lundquist-number scaling, and raw peak rates are **not** grid-converged at the archived `256×128(×160)` resolution.

## 1. Summary of Partial Result

Across **46 archived run records** (**44 unique configurations**: `results_2.json.gz:2d_ref` and `results_12.json.gz:2d_ref` match to `3.3e-16`, and `results_2.json.gz:single_L16` and `results_12.json.gz:patch_M1_s16_g0` match to `4.1e-17`; `gap_z` is unused when `n_patches == 1`):

- **Corrected peak global reconnection rate `R_glob_max = max_t R_glob(t)`:**
  - All 45 growing records (43 unique, `max_{t>0} R_glob(t) > R_glob(0)`): **`[0.00541, 0.06855]`**
  - Growing 3D runs only (41 records, 40 unique): **`[0.00541, 0.04511]`**
  - 2D references only (5 records, 4 unique, `Bg = 0, 0.5, 1, 2`): **`[0.05473, 0.06855]`**
  - **Excluded non-peak run:** `results_3.json.gz:single_L2` (`Bg = 2, L = 2`) has `R_glob(0) = 0.00533447` and `R_glob(t) <= 0.00516193` for all `t > 0` (ending at `0.004875` at `t = 36`). That `0.0053` value is strictly an initial-state value at `t = 0`, **not** a peak reconnection rate.
  - **Boundary-peak caveat:** 11 short-X-line runs attain `R_glob_max` at the final sample `t_max = 36` (`t_end = 36`), still slowly rising when the simulation ends; 3 more (`Bg = 0, L = 4, 6, 8`) peak at `t_max = 35`.
- **What the data support on PC-1310 (broken out by `Bg`, `L`, and layout — never pooled):**
  - In this resistive-MHD patch setup, a 2D model does **not** directly predict the global 3D flux-transfer rate. Nearly all variation in `R_glob_max / R_2D(Bg)` (from `~0.08` at `L = 2` to `~0.66–0.75` at `L = 32`) follows the imposed patch-fraction mixing baseline `R_mix = (L_active / L_z) R_2D(Bg) + (1 - L_active / L_z) R_bg(Bg)`.
  - Relative to `R_mix` using the measured unperturbed background sheet rate `R_bg_unpert(Bg, t_max)` (`eta_0 = 0, eps_b = 0`):
    - **`Bg = 0` (antiparallel):** `R_3D` lies **below** `R_mix(unpert)` at every length `L = 2..32` by **`-0.0017` to `-0.0245 R_2D`** (`-0.0161` to `-0.0294 R_2D` using nominal `R_bg = eta_b = 0.004`).
    - **`Bg = 0.5, 1, 2` (guide field):** for `L >= 4`, `R_3D` **exceeds** `R_mix(unpert)` by up to **`+0.0489 R_2D` (`Bg = 0.5`)**, **`+0.0802 R_2D` (`Bg = 1`)**, and **`+0.1039 R_2D` (`Bg = 2`)**, peaking near `L = 16` (`L / L_z = 1/3`).
    - **Source of the guide-field excess:** In the archived `z_profile_peak` (saved at `t_peak(R_act)`), the far-field exterior (`f(z) < 0.01`) drops to `E_far = 0.0023–0.0030` at `Bg = 0` (resistive broadening, matching `unpert_bg`), whereas at `Bg = 1, 2` it rises to **`0.0045–0.0068`** (above `eta_b = 0.004`, consistent with guide-field Alfvénic/out-of-plane propagation along the periodic `z`-domain). For `Bg = 2, L = 12–16`, the mean inside-patch rate `<E_in>` also exceeds `R_2D` by `11–13%`.
    - **Patchy layout (`Bg = 1`, `results_12.json.gz`):** Across all **8** layouts at fixed `L_tot = 16`, `R_glob_max` varies by only **1.5%** (`0.02663–0.02703`, `R_3D / R_2D = 0.4470–0.4537`; excess over `R_mix(unpert)` = `+0.0802` to `+0.0874 R_2D`). Fragmenting `L = 16` into `M = 4, seg = 4, gap = 6` lowers `<E_in>` by 8% (`0.05962 -> 0.05486`) while more than doubling `<E_out>` (`0.00606 -> 0.01289`), so the two effects nearly cancel in the global average. The `M = 3, seg = 6, gap = 4` run is higher (`0.02912`, `0.4888 R_2D`) because its total active length is **`L_tot = 18`**, not 16; relative to `R_mix(L = 18)`, its excess is `+0.0822 R_2D`.
  - **Active-patch rate vs 2D:** At `t_peak(R_act)`, the patch-weighted mean `<E_in>` agrees with `R_2D(Bg)` to within `~13%` for `L >= 6` across all four `Bg` values (`0.88–1.13 R_2D`, noting `L = 6` and some `L = 8` runs peak at `t_end = 35–36`), and drops sharply below `R_2D` only for short patches (`L = 2`, and `L = 4` at `Bg = 0, 2`). Because `eta_0` is imposed over `L`, this does not determine a critical X-line length for free collisionless reconnection.
- **Grid sensitivity (`Bg = 0`):** Raw peak rates are **not** converged at `256×128(×160)`: refining 2D `256×128 -> 384×192` raises `R_2D` by **`+25.35%`** (`0.068546 -> 0.085924`) and refining 3D `L = 32` raises `R_3D` by **`+13.01%`** (`320×160×200`, `1.25×` isotropic) and **`+22.67%`** (`384×192×160`, `1.5×` in `x-y`). However, the dimensionless ratio **`R_3D / R_2D`** shifts by only **`-0.0084` (`-1.28%` rel.)** at `320×160×200` and **`-0.0141` (`-2.15%` rel.)** at `384×192×160` (`0.6581 -> 0.6497 -> 0.6440`). Conservative grid uncertainty on `R_3D / R_2D` at `Bg = 0, L = 32`: **`±0.02` (abs., ~`±2–3%` rel.)**, vs **`>= 25%`** unresolved uncertainty on raw rates.

## 2. Review Point 1 — Peak Rate Audit (All 46 Archived Records)

In `data/solve.cpp.gz` (lines 825–838, 871–884), `summary.R_glob_peak` is updated inside `if (s.R_glob_active > res.R_active_peak)`, so it records **`R_glob` at the time when `R_active` peaks**, not `max_t R_glob(t)`.

- Recomputing `R_glob_max = max_t R_glob(t)` strictly exceeds `summary.R_glob_peak` in **31 / 46** archived records (**30 / 46** by `> 1e-4`; smallest positive difference is `results_1.json.gz:single_L24`, `Bg = 0.5, L = 24`: `+2.22e-5`, `0.034614 -> 0.034636`), and in **30 / 44** unique configurations.
- Example (`Bg = 1, L = 16`): `0.023912` (at `t = 19`) reported vs **`0.026633`** (at `t = 31`, **`+11.38%`**) actual time maximum.
- Initial-state check (`Bg = 2, L = 2`, `results_3.json.gz:single_L2`): `R_glob(0) = 0.00533447`, `R_glob(1) = 0.00516193`, decaying to `0.00477` and ending at `0.004875` (`t = 36`). Excluded from all peak reconnection-rate headline ranges.

| shard | `label` | `mode` | `Bg` | `L_nom` | `R_glob(0)` | `R_glob@t_peak(R_act)` | `t_peak(R_act)` | `R_glob_max` | `t_max` | `delta` | `rel` | `R_act_peak` | `R_loc_max` | `max divB` | flag |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `results_0` | `2d_ref` | `2d` | 0 | inf | 0.03799 | 0.06855 | 19 | 0.06855 | 19 | +0.00000 | +0.00% | 0.06855 | 0.06855 | 0.0234 | interior |
| `results_0` | `single_L2` | `single` | 0 | 2 | 0.00534 | 0.00559 | 36 | 0.00559 | 36 | +0.00000 | +0.00% | 0.02881 | 0.05661 | 0.0015 | `t_max=36` |
| `results_0` | `single_L4` | `single` | 0 | 4 | 0.00676 | 0.00823 | 35 | 0.00823 | 35 | +0.00000 | +0.00% | 0.04503 | 0.07461 | 0.0031 | `t_max=35` |
| `results_0` | `single_L6` | `single` | 0 | 6 | 0.00818 | 0.01075 | 35 | 0.01075 | 35 | +0.00000 | +0.00% | 0.05129 | 0.07999 | 0.0043 | `t_max=35` |
| `results_0` | `single_L8` | `single` | 0 | 8 | 0.00960 | 0.01317 | 35 | 0.01317 | 35 | +0.00000 | +0.00% | 0.05469 | 0.08124 | 0.0054 | `t_max=35` |
| `results_0` | `single_L12` | `single` | 0 | 12 | 0.01244 | 0.01837 | 25 | 0.01837 | 25 | +0.00000 | +0.00% | 0.05898 | 0.08024 | 0.0075 | interior |
| `results_0` | `single_L16` | `single` | 0 | 16 | 0.01528 | 0.02284 | 35 | 0.02375 | 25 | +0.00091 | +3.98% | 0.06066 | 0.07800 | 0.0096 | interior |
| `results_0` | `single_L24` | `single` | 0 | 24 | 0.02096 | 0.03401 | 25 | 0.03426 | 18 | +0.00026 | +0.75% | 0.06243 | 0.07533 | 0.0132 | interior |
| `results_0` | `single_L32` | `single` | 0 | 32 | 0.02664 | 0.04511 | 19 | 0.04511 | 19 | +0.00000 | +0.00% | 0.06309 | 0.07233 | 0.0180 | interior |
| `results_1` | `2d_ref` | `2d` | 0.5 | inf | 0.03727 | 0.06056 | 18 | 0.06056 | 18 | +0.00000 | +0.00% | 0.06056 | 0.06056 | 0.0202 | interior |
| `results_1` | `single_L2` | `single` | 0.5 | 2 | 0.00524 | 0.00621 | 36 | 0.00621 | 36 | +0.00000 | +0.00% | 0.02134 | 0.05297 | 0.0016 | `t_max=36` |
| `results_1` | `single_L4` | `single` | 0.5 | 4 | 0.00663 | 0.00946 | 31 | 0.00970 | 36 | +0.00023 | +2.46% | 0.03853 | 0.06817 | 0.0022 | `t_max=36` |
| `results_1` | `single_L6` | `single` | 0.5 | 6 | 0.00803 | 0.01199 | 26 | 0.01248 | 36 | +0.00049 | +4.08% | 0.04475 | 0.06936 | 0.0030 | `t_max=36` |
| `results_1` | `single_L8` | `single` | 0.5 | 8 | 0.00942 | 0.01473 | 25 | 0.01517 | 32 | +0.00043 | +2.94% | 0.04780 | 0.06916 | 0.0035 | interior |
| `results_1` | `single_L12` | `single` | 0.5 | 12 | 0.01220 | 0.01988 | 24 | 0.02027 | 32 | +0.00039 | +1.94% | 0.05366 | 0.06848 | 0.0065 | interior |
| `results_1` | `single_L16` | `single` | 0.5 | 16 | 0.01499 | 0.02492 | 23 | 0.02514 | 32 | +0.00022 | +0.87% | 0.05705 | 0.06795 | 0.0116 | interior |
| `results_1` | `single_L24` | `single` | 0.5 | 24 | 0.02056 | 0.03461 | 23 | 0.03464 | 24 | +0.00002 | +0.06% | 0.05875 | 0.06814 | 0.0144 | interior |
| `results_1` | `single_L32` | `single` | 0.5 | 32 | 0.02614 | 0.04327 | 23 | 0.04368 | 24 | +0.00040 | +0.93% | 0.05799 | 0.06576 | 0.0183 | interior |
| `results_12` | `2d_ref` | `2d` | 1 | inf | 0.03781 | 0.05958 | 20 | 0.05958 | 20 | +0.00000 | +0.00% | 0.05958 | 0.05958 | 0.0181 | dup of shard 2 |
| `results_12` | `patch_M2_s8_g2` | `patchy` | 1 | 16 | 0.01517 | 0.02421 | 20 | 0.02667 | 33 | +0.00247 | +10.19% | 0.04674 | 0.06708 | 0.0067 | interior |
| `results_12` | `patch_M2_s8_g4` | `patchy` | 1 | 16 | 0.01521 | 0.02420 | 20 | 0.02683 | 33 | +0.00263 | +10.89% | 0.04347 | 0.06710 | 0.0069 | interior |
| `results_12` | `patch_M2_s8_g8` | `patchy` | 1 | 16 | 0.01522 | 0.02457 | 21 | 0.02683 | 33 | +0.00226 | +9.20% | 0.04283 | 0.06721 | 0.0071 | interior |
| `results_12` | `patch_M2_s8_g12` | `patchy` | 1 | 16 | 0.01522 | 0.02675 | 26 | 0.02693 | 27 | +0.00018 | +0.68% | 0.04456 | 0.06845 | 0.0073 | interior |
| `results_12` | `patch_M3_s6_g4` | `patchy` | 1 | 18 | 0.01664 | 0.02650 | 20 | 0.02912 | 30 | +0.00262 | +9.87% | 0.03927 | 0.06684 | 0.0078 | interior |
| `results_12` | `patch_M4_s4_g2` | `patchy` | 1 | 16 | 0.01511 | 0.02575 | 25 | 0.02673 | 33 | +0.00098 | +3.81% | 0.03990 | 0.06637 | 0.0068 | interior |
| `results_12` | `patch_M4_s4_g4` | `patchy` | 1 | 16 | 0.01523 | 0.02530 | 24 | 0.02696 | 33 | +0.00167 | +6.59% | 0.03423 | 0.06639 | 0.0072 | interior |
| `results_12` | `patch_M4_s4_g6` | `patchy` | 1 | 16 | 0.01524 | 0.02688 | 28 | 0.02703 | 34 | +0.00015 | +0.57% | 0.03085 | 0.06616 | 0.0073 | interior |
| `results_12` | `patch_M1_s16_g0` | `single` | 1 | 16 | 0.01521 | 0.02391 | 19 | 0.02663 | 31 | +0.00272 | +11.38% | 0.05154 | 0.06762 | 0.0070 | dup of shard 2 |
| `results_2` | `2d_ref` | `2d` | 1 | inf | 0.03781 | 0.05958 | 20 | 0.05958 | 20 | +0.00000 | +0.00% | 0.05958 | 0.05958 | 0.0181 | interior |
| `results_2` | `single_L2` | `single` | 1 | 2 | 0.00531 | 0.00541 | 36 | 0.00541 | 36 | +0.00000 | +0.00% | 0.00944 | 0.03770 | 0.0008 | `t_max=36` |
| `results_2` | `single_L4` | `single` | 1 | 4 | 0.00673 | 0.00985 | 36 | 0.00985 | 36 | +0.00000 | +0.00% | 0.03729 | 0.06593 | 0.0020 | `t_max=36` |
| `results_2` | `single_L6` | `single` | 1 | 6 | 0.00814 | 0.01269 | 30 | 0.01350 | 36 | +0.00081 | +6.37% | 0.04442 | 0.07013 | 0.0027 | `t_max=36` |
| `results_2` | `single_L8` | `single` | 1 | 8 | 0.00955 | 0.01552 | 28 | 0.01650 | 36 | +0.00098 | +6.29% | 0.04694 | 0.07020 | 0.0036 | `t_max=36` |
| `results_2` | `single_L12` | `single` | 1 | 12 | 0.01238 | 0.02123 | 26 | 0.02180 | 33 | +0.00058 | +2.71% | 0.05070 | 0.06904 | 0.0054 | interior |
| `results_2` | `single_L16` | `single` | 1 | 16 | 0.01521 | 0.02391 | 19 | 0.02663 | 31 | +0.00272 | +11.38% | 0.05154 | 0.06762 | 0.0070 | interior |
| `results_2` | `single_L24` | `single` | 1 | 24 | 0.02086 | 0.03381 | 19 | 0.03553 | 26 | +0.00171 | +5.06% | 0.05505 | 0.06478 | 0.0126 | interior |
| `results_2` | `single_L32` | `single` | 1 | 32 | 0.02651 | 0.04299 | 19 | 0.04375 | 26 | +0.00076 | +1.77% | 0.05381 | 0.06364 | 0.0185 | interior |
| `results_3` | `2d_ref` | `2d` | 2 | inf | 0.03794 | 0.05473 | 18 | 0.05473 | 18 | +0.00000 | +0.00% | 0.05473 | 0.05473 | 0.0157 | interior |
| `results_3` | `single_L2` | `single` | 2 | 2 | 0.00533 | 0.00533 | 0 | 0.00533 | 0 | +0.00000 | +0.00% | 0.00533 | 0.03259 | 0.0008 | `t=0` non-peak |
| `results_3` | `single_L4` | `single` | 2 | 4 | 0.00675 | 0.00806 | 35 | 0.00823 | 36 | +0.00017 | +2.15% | 0.02208 | 0.04917 | 0.0016 | `t_max=36` |
| `results_3` | `single_L6` | `single` | 2 | 6 | 0.00817 | 0.01142 | 32 | 0.01238 | 36 | +0.00096 | +8.40% | 0.03590 | 0.06153 | 0.0025 | `t_max=36` |
| `results_3` | `single_L8` | `single` | 2 | 8 | 0.00959 | 0.01517 | 32 | 0.01579 | 36 | +0.00063 | +4.13% | 0.04269 | 0.06481 | 0.0035 | `t_max=36` |
| `results_3` | `single_L12` | `single` | 2 | 12 | 0.01243 | 0.02030 | 27 | 0.02096 | 32 | +0.00066 | +3.23% | 0.04935 | 0.06546 | 0.0052 | interior |
| `results_3` | `single_L16` | `single` | 2 | 16 | 0.01526 | 0.02565 | 27 | 0.02588 | 29 | +0.00023 | +0.90% | 0.04852 | 0.06533 | 0.0062 | interior |
| `results_3` | `single_L24` | `single` | 2 | 24 | 0.02094 | 0.03245 | 19 | 0.03414 | 27 | +0.00169 | +5.21% | 0.05042 | 0.06238 | 0.0095 | interior |
| `results_3` | `single_L32` | `single` | 2 | 32 | 0.02661 | 0.04005 | 17 | 0.04116 | 22 | +0.00111 | +2.77% | 0.05002 | 0.05934 | 0.0137 | interior |

## 3. Review Point 2 — 2D and 3D Grid Convergence (`Bg = 0`)

Archived runs were produced with `data/solve.cpp.gz`. Refinement and baseline runs use `data/solve_cli.cpp.gz` (byte-identical to `solve.cpp` through line 1115; only `main()` adds CLI flags for grid size, `Bg`, `ell_x`, `eta_0`, `eps_b`, and `t_end`). All outputs are archived in `data/refinement_2d_3d.json.gz` (11 runs). The reproduced `256×128` 2D run matches the archived `results_0.json.gz:2d_ref` (`0.068546381`).

### 3.1 2D Reference Grid Sequence (`Bg = 0, t_end = 36`)

| Grid (`Nx × Ny`) | `dx = dy` | `R_2D_max` | `t_max` | `steps` | `Δ vs prev` | `dR / d(ln N)` | `max divB` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `128 × 64` | 0.4000 | 0.038791 | 19 | 1063 | — | — | 0.0215 |
| `192 × 96` | 0.2667 | 0.055561 | 19 | 1709 | +43.23% | 0.0414 | 0.0252 |
| `256 × 128` (archived) | 0.2000 | 0.068546 | 19 | 2413 | +23.37% | 0.0451 | 0.0234 |
| `320 × 160` | 0.1600 | 0.078464 | 19 | 3161 | +14.47% | 0.0445 | 0.0216 |
| `384 × 192` | 0.1333 | 0.085924 | 19 | 3947 | +9.51% | 0.0409 | 0.0210 |

Raw `R_2D` increases by **`+25.35%`** from `256×128` to `384×192`, and `dR / d(ln N)` is only beginning to roll over (`0.0414 -> 0.0451 -> 0.0445 -> 0.0409`). No asymptotic Richardson `R_inf` is claimed.

### 3.2 Matched 3D vs 2D Grid Sequence (`Bg = 0, single_L32`, `L / L_z = 0.6667`)

Both finer 3D runs (`320×160×200`, `1.25×` isotropic; and `384×192×160`, `1.5×` in `x-y` with `dz = 0.3` matching the archived `Nz = 160`) ran to `t_end = 24`, cleanly capturing the `t = 19` peak and post-peak decline through `t = 23` (`320×160×200`: `0.05065@18, 0.05098@19, 0.05036@20, 0.04899@21, 0.04788@22, 0.04736@23, 0.04780@24`; `384×192×160`: `0.05477@18, 0.05533@19, 0.05477@20, 0.05327@21, 0.05215@22, 0.05160@23, 0.05218@24`).

| 3D Grid (`Nx × Ny × Nz`) | `R_3D_max` | `t_max` | Matched `R_2D_max` | `R_3D / R_2D` | `Δ(ratio)` | `R_act_peak` | `R_loc_max` | `(R_3D - R_mix[.004]) / R_2D` | `max divB` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `128 × 64 × 80` (`0.5×` iso) | 0.026404 | 19 | 0.038791 | **0.6807** | — | 0.03620 | 0.04106 | -0.0204 | 0.0161 |
| `192 × 96 × 120` (`0.75×` iso) | 0.037145 | 19 | 0.055561 | **0.6685** | -0.0121 | 0.05175 | 0.05875 | -0.0221 | 0.0167 |
| `256 × 128 × 160` (archived) | 0.045108 | 19 | 0.068546 | **0.6581** | -0.0105 | 0.06309 | 0.07233 | -0.0281 | 0.0180 |
| `320 × 160 × 200` (`1.25×` iso) | 0.050975 | 19 | 0.078464 | **0.6497** | -0.0084 | 0.07240 | 0.08233 | -0.0340 | 0.0163 |
| `384 × 192 × 160` (`1.5×` x-y) | 0.055332 | 19 | 0.085924 | **0.6440** | -0.0057 | 0.07897 | 0.09018 | -0.0382 | 0.0164 |

Step-to-step changes in `R_3D / R_2D` shrink monotonically (`-0.0121, -0.0105, -0.0084, -0.0057`). Across the `256×128×160 -> 384×192×160` refinement, raw rates jump `+22.7%` (3D) and `+25.4%` (2D), while `R_3D / R_2D` shifts by **`-0.0141` (`-2.15%` rel.)**. The small negative `Bg = 0` residual vs `R_mix(0.004)` persists and widens mildly from `-0.0281` to `-0.0382 R_2D`.

### 3.3 Coarser Matched 3D Sequence (`Bg = 0, single_L16`, `L / L_z = 0.3333`)

| 3D Grid (`Nx × Ny × Nz`) | `R_3D_max` | `t_max` | Matched `R_2D_max` | `R_3D / R_2D` | `Δ(ratio)` | `R_act_peak` | `R_loc_max` | `(R_3D - R_mix[.004]) / R_2D` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `128 × 64 × 80` | 0.014546 | 26 | 0.038791 | **0.3750** | — | 0.03493 | 0.04310 | -0.0271 |
| `192 × 96 × 120` | 0.019915 | 25 | 0.055561 | **0.3584** | -0.0165 | 0.04971 | 0.06180 | -0.0229 |
| `256 × 128 × 160` (archived) | 0.023752 | 25 | 0.068546 | **0.3465** | -0.0119 | 0.06066 | 0.07800 | -0.0257 |

**Limitation:** 3D refinement beyond `256×128×160` was performed only for `Bg = 0, L = 32` (and `384×192×160` holds `dz = 0.3`, while `320×160×200` refines `dz = 0.24`). Finite-guide-field (`Bg > 0`), short-`L`, and patchy 3D runs were not refined.

## 4. Review Point 3 — `R_3D / R_2D` vs Mixing Baseline by `Bg`, `L`, and Patchy Layout

### 4.1 Uniform-Background Baselines (`eta_0 = 0, eta_b = 0.004, 256×128`, `data/bg_baselines.json.gz`)

In `solve.cpp` (lines 273–274), the initial magnetic perturbation `dBx, dBy` is multiplied by the `z`-envelope `f(z)`, so outside the patch (`f(z) -> 0`) the plasma starts as an **unperturbed** Harris sheet with uniform `eta_b = 0.004`. Accordingly, our primary mixing baseline uses **`unpert_bg`** (`eta_0 = 0, eps_b = 0`) evaluated at `t_max`, alongside the nominal `R_bg = eta_b = 0.004`. For reference, perturbed `bg_only` (`eta_0 = 0, eps_b = 0.08`) runs are also archived; they reach `0.00646–0.00763` because the global perturbation drives slow uniform-resistivity reconnection across the whole box.

| `Bg` | `unpert_bg(t=0)` | `unpert_bg(t=19)` | `unpert_bg(t=25)` | `unpert_bg(t=36)` | `bg_only(eps_b=0.08) max` |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.00391 | 0.00327 | 0.00315 | 0.00298 | 0.00763 (`t = 36`) |
| 0.5 | 0.00383 | 0.00322 | 0.00310 | 0.00293 | 0.00666 (`t = 25`) |
| 1 | 0.00389 | 0.00322 | 0.00309 | 0.00292 | 0.00675 (`t = 27`) |
| 2 | 0.00390 | 0.00313 | 0.00301 | 0.00282 | 0.00646 (`t = 23`) |

### 4.2 Single X-line Sweeps Stratified by Guide Field `Bg`

`R_mix(unpert) = (L / L_z) R_2D(Bg) + (1 - L / L_z) R_bg_unpert(Bg, t_max)`; `R_mix(0.004) = (L / L_z) R_2D(Bg) + (1 - L / L_z) 0.004`, with `L_z = 48.0`. Columns `<E_in>/R_2D` and `E_far` (mean `E_par` where `f(z) < 0.01`) are evaluated from `z_profile_peak` (stored at **`t_peak(R_act)`**, not necessarily `t_max`).

**Guide field `Bg = 0`** (`R_2D = 0.06855`):

| `L` | `L/Lz` | `R_glob_max` | `t_max` | `R_3D / R_2D` | `R_mix(unpert)` | `(R_3D - R_mix(u))/R_2D` | `R_mix(0.004)` | `(R_3D - R_mix(.004))/R_2D` | `<E_in>/R_2D` | `E_far` | flag |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 0.0417 | 0.00559 | 36 | 0.0815 | 0.00571 | -0.0017 | 0.00669 | -0.0161 | 0.609 | 0.0030 | `t_max=36` (rising) |
| 4 | 0.0833 | 0.00823 | 35 | 0.1201 | 0.00845 | -0.0032 | 0.00938 | -0.0167 | 0.818 | 0.0029 | `t_max=35` |
| 6 | 0.1250 | 0.01075 | 35 | 0.1568 | 0.01118 | -0.0063 | 0.01207 | -0.0192 | 0.880 | 0.0028 | `t_max=35` |
| 8 | 0.1667 | 0.01317 | 35 | 0.1922 | 0.01391 | -0.0108 | 0.01476 | -0.0231 | 0.899 | 0.0027 | `t_max=35` |
| 12 | 0.2500 | 0.01837 | 25 | 0.2680 | 0.01950 | -0.0165 | 0.02014 | -0.0258 | 0.915 | 0.0028 | interior |
| 16 | 0.3333 | 0.02375 | 25 | 0.3465 | 0.02495 | -0.0175 | 0.02552 | -0.0257 | 0.914 | 0.0023 | interior |
| 24 | 0.5000 | 0.03426 | 18 | 0.4998 | 0.03592 | -0.0242 | 0.03627 | -0.0294 | 0.944 | 0.0024 | interior |
| 32 | 0.6667 | 0.04511 | 19 | 0.6581 | 0.04679 | -0.0245 | 0.04703 | -0.0281 | 0.954 | 0.0030 | interior |

**Guide field `Bg = 0.5`** (`R_2D = 0.06056`):

| `L` | `L/Lz` | `R_glob_max` | `t_max` | `R_3D / R_2D` | `R_mix(unpert)` | `(R_3D - R_mix(u))/R_2D` | `R_mix(0.004)` | `(R_3D - R_mix(.004))/R_2D` | `<E_in>/R_2D` | `E_far` | flag |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 0.0417 | 0.00621 | 36 | 0.1025 | 0.00533 | +0.0145 | 0.00636 | -0.0025 | 0.666 | 0.0036 | `t_max=36` (rising) |
| 4 | 0.0833 | 0.00970 | 36 | 0.1601 | 0.00773 | +0.0324 | 0.00871 | +0.0162 | 0.932 | 0.0038 | `t_max=36` (rising) |
| 6 | 0.1250 | 0.01248 | 36 | 0.2060 | 0.01013 | +0.0387 | 0.01107 | +0.0232 | 0.984 | 0.0038 | `t_max=36` (rising) |
| 8 | 0.1667 | 0.01517 | 32 | 0.2504 | 0.01258 | +0.0426 | 0.01343 | +0.0287 | 1.028 | 0.0038 | interior |
| 12 | 0.2500 | 0.02027 | 32 | 0.3347 | 0.01738 | +0.0477 | 0.01814 | +0.0351 | 1.053 | 0.0036 | interior |
| 16 | 0.3333 | 0.02514 | 32 | 0.4151 | 0.02218 | +0.0489 | 0.02285 | +0.0377 | 1.062 | 0.0034 | interior |
| 24 | 0.5000 | 0.03464 | 24 | 0.5719 | 0.03184 | +0.0461 | 0.03228 | +0.0389 | 1.050 | 0.0035 | interior |
| 32 | 0.6667 | 0.04368 | 24 | 0.7211 | 0.04142 | +0.0373 | 0.04171 | +0.0325 | 1.013 | 0.0044 | interior |

**Guide field `Bg = 1`** (`R_2D = 0.05958`):

| `L` | `L/Lz` | `R_glob_max` | `t_max` | `R_3D / R_2D` | `R_mix(unpert)` | `(R_3D - R_mix(u))/R_2D` | `R_mix(0.004)` | `(R_3D - R_mix(.004))/R_2D` | `<E_in>/R_2D` | `E_far` | flag |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 0.0417 | 0.00541 | 36 | 0.0909 | 0.00528 | +0.0023 | 0.00632 | -0.0151 | 0.483 | 0.0037 | `t_max=36` (rising) |
| 4 | 0.0833 | 0.00985 | 36 | 0.1654 | 0.00764 | +0.0372 | 0.00863 | +0.0205 | 0.919 | 0.0045 | `t_max=36` (rising) |
| 6 | 0.1250 | 0.01350 | 36 | 0.2266 | 0.01000 | +0.0588 | 0.01095 | +0.0429 | 0.994 | 0.0048 | `t_max=36` (rising) |
| 8 | 0.1667 | 0.01650 | 36 | 0.2769 | 0.01236 | +0.0695 | 0.01326 | +0.0543 | 1.026 | 0.0051 | `t_max=36` (rising) |
| 12 | 0.2500 | 0.02180 | 33 | 0.3659 | 0.01711 | +0.0787 | 0.01789 | +0.0656 | 1.077 | 0.0054 | interior |
| 16 | 0.3333 | 0.02663 | 31 | 0.4470 | 0.02185 | +0.0802 | 0.02253 | +0.0689 | 1.001 | 0.0045 | interior |
| 24 | 0.5000 | 0.03553 | 26 | 0.5963 | 0.03133 | +0.0705 | 0.03179 | +0.0627 | 1.017 | 0.0051 | interior |
| 32 | 0.6667 | 0.04375 | 26 | 0.7343 | 0.04074 | +0.0505 | 0.04105 | +0.0453 | 1.010 | 0.0059 | interior |

**Guide field `Bg = 2`** (`R_2D = 0.05473`):

| `L` | `L/Lz` | `R_glob_max` | `t_max` | `R_3D / R_2D` | `R_mix(unpert)` | `(R_3D - R_mix(u))/R_2D` | `R_mix(0.004)` | `(R_3D - R_mix(.004))/R_2D` | `<E_in>/R_2D` | `E_far` | flag |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 0.0417 | 0.00533 | 0 | 0.0975 | 0.00602 | -0.0126 | 0.00611 | -0.0142 | 0.455 | 0.0039 | `t=0` non-peak |
| 4 | 0.0833 | 0.00823 | 36 | 0.1504 | 0.00714 | +0.0199 | 0.00823 | +0.0001 | 0.730 | 0.0043 | `t_max=36` (rising) |
| 6 | 0.1250 | 0.01238 | 36 | 0.2262 | 0.00931 | +0.0562 | 0.01034 | +0.0373 | 0.919 | 0.0048 | `t_max=36` (rising) |
| 8 | 0.1667 | 0.01579 | 36 | 0.2885 | 0.01147 | +0.0790 | 0.01246 | +0.0610 | 1.058 | 0.0054 | `t_max=36` (rising) |
| 12 | 0.2500 | 0.02096 | 32 | 0.3829 | 0.01584 | +0.0934 | 0.01668 | +0.0781 | 1.107 | 0.0055 | interior |
| 16 | 0.3333 | 0.02588 | 29 | 0.4729 | 0.02020 | +0.1039 | 0.02091 | +0.0908 | 1.130 | 0.0060 | interior |
| 24 | 0.5000 | 0.03414 | 27 | 0.6237 | 0.02885 | +0.0966 | 0.02937 | +0.0872 | 1.052 | 0.0055 | interior |
| 32 | 0.6667 | 0.04116 | 22 | 0.7520 | 0.03751 | +0.0666 | 0.03782 | +0.0610 | 1.022 | 0.0058 | interior |

### 4.3 Patchy Multi-Segment Layout Comparison (`Bg = 1`, `results_12.json.gz`)

`<fz>Lz` is the exact cell-center integral of the `tanh` envelope `xline_envelope_z` (`dz_taper = 0.8`) on `Nz = 160`. Notice **`patch_M3_s6_g4` has `L_nom = 18`**, while the other 8 runs share fixed **`L_nom = 16`**. Columns `<E_in>`, `<E_out>`, and `E_far` are evaluated at `t_peak(R_act)` from `z_profile_peak`.

| `label` | `M` | `seg` | `gap` | `L_nom` | `<fz>Lz` | `R_glob_max` | `t_max` | `R_3D / R_2D` | `R_mix(unpert)` | `(R_3D - R_mix(u))/R_2D` | `(R_3D - R_mix(.004))/R_2D` | `<E_in>` | `<E_out>` | `E_far` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `patch_M1_s16_g0` | 1 | 16 | 0 | 16 | 16.00 | 0.02663 | 31 | 0.4470 | 0.02185 | +0.0802 | +0.0689 | 0.05962 | 0.00606 | 0.0045 |
| `patch_M2_s8_g2` | 2 | 8 | 2 | 16 | 15.94 | 0.02667 | 33 | 0.4477 | 0.02183 | +0.0813 | +0.0696 | 0.05720 | 0.00781 | 0.0049 |
| `patch_M2_s8_g4` | 2 | 8 | 4 | 16 | 15.99 | 0.02683 | 33 | 0.4503 | 0.02183 | +0.0839 | +0.0722 | 0.05660 | 0.00800 | 0.0050 |
| `patch_M2_s8_g8` | 2 | 8 | 8 | 16 | 16.00 | 0.02683 | 33 | 0.4504 | 0.02183 | +0.0840 | +0.0723 | 0.05703 | 0.00834 | 0.0054 |
| `patch_M2_s8_g12` | 2 | 8 | 12 | 16 | 16.00 | 0.02693 | 27 | 0.4520 | 0.02190 | +0.0844 | +0.0739 | 0.06158 | 0.00933 | 0.0061 |
| `patch_M4_s4_g2` | 4 | 4 | 2 | 16 | 15.81 | 0.02673 | 33 | 0.4486 | 0.02183 | +0.0822 | +0.0705 | 0.05444 | 0.01165 | 0.0057 |
| `patch_M4_s4_g4` | 4 | 4 | 4 | 16 | 15.98 | 0.02696 | 33 | 0.4525 | 0.02183 | +0.0861 | +0.0744 | 0.05216 | 0.01188 | 0.0058 |
| `patch_M4_s4_g6` | 4 | 4 | 6 | 16 | 16.00 | 0.02703 | 34 | 0.4537 | 0.02182 | +0.0874 | +0.0756 | 0.05486 | 0.01289 | 0.0068 |
| `patch_M3_s6_g4` | 3 | 6 | 4 | 18 | 17.99 | 0.02912 | 30 | 0.4888 | 0.02422 | +0.0822 | +0.0718 | 0.05385 | 0.01011 | 0.0053 |

## 5. Verification

Pure Python 3 standard library only (zero external dependencies):

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

- Verified byte-identical across 2 consecutive runs (`check_output.txt` SHA-256 `f7f7655b5df054005257ef0d73aefa2b21684941dfb39b142653508bbd711434`).
- Verifies all `10` manifest-tracked `.gz` archives (`gz` + raw SHA-256 and byte counts), finiteness across all `5` original shards + `2` new archives (`refinement_2d_3d.json.gz`, `bg_baselines.json.gz`), `20` exact physics/observable checks, duplicate-run consistency, `Bg = 0` ratio step-shrinking, `R_mix` signs, and patchy layout spread.
- Rejects **`6/6`** fail-closed tamper tests (`bad_manifest_sha`, `perturbed_shard_count`, `perturbed_peak_rate`, `perturbed_t0_flag`, `perturbed_grid_ratio`, `perturbed_rmix_excess`).
