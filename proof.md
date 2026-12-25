# PC-1310: 2D vs 3D Resistive Reconnection Rate Comparison — Magnetic-Flux Rate (`-dPhi/dt`) Revision, Grid Convergence, and Mixing Decomposition

Partial computational result (**revision 2**) for Physics Commons problem **`PC-1310`** (*When can a two-dimensional model predict a three-dimensional reconnection rate?*).

> **Honest scope boundary:** Compressible resistive-MHD (`di = 0`, `eta_b = 0.004`, `eta_0 = 0.036`, `nu = 0.004`, domain `51.2 × 25.6 × 48.0`, periodic in `z`, conducting wall in `y`, zero-gradient outflow in `x`) with an **imposed** localized resistivity patch of length `L`. This study does **not** resolve collisionless/Hall kinetic reconnection or asymptotic Lundquist-number scaling. Because this finite-volume Rusanov/van Leer MUSCL solver generates substantial numerical diffusion where the current sheet thins to grid scale, measuring the **total magnetic-flux transfer rate `-dPhi/dt`** revises every quantitative guide-field and patchy-layout result relative to the resistive-window proxy `R_glob` from revision 1, and reveals that **`Bg >= 0.5` ratios are not yet grid-converged at `256×128×160`**.

## 1. Revision 2 Summary — Magnetic-Flux Rate `-dPhi/dt` vs Resistive Proxy `R_glob`

### 1.1 Exact Definition and Verification of `Phi(t)` and `-dPhi/dt`

`data/solve_flux.cpp.gz` is identical to `data/solve.cpp.gz` in all physics, time integration, flux limiting, floors, and boundary conditions (adding only read-only diagnostic outputs, `--eps_b`, and `std::setprecision(10)`). Across all **63** matched configurations (`44` unique `256×128(×160)` sweep configs + `11` `Bg = 0` refinement runs + `8` background baselines), the trajectories reproduce revision 1 to **`max |R_glob - rev1| = 5.0e-10`** (the `std::setprecision(8)` truncation limit of the original archives), with identical step counts and series lengths.

At each diagnostic time `t_i`, the solver outputs the **z-averaged magnetic flux at `x = 0` from the current sheet to the conducting wall**:

$$\Phi(t) = \left\langle \frac{1}{2}\int_{-L_y/2}^{L_y/2} |B_x(0, y, z, t)|\,dy \right\rangle_z = \left\langle \int_0^{L_y/2} B_x(0, y, z, t)\,dy \right\rangle_z$$

with midpoint interpolation `B_x(0, y_j, z_k) = 0.5 * (B_x(ic, j, k) + B_x(ic+1, j, k))`. Across all **83** archived flux runs (`44` unique sweeps in `data/flux_sweeps.json.gz` + `39` baseline/refinement runs in `data/flux_baselines_and_refinement.json.gz`), five independent discretizations (`Phi_abs`, signed upper `Phi_up`, signed lower `Phi_lo`, `Phi_abs_up`, and cell-center `Phi_abs_ic` at `i = Nx/2`) agree to **`0.0` (`< 1e-10`)** by symmetry, and the wall resistive electric field satisfies `max |Ez_res_wall| = 1.93e-5`.

Primary reconnection rate **`-dPhi/dt`** is evaluated directly from the archived `Phi_abs(t)` series via non-uniform central difference `-(Phi(t_{i+1}) - Phi(t_{i-1})) / (t_{i+1} - t_{i-1})` (one-sided at `t = 0` and `t = t_end`), and cross-checked against the solver's single-step instantaneous `dPhi_dt_inst` (max interior peak discrepancy **`1.29%`** across all 83 runs). Because `z` is periodic, `<dE_y/dz>_z = 0` identically, so Faraday's law gives:

$$-\frac{d\Phi}{dt} = \langle E_z(0, 0, z, t) \rangle_z = E_{\eta,0}(t) + E_{\mathrm{num}}(t),$$

where `Ez_res_x0` (`E_{eta,0}`) is the exact z-averaged `-eta J_z` at `(x=0, y=0)` and `E_num = -dPhi/dt - Ez_res_x0` isolates the **numerical electric field** (from Rusanov/van Leer dissipation) omitted by `R_glob`.

### 1.2 Exact Reproduction of Reviewer Benchmarks (`2D, Bg = 0, t ≈ 19`)

| Grid | `t` | `-dPhi/dt` (central diff) | `-dPhi/dt` (single-step `inst`) | `R_glob` | `Ez_res_x0` | `E_num` | `E_num / (-dPhi/dt)` | Reviewer target |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `256 × 128` | 19.01 | **0.11261** | 0.11315 | 0.06855 | 0.06855 | 0.04406 | 39.1% | `0.113` vs `0.0685` |
| `128 × 64` | 19.00 | **0.11153** | 0.11234 | 0.03879 | 0.03879 | 0.07274 | 65.2% | `0.112` vs `0.0388` |

Note an important temporal detail in `2D, Bg = 0`: `R_glob` peaks at `t = 19` (`0.06855`), whereas **`-dPhi/dt` has a second, slightly higher peak at `t = 28` (`0.11744` at `256×128`, `0.12158` at `128×64`)**. In Section 3 we report **both** the matched `t = 19` first peak (all 5 grids through `384×192×160`) and the full `t <= 36` peak (`t = 27–28`, 4 grids through `320×160×200`).

### 1.3 Updated Headline Findings and Conclusions (Rev-1 vs Rev-2)

- **Headline rate ranges across the 44 unique `256×128(×160)` configs (46 records incl. 2 exact duplicates):**
  - **`-dPhi/dt` max (`rev-2`):** All 44 unique configs **`[0.00800, 0.11744]`** (3D: **`[0.00800, 0.10774]`**; 2D: **`[0.11086, 0.11744]`**). `18` runs attain their `-dPhi/dt` maximum at `t_end = 36` (still rising) and `2` at `t = 35`.
  - **`R_glob_max` (`rev-1`, retained for comparison):** 45 growing records **`[0.00541, 0.06855]`** (3D: **`[0.00541, 0.04511]`**; 2D: **`[0.05473, 0.06855]`**; `Bg = 2, L = 2` excluded as `t = 0` max `0.00533`).
  - **Note on `Bg = 2, L = 2` (`s3_single_L2`):** While `R_glob` monotonically declines from `0.00533@0` to `0.00467@18` and ends at `0.00487@36`, **`-dPhi/dt` decays from `0.01044@0` (`inst = 0.01062`) to `0.00849@12` and then slowly rises back to `0.01072@36` (`inst = 0.01061@35`)** — a weak, boundary-rising case, not a clean interior peak.
- **What changes substantively when switching from `R_glob` to `-dPhi/dt`:**
  1. **Raw `2D` reconnection rates are nearly resolution-invariant (numerical diffusion compensates for under-resolved `eta`):** Across `128×64 -> 384×192`, `2D Bg = 0` `R_glob_max` explodes `+121.5%` (`0.03879 -> 0.08592`), whereas **`-dPhi/dt` max shrinks gently by `-5.7%` (`0.12158 -> 0.11464`, `-2.39%` from `256 -> 384`)** as `E_num` drops monotonically from **`69.4%` to `27.4%`**. The same compensation holds at `Bg = 1` (`0.11596 -> 0.10785`, `E_num`: `71.4% -> 31.3%`) and `Bg = 2` (`0.11701 -> 0.11146` through `320×160`).
  2. **The `R_3D / R_2D` mixing conclusion splits sharply by guide field `Bg`:**
     - **`Bg = 0` (antiparallel):** Still tightly follows `R_mix(unpert)` at every `L = 2..32`, lying **`-0.0065` to `-0.0297 R_2D`** below `R_mix` (virtually identical to rev-1's `-0.0017` to `-0.0245 R_2D`).
     - **`Bg = 0.5, 1, 2` (guide field):** Exceed `R_mix(unpert)` by **3–4× more than `R_glob` indicated** — up to **`+0.1262 R_2D` (`Bg = 0.5`)**, **`+0.3026 R_2D` (`Bg = 1`)**, and **`+0.4063 R_2D` (`Bg = 2`, still rising at `t = 36`)**! At `Bg = 2, L = 32` (`L/L_z = 2/3`), `-dPhi/dt` reaches **`0.9527 R_2D`**. Why? Guide-field propagation along periodic `z` thins the inactive `eta_b = 0.004` exterior sheet, triggering massive numerical reconnection (`E_num = 50%–73%` in `Bg > 0` 3D runs, and **`74.9%–94.1%`** in perturbed `bg_only Bg = 1`!).
  3. **Patchy layout invariance (`Bg = 1, L_tot = 16`) is OVERTURNED by `-dPhi/dt`:** Rev-1's `R_glob` varied by only **`1.5%`** across all 8 fixed-`L_tot = 16` layouts (`0.02663–0.02703`). **`-dPhi/dt` increases monotonically with total z-span by `+22.8%` (`0.07341` for `M=1, s=16, g=0` [span 16] to `0.09018` for `M=4, s=4, g=6` [span 34]; `R_3D / R_2D = 0.6622 -> 0.8134`, excess `+0.3026` to `+0.4538 R_2D`)**, and at `320×160×200` the fragmentation gap **grows** to **`+24.6%` (`0.06947 -> 0.08656`, `+0.1565 R_2D`)**! At matched span `28`, `M=4, s=4, g=4` (`0.08593`) exceeds `M=2, s=8, g=12` (`0.08294`) because shorter inter-patch gaps fill faster.
  4. **Updated ratio grid uncertainty — two distinct regimes:**
     - **`Bg = 0` (`L = 32`):** **`±0.002`** at the matched `t = 19` first peak (`0.6388 -> 0.6294 -> 0.6261 -> 0.6260 -> 0.6261` across `128..384`), and **`±0.01`** conservatively on the full `t <= 36` peak (`0.6514 -> 0.6537 -> 0.6492 -> 0.6449` across `128..320`, `Δ = -0.0043` from `256 -> 320`).
     - **`Bg >= 0.5` and patchy layouts:** **At least `±0.05` (NOT converged at `256×128×160`)!** Refining `Bg = 1, L = 16` across `128..320` shifts `R_3D / R_2D` monotonically **`0.7054 -> 0.6930 -> 0.6622 -> 0.6359`** (`Δ = -0.0263` in the single `256 -> 320` step, `E_num = 54.6%` still falling); `Bg = 1, M=4, s=4, g=6` shifts `0.7968 -> 0.8309 -> 0.8134 -> 0.7924` (`Δ = -0.0211`); `Bg = 2, L = 16` shifts `0.7822 -> 0.8009 -> 0.7677` (`Δ = -0.0332` from `192 -> 256`). Thus, while the qualitative guide-field excess and patchy-layout spread persist at `320×160×200`, their continuum (`dx -> 0`) magnitudes remain unresolved while `eta_b = 0.004` stays under-resolved.

## 2. Uniform-Background Baselines (`eta_0 = 0, eta_b = 0.004, 256×128`)

As in revision 1, `f(z) -> 0` outside the patch leaves an **unperturbed** Harris sheet (`eta_0 = 0, eps_b = 0`), so our primary mixing baseline uses **`unpert_bg`** evaluated at `t_max` with the **same `-dPhi/dt` observable**, alongside nominal `R_bg = eta_b = 0.004`. Perturbed `bg_only` (`eps_b = 0.08`) is shown for context — note how severely the uniform-`eta_b = 0.004` sheet suffers from numerical reconnection (`0.0424–0.0527`, `~6–8×` larger than `R_glob`!).

| `Bg` | `unpert -dPhi/dt(t=0)` | `(t=19)` | `(t=25)` | `(t=35)` | `unpert R_glob(t=35)` | `bg_only -dPhi/dt max` (`E_num%`) | `bg_only R_glob max` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.00656 | 0.00469 | 0.00441 | 0.00404 | 0.00299 | 0.04343@36 (82.4%) | 0.00763@36 |
| 0.5 | 0.00680 | 0.00483 | 0.00453 | 0.00414 | 0.00294 | 0.04237@26 (83.3%) | 0.00666@25 |
| 1 | 0.00740 | 0.00511 | 0.00476 | 0.00434 | 0.00293 | 0.04579@27 (85.0%) | 0.00675@27 |
| 2 | 0.00913 | 0.00579 | 0.00535 | 0.00479 | 0.00283 | 0.05268@27 (87.8%) | 0.00646@23 |

## 3. Grid Convergence & Numerical Electric Field Decomposition

### 3.1 `Bg = 0` 2D Reference Sequence (`t_end = 36`)

| Grid (`Nx × Ny`) | `R_glob_max@19` | `2D -dPhi/dt@19` (`E_num%`) | `2D -dPhi/dt max@28` | `Ez_res_x0@28` | `E_num@28` | `E_num%` |
|---|---:|---:|---:|---:|---:|---:|
| `128 × 64` | 0.038791 | 0.111527 (65.2%) | **0.121584** | 0.037145 | 0.084439 | 69.4% |
| `192 × 96` | 0.055561 | 0.114718 (51.6%) | **0.119211** | 0.052439 | 0.066771 | 56.0% |
| `256 × 128` | 0.068546 | 0.112608 (39.1%) | **0.117441** | 0.065208 | 0.052233 | 44.5% |
| `320 × 160` | 0.078464 | 0.110441 (29.0%) | **0.115766** | 0.075415 | 0.040351 | 34.9% |
| `384 × 192` | 0.085924 | 0.108988 (21.2%) | **0.114635** | 0.083235 | 0.031399 | 27.4% |

### 3.2 `Bg = 0, single_L32` Matched 3D/2D Sequence (`L / L_z = 0.6667`)

**Matched first peak (`t = 19`, all 5 grids):**

| 3D Grid (`Nx × Ny × Nz`) | `3D -dPhi/dt@19` | `2D -dPhi/dt@19` | `R_3D / R_2D (-dPhi/dt)` | `Δ(ratio)` | `inst` ratio | `3D E_num%` | Rev-1 `R_glob` ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| `128 × 64 × 80` | 0.071243 | 0.111527 | **0.63880** | — | 0.63725 | 62.9% | 0.68067 |
| `192 × 96 × 120` | 0.072201 | 0.114718 | **0.62938** | -0.00941 | 0.62818 | 48.6% | 0.66855 |
| `256 × 128 × 160` | 0.070507 | 0.112608 | **0.62612** | -0.00326 | 0.62513 | 36.0% | 0.65807 |
| `320 × 160 × 200` | 0.069137 | 0.110441 | **0.62601** | -0.00011 | 0.62492 | 26.3% | 0.64966 |
| `384 × 192 × 160` | 0.068236 | 0.108988 | **0.62609** | +0.00008 | 0.62489 | 18.9% | 0.64397 |

**Full `t <= 36` peak (`t = 27–28`, 4 grids; `320×160×200` extended to `t_end = 36`):**

| 3D Grid (`Nx × Ny × Nz`) | `3D -dPhi/dt max` (`t`) | `2D -dPhi/dt max` (`t`) | `R_3D / R_2D (-dPhi/dt)` | `Δ(ratio)` | `3D E_num%` | Rev-1 `R_glob` ratio |
|---|---:|---:|---:|---:|---:|---:|
| `128 × 64 × 80` | 0.079199 (`27`) | 0.121584 (`28`) | **0.65139** | — | 67.2% | 0.68067 |
| `192 × 96 × 120` | 0.077929 (`27`) | 0.119211 (`28`) | **0.65371** | +0.00232 | 53.6% | 0.66855 |
| `256 × 128 × 160` | 0.076248 (`27`) | 0.117441 (`28`) | **0.64924** | -0.00447 | 42.2% | 0.65807 |
| `320 × 160 × 200` | 0.074657 (`27`) | 0.115766 (`28`) | **0.64490** | -0.00435 | 32.9% | 0.64966 |

At `t = 19`, `-dPhi/dt` `R_3D / R_2D` flattens completely to **`0.6260–0.6261`** across `256 -> 320 -> 384` (conservative uncertainty **`±0.002`**). On the full `t <= 36` peak (`t = 27–28`), it shifts `-0.00434` from `256 -> 320` (conservative **`±0.01`**). For `Bg = 0, L = 16` (`128 -> 192 -> 256`), `-dPhi/dt` ratio is `0.3417 -> 0.3367 -> 0.3299` (vs rev-1 `R_glob` `0.3750 -> 0.3584 -> 0.3465`).

### 3.3 `Bg = 1` and `Bg = 2` Grid Convergence — Non-Converged Guide-Field Regime

**`Bg = 1` 2D Reference & `bg_only` (`eta_0 = 0, eps_b = 0.08`) scaling:**

| Grid (`Nx × Ny`) | `2D -dPhi/dt max` (`t`) | `2D E_num%` | `bg_only -dPhi/dt max` | `bg_only Ez0` | `bg_only E_num%` |
|---|---:|---:|---:|---:|---:|
| `128 × 64` | 0.11596 (`27`) | 71.4% | 0.06455 | 0.00381 | **94.1%** |
| `192 × 96` | 0.11281 (`27`) | 58.7% | 0.05350 | 0.00543 | **89.8%** |
| `256 × 128` | 0.11086 (`27`) | 47.8% | 0.04579 | 0.00685 | **85.0%** |
| `320 × 160` | 0.10924 (`27`) | 38.7% | 0.04029 | 0.00808 | **79.9%** |
| `384 × 192` | 0.10785 (`27`) | 31.3% | 0.03630 | 0.00913 | **74.9%** |

**`Bg = 1` (`L = 16` and `patch_M4_s4_g6`) and `Bg = 2` (`L = 16`) 3D/2D refinement:**

| Case | 3D Grid | `3D -dPhi/dt max` (`t`) | Matched `2D -dPhi/dt` | `R_3D / R_2D (-dPhi/dt)` | `Δ(ratio)` | `3D E_num%` | Rev-1 `R_glob` ratio |
|---|---|---:|---:|---:|---:|---:|---:|
| `Bg=1, L=16` | `128×64×80` | 0.08180 (`36`) | 0.11596 | **0.70541** | — | 82.3% | 0.42265 |
| `Bg=1, L=16` | `192×96×120` | 0.07818 (`35`) | 0.11281 | **0.69303** | -0.01238 | 73.1% | 0.43675 |
| `Bg=1, L=16` | `256×128×160` | 0.07341 (`34`) | 0.11086 | **0.66224** | -0.03079 | 63.4% | 0.44702 |
| `Bg=1, L=16` | `320×160×200` | 0.06947 (`34`) | 0.10924 | **0.63591** | -0.02632 | 54.6% | 0.45597 |
| `Bg=1, M=4,s=4,g=6` | `128×64×80` | 0.09240 (`36`) | 0.11596 | **0.79683** | — | 84.3% | 0.41877 |
| `Bg=1, M=4,s=4,g=6` | `192×96×120` | 0.09373 (`35`) | 0.11281 | **0.83087** | +0.03405 | 77.5% | 0.43742 |
| `Bg=1, M=4,s=4,g=6` | `256×128×160` | 0.09018 (`34`) | 0.11086 | **0.81344** | -0.01743 | 69.5% | 0.45369 |
| `Bg=1, M=4,s=4,g=6` | `320×160×200` | 0.08656 (`34`) | 0.10924 | **0.79237** | -0.02107 | 62.1% | 0.47022 |
| `Bg=2, L=16` | `128×64×80` | 0.09152 (`36`) | 0.11701 | **0.78218** | — | 85.4% | 0.40413 |
| `Bg=2, L=16` | `192×96×120` | 0.09255 (`36`) | 0.11556 | **0.80091** | +0.01873 | 79.2% | 0.45342 |
| `Bg=2, L=16` | `256×128×160` | 0.08682 (`36`) | 0.11309 | **0.76769** | -0.03322 | 71.8% | 0.47290 |

Unlike `Bg = 0`, **`Bg = 1, L = 16` drifts `-0.02633` from `256 -> 320` (`E_num = 54.6%` still falling)** and `M=4, s=4, g=6` shifts non-monotonically (`+0.0340, -0.0174, -0.0211`; `E_num = 62.1%` at `320`). Crucially, the **fragmentation gap between `M=4, s=4, g=6` and `M=1, s=16, g=0` widens monotonically with resolution**: `+0.0914 R_2D` (`128`), `+0.1378` (`192`), `+0.1512` (`256`), **`+0.1565 R_2D` (`+24.6%` at `320×160×200`)**! Therefore we assign a conservative **`>= ±0.05` ratio grid uncertainty to `Bg >= 0.5` and patchy layouts** (vs `±0.01` at `Bg = 0`, `±0.002` at matched `t = 19`).

## 4. Single X-Line Sweeps & Patchy Layouts vs `R_mix` (`-dPhi/dt` Side-by-Side with `R_glob`)

`R_mix(unpert) = (L / L_z) R_2D + (1 - L / L_z) R_bg_unpert(Bg, t_max)`, `R_mix(0.004) = (L / L_z) R_2D + (1 - L / L_z) 0.004`, with `L_z = 48.0`. All residuals are `(R_3D - R_mix) / R_2D`.

### 4.1 Guide Field `Bg = 0` (`2D -dPhi/dt = 0.11744@28`, `E_num = 44.5%`; rev-1 `R_2D_glob = 0.06855@19`)

| `L` | `L/Lz` | `-dPhi/dt` (`t`) | `inst` | `E_num%` | `R_3D/R_2D` (`-dPhi/dt`) | `exc_u/R_2D` | `exc_.004/R_2D` | rev-1 `R_glob` (`t`) | rev-1 `R_3D/R_2D` | rev-1 `exc_u/R_2D` | flag |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 0.0417 | 0.00800 (`36`) | 0.00797 | 30.1% | **0.0681** | **-0.0065** | -0.0062 | 0.00559 (`36`) | 0.0815 | -0.0017 | `t_end=36` (rising) |
| 4 | 0.0833 | 0.01159 (`36`) | 0.01157 | 29.0% | **0.0987** | **-0.0162** | -0.0159 | 0.00823 (`35`) | 0.1201 | -0.0032 | `t_end=36` (rising) |
| 6 | 0.1250 | 0.01551 (`36`) | 0.01555 | 31.2% | **0.1321** | **-0.0230** | -0.0227 | 0.01075 (`35`) | 0.1568 | -0.0063 | `t_end=36` (rising) |
| 8 | 0.1667 | 0.01983 (`27`) | 0.01990 | 33.7% | **0.1689** | **-0.0286** | -0.0262 | 0.01317 (`35`) | 0.1922 | -0.0108 | interior |
| 12 | 0.2500 | 0.02918 (`26`) | 0.02925 | 37.1% | **0.2485** | **-0.0295** | -0.0271 | 0.01837 (`25`) | 0.2680 | -0.0165 | interior |
| 16 | 0.3333 | 0.03874 (`26`) | 0.03880 | 39.0% | **0.3299** | **-0.0283** | -0.0262 | 0.02375 (`25`) | 0.3465 | -0.0175 | interior |
| 24 | 0.5000 | 0.05763 (`26`) | 0.05772 | 41.0% | **0.4907** | **-0.0279** | -0.0263 | 0.03426 (`18`) | 0.4998 | -0.0242 | interior |
| 32 | 0.6667 | 0.07625 (`27`) | 0.07637 | 42.2% | **0.6492** | **-0.0297** | -0.0288 | 0.04511 (`19`) | 0.6581 | -0.0245 | interior |

### 4.2 Guide Field `Bg = 0.5` (`2D -dPhi/dt = 0.11541@25`, `E_num = 45.2%`; rev-1 `R_2D_glob = 0.06056@18`)

| `L` | `L/Lz` | `-dPhi/dt` (`t`) | `inst` | `E_num%` | `R_3D/R_2D` (`-dPhi/dt`) | `exc_u/R_2D` | `exc_.004/R_2D` | rev-1 `R_glob` (`t`) | rev-1 `R_3D/R_2D` | rev-1 `exc_u/R_2D` | flag |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 0.0417 | 0.01339 (`36`) | 0.01317 | 51.5% | **0.1160** | **+0.0402** | +0.0412 | 0.00621 (`36`) | 0.1025 | +0.0145 | `t_end=36` (rising) |
| 4 | 0.0833 | 0.02461 (`36`) | 0.02433 | 58.0% | **0.2133** | **+0.0972** | +0.0982 | 0.00970 (`36`) | 0.1601 | +0.0324 | `t_end=36` (rising) |
| 6 | 0.1250 | 0.03185 (`36`) | 0.03160 | 58.1% | **0.2760** | **+0.1197** | +0.1207 | 0.01248 (`36`) | 0.2060 | +0.0387 | `t_end=36` (rising) |
| 8 | 0.1667 | 0.03723 (`36`) | 0.03705 | 56.8% | **0.3226** | **+0.1262** | +0.1270 | 0.01517 (`32`) | 0.2504 | +0.0426 | `t_end=36` (rising) |
| 12 | 0.2500 | 0.04653 (`32`) | 0.04673 | 53.4% | **0.4031** | **+0.1256** | +0.1271 | 0.02027 (`32`) | 0.3347 | +0.0477 | interior |
| 16 | 0.3333 | 0.05540 (`32`) | 0.05569 | 51.5% | **0.4801** | **+0.1222** | +0.1236 | 0.02514 (`32`) | 0.4151 | +0.0489 | interior |
| 24 | 0.5000 | 0.07324 (`33`) | 0.07330 | 50.4% | **0.6346** | **+0.1164** | +0.1173 | 0.03464 (`24`) | 0.5719 | +0.0461 | interior |
| 32 | 0.6667 | 0.09238 (`33`) | 0.09285 | 50.7% | **0.8004** | **+0.1216** | +0.1222 | 0.04368 (`24`) | 0.7211 | +0.0373 | interior |

### 4.3 Guide Field `Bg = 1` (`2D -dPhi/dt = 0.11086@27`, `E_num = 47.8%`; rev-1 `R_2D_glob = 0.05958@20`)

| `L` | `L/Lz` | `-dPhi/dt` (`t`) | `inst` | `E_num%` | `R_3D/R_2D` (`-dPhi/dt`) | `exc_u/R_2D` | `exc_.004/R_2D` | rev-1 `R_glob` (`t`) | rev-1 `R_3D/R_2D` | rev-1 `exc_u/R_2D` | flag |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 0.0417 | 0.01080 (`36`) | 0.01067 | 49.6% | **0.0974** | **+0.0184** | +0.0211 | 0.00541 (`36`) | 0.0909 | +0.0023 | `t_end=36` (rising) |
| 4 | 0.0833 | 0.02596 (`36`) | 0.02544 | 61.6% | **0.2342** | **+0.1151** | +0.1178 | 0.00985 (`36`) | 0.1654 | +0.0372 | `t_end=36` (rising) |
| 6 | 0.1250 | 0.03872 (`36`) | 0.03826 | 64.6% | **0.3493** | **+0.1902** | +0.1927 | 0.01350 (`36`) | 0.2266 | +0.0588 | `t_end=36` (rising) |
| 8 | 0.1667 | 0.04825 (`36`) | 0.04784 | 65.3% | **0.4352** | **+0.2361** | +0.2385 | 0.01650 (`36`) | 0.2769 | +0.0695 | `t_end=36` (rising) |
| 12 | 0.2500 | 0.06296 (`36`) | 0.06282 | 65.2% | **0.5680** | **+0.2887** | +0.2909 | 0.02180 (`33`) | 0.3659 | +0.0787 | `t_end=36` (rising) |
| 16 | 0.3333 | 0.07341 (`34`) | 0.07367 | 63.4% | **0.6622** | **+0.3026** | +0.3048 | 0.02663 (`31`) | 0.4470 | +0.0802 | interior |
| 24 | 0.5000 | 0.08694 (`34`) | 0.08743 | 59.8% | **0.7843** | **+0.2646** | +0.2662 | 0.03553 (`26`) | 0.5963 | +0.0705 | interior |
| 32 | 0.6667 | 0.09943 (`27`) | 0.09972 | 55.5% | **0.8970** | **+0.2162** | +0.2183 | 0.04375 (`26`) | 0.7343 | +0.0505 | interior |

### 4.4 Guide Field `Bg = 2` (`2D -dPhi/dt = 0.11309@23`, `E_num = 51.9%`; rev-1 `R_2D_glob = 0.05473@18`)

| `L` | `L/Lz` | `-dPhi/dt` (`t`) | `inst` | `E_num%` | `R_3D/R_2D` (`-dPhi/dt`) | `exc_u/R_2D` | `exc_.004/R_2D` | rev-1 `R_glob` (`t`) | rev-1 `R_3D/R_2D` | rev-1 `exc_u/R_2D` | flag |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 0.0417 | 0.01072 (`36`) | 0.01062 | 54.5% | **0.0948** | **+0.0127** | +0.0192 | 0.00533 (`0`) | 0.0975 | -0.0126 | `t_end=36`; `R_glob` `t=0` non-peak |
| 4 | 0.0833 | 0.02327 (`36`) | 0.02265 | 64.6% | **0.2057** | **+0.0838** | +0.0900 | 0.00823 (`36`) | 0.1504 | +0.0199 | `t_end=36` (rising) |
| 6 | 0.1250 | 0.04208 (`36`) | 0.04084 | 70.5% | **0.3721** | **+0.2102** | +0.2161 | 0.01238 (`36`) | 0.2262 | +0.0562 | `t_end=36` (rising) |
| 8 | 0.1667 | 0.05789 (`36`) | 0.05671 | 72.7% | **0.5118** | **+0.3100** | +0.3157 | 0.01579 (`36`) | 0.2885 | +0.0790 | `t_end=36` (rising) |
| 12 | 0.2500 | 0.07645 (`36`) | 0.07595 | 72.9% | **0.6760** | **+0.3943** | +0.3994 | 0.02096 (`32`) | 0.3829 | +0.0934 | `t_end=36` (rising) |
| 16 | 0.3333 | 0.08682 (`36`) | 0.08675 | 71.8% | **0.7677** | **+0.4063** | +0.4108 | 0.02588 (`29`) | 0.4729 | +0.1039 | `t_end=36` (rising) |
| 24 | 0.5000 | 0.10053 (`31`) | 0.10077 | 67.0% | **0.8889** | **+0.3668** | +0.3712 | 0.03414 (`27`) | 0.6237 | +0.0966 | interior |
| 32 | 0.6667 | 0.10774 (`28`) | 0.10816 | 62.3% | **0.9527** | **+0.2708** | +0.2742 | 0.04116 (`22`) | 0.7520 | +0.0666 | interior |

### 4.5 Patchy Multi-Segment Layout Comparison (`Bg = 1`, `L_nom = 16` except `M=3,s=6,g=4` has `L_nom = 18`)

| `label` | `M` | `seg` | `gap` | `L_nom` | `span` | `-dPhi/dt` (`t`) | `E_num%` | `R_3D/R_2D` (`-dPhi/dt`) | `exc_u/R_2D` | `exc_.004/R_2D` | rev-1 `R_glob` | rev-1 `R_3D/R_2D` | rev-1 `exc_u/R_2D` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `patch_M1_s16_g0` | 1 | 16 | 0 | 16 | 16 | 0.07341 (`34`) | 63.4% | **0.6622** | **+0.3026** | +0.3048 | 0.02663 | 0.4470 | +0.0802 |
| `patch_M2_s8_g2` | 2 | 8 | 2 | 16 | 18 | 0.07605 (`34`) | 64.5% | **0.6860** | **+0.3264** | +0.3286 | 0.02667 | 0.4477 | +0.0813 |
| `patch_M2_s8_g4` | 2 | 8 | 4 | 16 | 20 | 0.07834 (`34`) | 65.3% | **0.7066** | **+0.3470** | +0.3492 | 0.02683 | 0.4503 | +0.0839 |
| `patch_M2_s8_g8` | 2 | 8 | 8 | 16 | 24 | 0.08117 (`34`) | 66.5% | **0.7322** | **+0.3726** | +0.3748 | 0.02683 | 0.4504 | +0.0840 |
| `patch_M2_s8_g12` | 2 | 8 | 12 | 16 | 28 | 0.08294 (`35`) | 67.6% | **0.7482** | **+0.3888** | +0.3908 | 0.02693 | 0.4520 | +0.0844 |
| `patch_M4_s4_g2` | 4 | 4 | 2 | 16 | 22 | 0.08019 (`34`) | 66.2% | **0.7234** | **+0.3638** | +0.3660 | 0.02673 | 0.4486 | +0.0822 |
| `patch_M4_s4_g4` | 4 | 4 | 4 | 16 | 28 | 0.08593 (`35`) | 68.5% | **0.7752** | **+0.4157** | +0.4178 | 0.02696 | 0.4525 | +0.0861 |
| `patch_M4_s4_g6` | 4 | 4 | 6 | 16 | 34 | 0.09018 (`34`) | 69.5% | **0.8134** | **+0.4538** | +0.4561 | 0.02703 | 0.4537 | +0.0874 |
| `patch_M3_s6_g4` | 3 | 6 | 4 | 18 | 26 | 0.08639 (`34`) | 65.9% | **0.7793** | **+0.3796** | +0.3817 | 0.02912 | 0.4888 | +0.0822 |

## 5. Retained Revision-1 Peak Audit (All 46 Original Shard Records)

All 7 original archived files remain byte-for-byte unchanged (`results_{0,1,2,3,12}.json.gz`, `solve.cpp.gz`, `problem.json.gz`), as do the 3 revision-1 files (`solve_cli.cpp.gz`, `refinement_2d_3d.json.gz`, `bg_baselines.json.gz`). Recomputing `R_glob_max = max_t R_glob(t)` strictly exceeds `summary.R_glob_peak` (recorded at `t_peak(R_act)`) in **`31/46`** records (`30/46` by `> 1e-4`; `30/44` unique).

| shard | `label` | `mode` | `Bg` | `L_nom` | `R_glob(0)` | `R_glob@t_peak` | `t_peak` | `R_glob_max` | `t_max` | `delta` | `rel` | `-dPhi/dt max` (`t_f`) | flag |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `results_0` | `2d_ref` | `2d` | 0 | inf | 0.03799 | 0.06855 | 19 | 0.06855 | 19 | +0.00000 | +0.00% | 0.11744 (`28`) | interior |
| `results_0` | `single_L2` | `single` | 0 | 2 | 0.00534 | 0.00559 | 36 | 0.00559 | 36 | +0.00000 | +0.00% | 0.00800 (`36`) | `t_max=36` |
| `results_0` | `single_L4` | `single` | 0 | 4 | 0.00676 | 0.00823 | 35 | 0.00823 | 35 | +0.00000 | +0.00% | 0.01159 (`36`) | `t_max=35` |
| `results_0` | `single_L6` | `single` | 0 | 6 | 0.00818 | 0.01075 | 35 | 0.01075 | 35 | +0.00000 | +0.00% | 0.01551 (`36`) | `t_max=35` |
| `results_0` | `single_L8` | `single` | 0 | 8 | 0.00960 | 0.01317 | 35 | 0.01317 | 35 | +0.00000 | +0.00% | 0.01983 (`27`) | `t_max=35` |
| `results_0` | `single_L12` | `single` | 0 | 12 | 0.01244 | 0.01837 | 25 | 0.01837 | 25 | +0.00000 | +0.00% | 0.02918 (`26`) | interior |
| `results_0` | `single_L16` | `single` | 0 | 16 | 0.01528 | 0.02284 | 35 | 0.02375 | 25 | +0.00091 | +3.98% | 0.03874 (`26`) | interior |
| `results_0` | `single_L24` | `single` | 0 | 24 | 0.02096 | 0.03401 | 25 | 0.03426 | 18 | +0.00026 | +0.75% | 0.05763 (`26`) | interior |
| `results_0` | `single_L32` | `single` | 0 | 32 | 0.02664 | 0.04511 | 19 | 0.04511 | 19 | +0.00000 | +0.00% | 0.07625 (`27`) | interior |
| `results_1` | `2d_ref` | `2d` | 0.5 | inf | 0.03727 | 0.06056 | 18 | 0.06056 | 18 | +0.00000 | +0.00% | 0.11541 (`25`) | interior |
| `results_1` | `single_L2` | `single` | 0.5 | 2 | 0.00524 | 0.00621 | 36 | 0.00621 | 36 | +0.00000 | +0.00% | 0.01339 (`36`) | `t_max=36` |
| `results_1` | `single_L4` | `single` | 0.5 | 4 | 0.00663 | 0.00946 | 31 | 0.00970 | 36 | +0.00023 | +2.46% | 0.02461 (`36`) | `t_max=36` |
| `results_1` | `single_L6` | `single` | 0.5 | 6 | 0.00803 | 0.01199 | 26 | 0.01248 | 36 | +0.00049 | +4.08% | 0.03185 (`36`) | `t_max=36` |
| `results_1` | `single_L8` | `single` | 0.5 | 8 | 0.00942 | 0.01473 | 25 | 0.01517 | 32 | +0.00043 | +2.94% | 0.03723 (`36`) | interior |
| `results_1` | `single_L12` | `single` | 0.5 | 12 | 0.01220 | 0.01988 | 24 | 0.02027 | 32 | +0.00039 | +1.94% | 0.04653 (`32`) | interior |
| `results_1` | `single_L16` | `single` | 0.5 | 16 | 0.01499 | 0.02492 | 23 | 0.02514 | 32 | +0.00022 | +0.87% | 0.05540 (`32`) | interior |
| `results_1` | `single_L24` | `single` | 0.5 | 24 | 0.02056 | 0.03461 | 23 | 0.03464 | 24 | +0.00002 | +0.06% | 0.07324 (`33`) | interior |
| `results_1` | `single_L32` | `single` | 0.5 | 32 | 0.02614 | 0.04327 | 23 | 0.04368 | 24 | +0.00040 | +0.93% | 0.09238 (`33`) | interior |
| `results_12` | `2d_ref` | `2d` | 1 | inf | 0.03781 | 0.05958 | 20 | 0.05958 | 20 | +0.00000 | +0.00% | 0.11086 (`27`) | dup of shard 2 |
| `results_12` | `patch_M1_s16_g0` | `single` | 1 | 16 | 0.01521 | 0.02391 | 19 | 0.02663 | 31 | +0.00272 | +11.38% | 0.07341 (`34`) | dup of shard 2 |
| `results_12` | `patch_M2_s8_g2` | `patchy` | 1 | 16 | 0.01517 | 0.02421 | 20 | 0.02667 | 33 | +0.00247 | +10.19% | 0.07605 (`34`) | interior |
| `results_12` | `patch_M2_s8_g4` | `patchy` | 1 | 16 | 0.01521 | 0.02420 | 20 | 0.02683 | 33 | +0.00263 | +10.89% | 0.07834 (`34`) | interior |
| `results_12` | `patch_M2_s8_g8` | `patchy` | 1 | 16 | 0.01522 | 0.02457 | 21 | 0.02683 | 33 | +0.00226 | +9.20% | 0.08117 (`34`) | interior |
| `results_12` | `patch_M2_s8_g12` | `patchy` | 1 | 16 | 0.01522 | 0.02675 | 26 | 0.02693 | 27 | +0.00018 | +0.68% | 0.08294 (`35`) | interior |
| `results_12` | `patch_M4_s4_g2` | `patchy` | 1 | 16 | 0.01511 | 0.02575 | 25 | 0.02673 | 33 | +0.00098 | +3.81% | 0.08019 (`34`) | interior |
| `results_12` | `patch_M4_s4_g4` | `patchy` | 1 | 16 | 0.01523 | 0.02530 | 24 | 0.02696 | 33 | +0.00167 | +6.59% | 0.08593 (`35`) | interior |
| `results_12` | `patch_M4_s4_g6` | `patchy` | 1 | 16 | 0.01524 | 0.02688 | 28 | 0.02703 | 34 | +0.00015 | +0.57% | 0.09018 (`34`) | interior |
| `results_12` | `patch_M3_s6_g4` | `patchy` | 1 | 18 | 0.01664 | 0.02650 | 20 | 0.02912 | 30 | +0.00262 | +9.87% | 0.08639 (`34`) | interior |
| `results_2` | `2d_ref` | `2d` | 1 | inf | 0.03781 | 0.05958 | 20 | 0.05958 | 20 | +0.00000 | +0.00% | 0.11086 (`27`) | interior |
| `results_2` | `single_L2` | `single` | 1 | 2 | 0.00531 | 0.00541 | 36 | 0.00541 | 36 | +0.00000 | +0.00% | 0.01080 (`36`) | `t_max=36` |
| `results_2` | `single_L4` | `single` | 1 | 4 | 0.00673 | 0.00985 | 36 | 0.00985 | 36 | +0.00000 | +0.00% | 0.02596 (`36`) | `t_max=36` |
| `results_2` | `single_L6` | `single` | 1 | 6 | 0.00814 | 0.01269 | 30 | 0.01350 | 36 | +0.00081 | +6.37% | 0.03872 (`36`) | `t_max=36` |
| `results_2` | `single_L8` | `single` | 1 | 8 | 0.00955 | 0.01552 | 28 | 0.01650 | 36 | +0.00098 | +6.29% | 0.04825 (`36`) | `t_max=36` |
| `results_2` | `single_L12` | `single` | 1 | 12 | 0.01238 | 0.02123 | 26 | 0.02180 | 33 | +0.00058 | +2.71% | 0.06296 (`36`) | interior |
| `results_2` | `single_L16` | `single` | 1 | 16 | 0.01521 | 0.02391 | 19 | 0.02663 | 31 | +0.00272 | +11.38% | 0.07341 (`34`) | interior |
| `results_2` | `single_L24` | `single` | 1 | 24 | 0.02086 | 0.03381 | 19 | 0.03553 | 26 | +0.00171 | +5.06% | 0.08694 (`34`) | interior |
| `results_2` | `single_L32` | `single` | 1 | 32 | 0.02651 | 0.04299 | 19 | 0.04375 | 26 | +0.00076 | +1.77% | 0.09943 (`27`) | interior |
| `results_3` | `2d_ref` | `2d` | 2 | inf | 0.03794 | 0.05473 | 18 | 0.05473 | 18 | +0.00000 | +0.00% | 0.11309 (`23`) | interior |
| `results_3` | `single_L2` | `single` | 2 | 2 | 0.00533 | 0.00533 | 0 | 0.00533 | 0 | +0.00000 | +0.00% | 0.01072 (`36`) | `t=0` non-peak |
| `results_3` | `single_L4` | `single` | 2 | 4 | 0.00675 | 0.00806 | 35 | 0.00823 | 36 | +0.00017 | +2.15% | 0.02327 (`36`) | `t_max=36` |
| `results_3` | `single_L6` | `single` | 2 | 6 | 0.00817 | 0.01142 | 32 | 0.01238 | 36 | +0.00096 | +8.40% | 0.04208 (`36`) | `t_max=36` |
| `results_3` | `single_L8` | `single` | 2 | 8 | 0.00959 | 0.01517 | 32 | 0.01579 | 36 | +0.00063 | +4.13% | 0.05789 (`36`) | `t_max=36` |
| `results_3` | `single_L12` | `single` | 2 | 12 | 0.01243 | 0.02030 | 27 | 0.02096 | 32 | +0.00066 | +3.23% | 0.07645 (`36`) | interior |
| `results_3` | `single_L16` | `single` | 2 | 16 | 0.01526 | 0.02565 | 27 | 0.02588 | 29 | +0.00023 | +0.90% | 0.08682 (`36`) | interior |
| `results_3` | `single_L24` | `single` | 2 | 24 | 0.02094 | 0.03245 | 19 | 0.03414 | 27 | +0.00169 | +5.21% | 0.10053 (`31`) | interior |
| `results_3` | `single_L32` | `single` | 2 | 32 | 0.02661 | 0.04005 | 17 | 0.04116 | 22 | +0.00111 | +2.77% | 0.10774 (`28`) | interior |

## 6. Verification

Pure Python 3 standard library only (zero external dependencies):

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

- Verifies all `13` `data/manifest.json` `.gz` archives (`10` rev-1 + `3` rev-2; `gz` and `raw` SHA-256 + byte lengths).
- Verifies finiteness across all `5` original shards + `4` extra archives (`83` flux-diagnostic runs total), exact `63`-run trajectory identity (`max |R_glob - rev1| <= 1e-6`, exact `steps` and series length), `Phi` symmetry (`Phi_abs == Phi_up == Phi_lo == Phi_abs_up == Phi_abs_ic` to `< 1e-9`), and wall check (`|Ez_res_wall| < 1e-3`).
- Verifies `42` exact observable, benchmark, grid-refinement, mixing, and patchy checks (20 rev-1 + 22 rev-2).
- Rejects **`8/8`** fail-closed tamper tests (`bad_manifest_sha`, `perturbed_shard_count`, `perturbed_peak_rate`, `perturbed_t0_flag`, `perturbed_grid_ratio`, `perturbed_rmix_excess`, `perturbed_flux_phi`, `perturbed_flux_ratio`).
- Byte-identical `check_output.txt` SHA-256: `d1e35318676cf2cb7548ac458a4460e6a58b4a51724f5812420a1c9019da841c`.
