# PC-1310: 46-run 2D vs 3D resistive reconnection comparison (`R_glob_peak in [0.0053, 0.0685]`, `R_loc_max` up to `0.0812`)

Machine-verified **partial computational result** for Physics Commons problem **`PC-1310`** (*When can a two-dimensional model predict a three-dimensional reconnection rate?*).

> **Honest scope boundary:** Moderate-resolution resistive-MHD patch comparison (`eta_b=0.004`); does **not** resolve collisionless kinetic reconnection or asymptotic Lundquist-number scaling.

## 1. Key Physics Summary

- **Headline result:** 46-run 2D vs 3D resistive reconnection comparison (`R_glob_peak in [0.0053, 0.0685]`, `R_loc_max` up to `0.0812`)
- **Shards archived:** `5` completed non-smoke shard(s) (`data/results*.json.gz`), zero NaN/Inf values.
- **Source code:** `data/solve.cpp.gz` (lossless `gzip -9 -n`).

## 2. Reproducible Observable Table

| `mode` | `n_patches` | `n` | `mean R_glob_peak` | `mean R_active_peak` | `mean R_loc_max` | `mean v_out_peak` | `max divB` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `2d` | 1 | 5 | 0.06060 | 0.06060 | 0.06060 | 1.1223 | 0.0234 |
| `patchy` | 2 | 4 | 0.02493 | 0.04440 | 0.06746 | 0.8522 | 0.0073 |
| `patchy` | 3 | 1 | 0.02650 | 0.03927 | 0.06684 | 0.7495 | 0.0078 |
| `patchy` | 4 | 3 | 0.02597 | 0.03499 | 0.06631 | 0.9726 | 0.0073 |
| `single` | 1 | 33 | 0.02033 | 0.04575 | 0.06562 | 1.1616 | 0.0185 |

## 3. Verification

Pure Python 3 standard library only (zero external dependencies):

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

- Verified byte-identical across 2 consecutive runs (`check_output.txt` SHA-256 `75690ed337581a6b55150a9ee2646c76fd8f165d50364a6032178dc15b79d120`).
- Rejects `4/4` fail-closed tamper tests (`bad_manifest_sha`, `perturbed_shard_count`, `perturbed_observable`, `perturbed_flag`).
