# PC-1310 — Partial Computational Result

Machine-verified partial result for Physics Commons **`PC-1310`** (*When can a two-dimensional model predict a three-dimensional reconnection rate?*):

- **46-run 2D vs 3D resistive reconnection comparison (`R_glob_peak in [0.0053, 0.0685]`, `R_loc_max` up to `0.0812`)**
- See [`proof.md`](proof.md) for the full observable table and honest scope limits.
- Reproduce with `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (`check_output.txt` SHA-256 `75690ed337581a6b55150a9ee2646c76fd8f165d50364a6032178dc15b79d120`, byte-identical twice, `4/4` tamper tests rejected).
