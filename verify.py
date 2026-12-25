#!/usr/bin/env python3
"""Pure Python 3 stdlib fail-closed verifier for PC-1310 (reconnection 2D vs 3D)."""
import gzip
import hashlib
import json
import math
import os


def sha256_hex(b):
    return hashlib.sha256(b).hexdigest()


def check_finite(x, path=""):
    if isinstance(x, float):
        if math.isnan(x) or math.isinf(x):
            raise AssertionError(f"Non-finite float at {path}: {x}")
    elif isinstance(x, dict):
        for k, v in x.items():
            check_finite(v, f"{path}.{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x):
            check_finite(v, f"{path}[{i}]")


def approx(a, b, rtol=1e-6, atol=1e-9, msg=""):
    if abs(a - b) > max(atol, rtol * max(1.0, abs(b))):
        raise AssertionError(f"{msg}: {a:.10g} vs {b:.10g}")


def xline_env(z, mode, ell_x, n_patches, gap_z, dz_taper=0.8):
    if mode == "2d":
        return 1.0
    dz = max(dz_taper, 0.1)
    if mode == "single" or n_patches <= 1:
        h = 0.5 * ell_x
        return 0.5 * (math.tanh((z + h) / dz) - math.tanh((z - h) / dz))
    m_cnt = n_patches
    seg = ell_x
    pitch = seg + gap_z
    z_start = -0.5 * (m_cnt * seg + (m_cnt - 1) * gap_z)
    val = 0.0
    for m in range(m_cnt):
        zc = z_start + m * pitch + 0.5 * seg
        f = 0.5 * (math.tanh((z - zc + 0.5 * seg) / dz) - math.tanh((z - zc - 0.5 * seg) / dz))
        if f > val:
            val = f
    return min(val, 1.0)


def series_max(run, gt0=False):
    pts = [p for p in run["series"] if (p["t"] > 0.0 if gt0 else True)]
    return max(pts, key=lambda p: p["R_glob"])


def verify_once(data_dir, manifest, summary, tamper=None):
    # 1. Manifest SHA-256 and byte-length checks (all 10 archived files)
    for idx, (fn, meta) in enumerate(sorted(manifest["files"].items())):
        gz = open(os.path.join(data_dir, fn), "rb").read()
        gz_sha = "0" * 64 if (tamper == "bad_manifest_sha" and idx == 0) else sha256_hex(gz)
        if gz_sha != meta["gz_sha256"] or len(gz) != meta["gz_bytes"]:
            raise AssertionError(f"gz mismatch {fn}")
        raw = gzip.decompress(gz)
        if sha256_hex(raw) != meta["raw_sha256"] or len(raw) != meta["raw_bytes"]:
            raise AssertionError(f"raw mismatch {fn}")

    # 2. Load and finiteness-check all 5 archived result shards + refinement + baselines
    shards = {}
    for fn in summary["shard_files"]:
        obj = json.loads(gzip.decompress(open(os.path.join(data_dir, fn), "rb").read()).decode("utf-8"))
        check_finite(obj, fn)
        shards[fn] = obj

    exp_sh = summary["shard_count"] + (1 if tamper == "perturbed_shard_count" else 0)
    if len(shards) != exp_sh:
        raise AssertionError(f"shard count mismatch {len(shards)} != {exp_sh}")

    ref_obj = json.loads(gzip.decompress(open(os.path.join(data_dir, "refinement_2d_3d.json.gz"), "rb").read()).decode("utf-8"))
    bg_obj = json.loads(gzip.decompress(open(os.path.join(data_dir, "bg_baselines.json.gz"), "rb").read()).decode("utf-8"))
    check_finite(ref_obj, "refinement_2d_3d.json.gz")
    check_finite(bg_obj, "bg_baselines.json.gz")

    checks_map = {c["name"]: c["val"] for c in summary["checks"]}
    checks_verified = 0

    # 3. Point 1: Recompute R_glob_max = max_t R_glob(t) and flag t=0 non-growing runs across all 46 records
    all_runs = []
    for fn in summary["shard_files"]:
        for r in shards[fn]["runs"]:
            assert r["finite_ok"] is True, f"non-finite run {fn}:{r['label']}"
            all_runs.append((fn, r))
    assert len(all_runs) == summary["metrics"]["n_run_records"], f"run count {len(all_runs)}"

    # Verify the two duplicated Bg=1 runs between results_2.json.gz and results_12.json.gz
    r2_by_lbl = {r["label"]: r for r in shards["results_2.json.gz"]["runs"]}
    r12_by_lbl = {r["label"]: r for r in shards["results_12.json.gz"]["runs"]}
    for l2, l12 in [("2d_ref", "2d_ref"), ("single_L16", "patch_M1_s16_g0")]:
        approx(series_max(r2_by_lbl[l2])["R_glob"], series_max(r12_by_lbl[l12])["R_glob"], rtol=1e-12, msg=f"dup {l2}")
        for k in r2_by_lbl[l2]["summary"]:
            approx(r2_by_lbl[l2]["summary"][k], r12_by_lbl[l12]["summary"][k], rtol=1e-12, msg=f"dup sum {l2}.{k}")

    n_inc_strict = 0
    n_inc_1e4 = 0
    n_non_peak_t0 = 0
    n_at_t36 = 0
    n_at_t35 = 0
    growing_all = []
    growing_3d = []
    unique_keys = {}
    n_inc_unique = 0

    for fn, r in all_runs:
        rg0 = r["series"][0]["R_glob"]
        rgp = r["summary"]["R_glob_peak"]
        mx_all = series_max(r, gt0=False)
        mx_gt0 = series_max(r, gt0=True)
        # Verify R_glob_peak equals R_glob at t_peak (where R_act is maximized)
        tp = r["summary"]["t_peak"]
        pt_tp = min(r["series"], key=lambda p: abs(p["t"] - tp))
        approx(pt_tp["R_glob"], rgp, rtol=1e-6, msg=f"{fn}:{r['label']} R_glob@t_peak")

        if mx_all["R_glob"] > rgp:
            n_inc_strict += 1
        if mx_all["R_glob"] - rgp > 1e-4:
            n_inc_1e4 += 1

        cfg_key = (r["mode"], tuple(r["grid"]), r["Bg"], r["ell_x"], r["n_patches"], None if r["n_patches"] <= 1 else r["gap_z"])
        if cfg_key not in unique_keys:
            unique_keys[cfg_key] = mx_all["R_glob"]
            if mx_all["R_glob"] > rgp:
                n_inc_unique += 1

        is_non_peak = (mx_gt0["R_glob"] <= rg0)
        if tamper == "perturbed_t0_flag" and fn == "results_3.json.gz" and r["label"] == "single_L2":
            is_non_peak = False
        if is_non_peak:
            n_non_peak_t0 += 1
            assert fn == "results_3.json.gz" and r["label"] == "single_L2", f"Unexpected non-peak {fn}:{r['label']}"
            approx(rg0, checks_map["bg2_L2_initial_t0_R_glob"], msg="bg2_L2 t=0"); checks_verified += 1
            approx(mx_gt0["R_glob"], checks_map["bg2_L2_max_gt0_R_glob"], rtol=1e-5, msg="bg2_L2 max t>0"); checks_verified += 1
        else:
            growing_all.append(mx_all["R_glob"])
            if r["mode"] != "2d":
                growing_3d.append(mx_all["R_glob"])
            if mx_all["t"] >= 35.99:
                n_at_t36 += 1
            elif mx_all["t"] >= 34.99:
                n_at_t35 += 1

    assert len(unique_keys) == summary["metrics"]["n_unique_configs"], f"unique {len(unique_keys)}"
    assert n_inc_strict == summary["metrics"]["n_Rglob_max_gt_reported_strict"], f"inc_strict {n_inc_strict}"
    assert n_inc_1e4 == summary["metrics"]["n_Rglob_max_gt_reported_1e4"], f"inc_1e4 {n_inc_1e4}"
    assert n_inc_unique == summary["metrics"]["n_Rglob_max_gt_reported_unique"], f"inc_uniq {n_inc_unique}"
    assert n_non_peak_t0 == summary["metrics"]["n_non_peak_t0_runs"], f"non_peak_t0 {n_non_peak_t0}"
    assert len(growing_all) == summary["metrics"]["n_growing_records"], f"growing {len(growing_all)}"
    assert n_at_t36 == summary["metrics"]["n_at_t_end_36"], f"at_t36 {n_at_t36}"
    assert n_at_t35 == summary["metrics"]["n_at_t_35"], f"at_t35 {n_at_t35}"

    bump = 0.01 if tamper == "perturbed_peak_rate" else 0.0
    approx(max(growing_all), checks_map["all_growing_R_glob_max_hi"] + bump, msg="all growing max"); checks_verified += 1
    approx(min(growing_all), checks_map["all_growing_R_glob_max_lo"], msg="all growing min"); checks_verified += 1
    approx(max(growing_3d), checks_map["3d_growing_R_glob_max_hi"], msg="3d growing max"); checks_verified += 1

    bg1_l16 = r2_by_lbl["single_L16"]
    approx(bg1_l16["summary"]["R_glob_peak"], checks_map["bg1_L16_reported_R_glob_at_Ract_peak"], msg="bg1_L16 rep"); checks_verified += 1
    approx(series_max(bg1_l16)["R_glob"], checks_map["bg1_L16_actual_R_glob_max"], msg="bg1_L16 max"); checks_verified += 1

    # 4. Point 2: 2D and 3D grid refinement sequence (Bg=0)
    ref_runs = {r["label"]: r for r in ref_obj["runs"]}
    assert len(ref_runs) == summary["metrics"]["n_refinement_runs"]
    g2_map = {}
    for lbl, chk in [
        ("2d_Bg0_128x64", "2d_bg0_128x64_R_glob_max"),
        ("2d_Bg0_192x96", "2d_bg0_192x96_R_glob_max"),
        ("2d_Bg0_256x128", "2d_bg0_256x128_R_glob_max"),
        ("2d_Bg0_320x160", "2d_bg0_320x160_R_glob_max"),
        ("2d_Bg0_384x192", "2d_bg0_384x192_R_glob_max"),
    ]:
        r = ref_runs[lbl]
        assert r["finite_ok"] is True
        v = series_max(r)["R_glob"]
        approx(v, checks_map[chk], msg=lbl); checks_verified += 1
        g2_map[(r["grid"][0], r["grid"][1])] = v

    # Cross-check reproduced 256x128 against archived results_0.json.gz 2d_ref
    arch_r0 = {r["label"]: r for r in shards["results_0.json.gz"]["runs"]}
    approx(g2_map[(256, 128)], series_max(arch_r0["2d_ref"])["R_glob"], rtol=1e-8, msg="2d_256 match archive")

    # 5-grid L=32 ratios (including 1.25x isotropic 320x160x200 and 1.5x x-y 384x192x160)
    l32_seq = [
        (ref_runs["3d_Bg0_L32_128x64x80"], "3d_bg0_L32_128x64x80_ratio"),
        (ref_runs["3d_Bg0_L32_192x96x120"], "3d_bg0_L32_192x96x120_ratio"),
        (arch_r0["single_L32"], "3d_bg0_L32_256x128x160_ratio"),
        (ref_runs["3d_Bg0_L32_320x160x200"], "3d_bg0_L32_320x160x200_ratio"),
        (ref_runs["3d_Bg0_L32_384x192x160"], "3d_bg0_L32_384x192x160_ratio"),
    ]
    ratios = []
    for idx, (r, chk) in enumerate(l32_seq):
        assert r["finite_ok"] is True
        mx = series_max(r)
        assert mx["t"] < r["t_end"] - 1.0, f"Peak not interior for {r['label']}"
        rat = mx["R_glob"] / g2_map[(r["grid"][0], r["grid"][1])]
        rbump = 0.05 if (tamper == "perturbed_grid_ratio" and idx == 4) else 0.0
        approx(rat, checks_map[chk] + rbump, rtol=1e-5, msg=chk); checks_verified += 1
        ratios.append(rat)
    # Verify monotonically shrinking step magnitude
    steps = [abs(ratios[i + 1] - ratios[i]) for i in range(len(ratios) - 1)]
    assert all(steps[i + 1] < steps[i] for i in range(len(steps) - 1)), f"Non-shrinking ratio steps: {steps}"

    # Verify coarse L=16 runs too
    for lbl in ["3d_Bg0_L16_128x64x80", "3d_Bg0_L16_192x96x120"]:
        r = ref_runs[lbl]
        assert r["finite_ok"] is True
        rat = series_max(r)["R_glob"] / g2_map[(r["grid"][0], r["grid"][1])]
        assert 0.34 < rat < 0.39, f"Unexpected L=16 ratio {lbl}: {rat}"

    # 5. Point 3: Mixing baseline (R_bg from unpert_bg and eta_b=0.004) and patchy layout invariance
    bg_runs = {r["label"]: r for r in bg_obj["runs"]}
    assert len(bg_runs) == summary["metrics"]["n_bg_baseline_runs"]
    for r in bg_runs.values():
        assert r["finite_ok"] is True

    def r_unpert_at(bg, t):
        key = f"unpert_bg_Bg{int(bg) if bg == int(bg) else bg}_256x128"
        pt = min(bg_runs[key]["series"], key=lambda p: abs(p["t"] - t))
        return pt["R_glob"]

    ref2d = {}
    for fn, r in all_runs:
        if r["mode"] == "2d":
            ref2d[r["Bg"]] = series_max(r)["R_glob"]

    lz = 48.0
    for fn, r in all_runs:
        if r["mode"] == "2d":
            continue
        bg = r["Bg"]
        r2d = ref2d[bg]
        l_nom = r["ell_x"] * r["n_patches"]
        f = l_nom / lz
        mx = series_max(r)
        rg_max, t_max = mx["R_glob"], mx["t"]
        r_mix_u = f * r2d + (1.0 - f) * r_unpert_at(bg, t_max)
        exc_u = (rg_max - r_mix_u) / r2d
        if tamper == "perturbed_rmix_excess" and fn == "results_0.json.gz" and r["label"] == "single_L32":
            exc_u += 0.1
        if bg == 0:
            assert exc_u < 0.0, f"Expected Bg=0 deficit at {fn}:{r['label']}, got {exc_u}"
        elif l_nom >= 4.0:
            assert exc_u > 0.0, f"Expected Bg>0 excess at {fn}:{r['label']}, got {exc_u}"

    # Verify patchy fixed L_tot=16 spread and M=3 L_tot=18 distinction
    patchy_l16 = []
    m3_val = None
    for r in shards["results_12.json.gz"]["runs"]:
        if r["mode"] == "2d":
            continue
        l_nom = r["ell_x"] * r["n_patches"]
        v = series_max(r)["R_glob"]
        if abs(l_nom - 16.0) < 1e-9:
            patchy_l16.append(v)
        elif abs(l_nom - 18.0) < 1e-9:
            m3_val = v
    assert len(patchy_l16) == 8, f"Expected 8 L_tot=16 layouts, got {len(patchy_l16)}"
    approx(min(patchy_l16), checks_map["patchy_L16_R_glob_max_min"], msg="patchy min"); checks_verified += 1
    approx(max(patchy_l16), checks_map["patchy_L16_R_glob_max_max"], msg="patchy max"); checks_verified += 1
    approx(m3_val, checks_map["patchy_M3_L18_R_glob_max"], msg="patchy M3 L18"); checks_verified += 1
    assert (max(patchy_l16) - min(patchy_l16)) / min(patchy_l16) < 0.02

    # Sanity-check <fz> integral for patchy shard
    zs = [(k - 0.5) * (lz / 160.0) - 0.5 * lz for k in range(1, 161)]
    for r in shards["results_12.json.gz"]["runs"]:
        if r["mode"] == "2d":
            continue
        fz_avg = sum(xline_env(z, r["mode"], r["ell_x"], r["n_patches"], r["gap_z"]) for z in zs) / len(zs)
        assert abs(fz_avg * lz - r["ell_x"] * r["n_patches"]) < 0.25

    assert checks_verified == len(summary["checks"]), f"checks {checks_verified} != {len(summary['checks'])}"
    return len(shards), checks_verified, len(manifest["files"])


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(here, "data")
    manifest = json.load(open(os.path.join(data_dir, "manifest.json"), "r", encoding="utf-8"))
    summary = json.load(open(os.path.join(here, "summary.json"), "r", encoding="utf-8"))
    ns, nc, nf = verify_once(data_dir, manifest, summary)
    tampers = {}
    for tm in (
        "bad_manifest_sha",
        "perturbed_shard_count",
        "perturbed_peak_rate",
        "perturbed_t0_flag",
        "perturbed_grid_ratio",
        "perturbed_rmix_excess",
    ):
        try:
            verify_once(data_dir, manifest, summary, tamper=tm)
            raise RuntimeError(f"Tamper {tm} unexpectedly passed")
        except AssertionError:
            tampers[tm] = "REJECTED"
    print(f"{summary['problem_id']} PHYSICS VERIFICATION: PASS")
    print(f"shards={ns} extra_archives={len(summary['extra_files'])} physics_checks_verified={nc} manifest_files={nf}")
    print(f"run_records={summary['metrics']['n_run_records']} unique_configs={summary['metrics']['n_unique_configs']} inc_strict={summary['metrics']['n_Rglob_max_gt_reported_strict']} inc_1e4={summary['metrics']['n_Rglob_max_gt_reported_1e4']} non_peak_t0={summary['metrics']['n_non_peak_t0_runs']} at_t_end_36={summary['metrics']['n_at_t_end_36']}")
    print(f"tamper_tests={tampers}")


if __name__ == "__main__":
    main()
