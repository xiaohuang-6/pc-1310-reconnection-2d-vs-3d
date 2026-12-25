#!/usr/bin/env python3
"""Pure Python 3 stdlib fail-closed verifier for PC-1310 (rev-1 R_glob + rev-2 -dPhi/dt)."""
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


def dphi_series(run, key="Phi_abs"):
    s = run["series"]
    n = len(s)
    out = []
    for i in range(n):
        if i == 0:
            rate = -(s[1][key] - s[0][key]) / (s[1]["t"] - s[0]["t"])
        elif i == n - 1:
            rate = -(s[n - 1][key] - s[n - 2][key]) / (s[n - 1]["t"] - s[n - 2]["t"])
        else:
            rate = -(s[i + 1][key] - s[i - 1][key]) / (s[i + 1]["t"] - s[i - 1]["t"])
        out.append((s[i]["t"], rate, s[i]))
    return out


def flux_max(run, key="Phi_abs", t_lo=None, t_hi=None, gt0=False):
    ds = dphi_series(run, key)
    if gt0:
        ds = ds[1:]
    if t_lo is not None:
        ds = [x for x in ds if x[0] >= t_lo]
    if t_hi is not None:
        ds = [x for x in ds if x[0] <= t_hi]
    return max(ds, key=lambda x: x[1])


def verify_once(data_dir, manifest, summary, tamper=None):
    # 1. Manifest SHA-256 and byte-length checks (all 13 archived files)
    for idx, (fn, meta) in enumerate(sorted(manifest["files"].items())):
        gz = open(os.path.join(data_dir, fn), "rb").read()
        gz_sha = "0" * 64 if (tamper == "bad_manifest_sha" and idx == 0) else sha256_hex(gz)
        if gz_sha != meta["gz_sha256"] or len(gz) != meta["gz_bytes"]:
            raise AssertionError(f"gz mismatch {fn}")
        raw = gzip.decompress(gz)
        if sha256_hex(raw) != meta["raw_sha256"] or len(raw) != meta["raw_bytes"]:
            raise AssertionError(f"raw mismatch {fn}")

    # 2. Load and finiteness-check all 5 original shards + 4 extra archives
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
    fx_sw_obj = json.loads(gzip.decompress(open(os.path.join(data_dir, "flux_sweeps.json.gz"), "rb").read()).decode("utf-8"))
    fx_ex_obj = json.loads(gzip.decompress(open(os.path.join(data_dir, "flux_baselines_and_refinement.json.gz"), "rb").read()).decode("utf-8"))
    for name, obj in [
        ("refinement_2d_3d.json.gz", ref_obj),
        ("bg_baselines.json.gz", bg_obj),
        ("flux_sweeps.json.gz", fx_sw_obj),
        ("flux_baselines_and_refinement.json.gz", fx_ex_obj),
    ]:
        check_finite(obj, name)

    checks_map = {c["name"]: c["val"] for c in summary["checks"]}
    checks_verified = 0

    # 3. Rev-1 R_glob_max audit across all 46 archived records
    all_runs = []
    for fn in summary["shard_files"]:
        for r in shards[fn]["runs"]:
            assert r["finite_ok"] is True, f"non-finite run {fn}:{r['label']}"
            all_runs.append((fn, r))
    assert len(all_runs) == summary["metrics"]["n_run_records"], f"run count {len(all_runs)}"

    r2_by_lbl = {r["label"]: r for r in shards["results_2.json.gz"]["runs"]}
    r12_by_lbl = {r["label"]: r for r in shards["results_12.json.gz"]["runs"]}
    for l2, l12 in [("2d_ref", "2d_ref"), ("single_L16", "patch_M1_s16_g0")]:
        approx(series_max(r2_by_lbl[l2])["R_glob"], series_max(r12_by_lbl[l12])["R_glob"], rtol=1e-12, msg=f"dup {l2}")
        for k in r2_by_lbl[l2]["summary"]:
            approx(r2_by_lbl[l2]["summary"][k], r12_by_lbl[l12]["summary"][k], rtol=1e-12, msg=f"dup sum {l2}.{k}")

    n_inc_strict = n_inc_1e4 = n_non_peak_t0 = n_at_t36 = n_at_t35 = n_inc_unique = 0
    growing_all, growing_3d = [], []
    unique_keys = {}
    for fn, r in all_runs:
        rg0 = r["series"][0]["R_glob"]
        rgp = r["summary"]["R_glob_peak"]
        mx_all = series_max(r, gt0=False)
        mx_gt0 = series_max(r, gt0=True)
        pt_tp = min(r["series"], key=lambda p: abs(p["t"] - r["summary"]["t_peak"]))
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
            assert fn == "results_3.json.gz" and r["label"] == "single_L2"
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

    assert len(unique_keys) == summary["metrics"]["n_unique_configs"]
    assert n_inc_strict == summary["metrics"]["n_Rglob_max_gt_reported_strict"]
    assert n_inc_1e4 == summary["metrics"]["n_Rglob_max_gt_reported_1e4"]
    assert n_inc_unique == summary["metrics"]["n_Rglob_max_gt_reported_unique"]
    assert n_non_peak_t0 == summary["metrics"]["n_non_peak_t0_runs"]
    assert len(growing_all) == summary["metrics"]["n_growing_records"]
    assert n_at_t36 == summary["metrics"]["n_at_t_end_36"]
    assert n_at_t35 == summary["metrics"]["n_at_t_35"]

    bump = 0.01 if tamper == "perturbed_peak_rate" else 0.0
    approx(max(growing_all), checks_map["all_growing_R_glob_max_hi"] + bump, msg="all growing max"); checks_verified += 1
    approx(min(growing_all), checks_map["all_growing_R_glob_max_lo"], msg="all growing min"); checks_verified += 1
    approx(max(growing_3d), checks_map["3d_growing_R_glob_max_hi"], msg="3d growing max"); checks_verified += 1
    bg1_l16 = r2_by_lbl["single_L16"]
    approx(bg1_l16["summary"]["R_glob_peak"], checks_map["bg1_L16_reported_R_glob_at_Ract_peak"], msg="bg1_L16 rep"); checks_verified += 1
    approx(series_max(bg1_l16)["R_glob"], checks_map["bg1_L16_actual_R_glob_max"], msg="bg1_L16 max"); checks_verified += 1

    # 4. Rev-1 Bg=0 grid refinement sequence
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

    arch_r0 = {r["label"]: r for r in shards["results_0.json.gz"]["runs"]}
    approx(g2_map[(256, 128)], series_max(arch_r0["2d_ref"])["R_glob"], rtol=1e-8, msg="2d_256 match archive")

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
        assert mx["t"] < r["t_end"] - 1.0
        rat = mx["R_glob"] / g2_map[(r["grid"][0], r["grid"][1])]
        rbump = 0.05 if (tamper == "perturbed_grid_ratio" and idx == 4) else 0.0
        approx(rat, checks_map[chk] + rbump, rtol=1e-5, msg=chk); checks_verified += 1
        ratios.append(rat)
    steps = [abs(ratios[i + 1] - ratios[i]) for i in range(len(ratios) - 1)]
    assert all(steps[i + 1] < steps[i] for i in range(len(steps) - 1))

    # 5. Rev-1 mixing baseline signs and patchy L_tot=16 spread
    bg_runs = {r["label"]: r for r in bg_obj["runs"]}
    assert len(bg_runs) == summary["metrics"]["n_bg_baseline_runs"]
    for r in bg_runs.values():
        assert r["finite_ok"] is True

    def r_unpert_at(bg, t):
        key = f"unpert_bg_Bg{int(bg) if bg == int(bg) else bg}_256x128"
        return min(bg_runs[key]["series"], key=lambda p: abs(p["t"] - t))["R_glob"]

    ref2d = {r["Bg"]: series_max(r)["R_glob"] for _, r in all_runs if r["mode"] == "2d"}
    lz = 48.0
    for fn, r in all_runs:
        if r["mode"] == "2d":
            continue
        bg = r["Bg"]
        f = (r["ell_x"] * r["n_patches"]) / lz
        mx = series_max(r)
        exc_u = (mx["R_glob"] - (f * ref2d[bg] + (1.0 - f) * r_unpert_at(bg, mx["t"]))) / ref2d[bg]
        if tamper == "perturbed_rmix_excess" and fn == "results_0.json.gz" and r["label"] == "single_L32":
            exc_u += 0.1
        if bg == 0:
            assert exc_u < 0.0, f"Expected Bg=0 deficit at {fn}:{r['label']}"
        elif r["ell_x"] * r["n_patches"] >= 4.0:
            assert exc_u > 0.0, f"Expected Bg>0 excess at {fn}:{r['label']}"

    patchy_l16, m3_val = [], None
    for r in shards["results_12.json.gz"]["runs"]:
        if r["mode"] == "2d":
            continue
        l_nom = r["ell_x"] * r["n_patches"]
        v = series_max(r)["R_glob"]
        if abs(l_nom - 16.0) < 1e-9:
            patchy_l16.append(v)
        elif abs(l_nom - 18.0) < 1e-9:
            m3_val = v
    assert len(patchy_l16) == 8
    approx(min(patchy_l16), checks_map["patchy_L16_R_glob_max_min"], msg="patchy min"); checks_verified += 1
    approx(max(patchy_l16), checks_map["patchy_L16_R_glob_max_max"], msg="patchy max"); checks_verified += 1
    approx(m3_val, checks_map["patchy_M3_L18_R_glob_max"], msg="patchy M3 L18"); checks_verified += 1
    assert (max(patchy_l16) - min(patchy_l16)) / min(patchy_l16) < 0.02

    zs = [(k - 0.5) * (lz / 160.0) - 0.5 * lz for k in range(1, 161)]
    for r in shards["results_12.json.gz"]["runs"]:
        if r["mode"] == "2d":
            continue
        fz_avg = sum(xline_env(z, r["mode"], r["ell_x"], r["n_patches"], r["gap_z"]) for z in zs) / len(zs)
        assert abs(fz_avg * lz - r["ell_x"] * r["n_patches"]) < 0.25

    # 6. Rev-2 magnetic-flux (-dPhi/dt) verification across all 83 runs
    fx_sw = fx_sw_obj["runs"]
    fx_ex = fx_ex_obj["runs"]
    assert len(fx_sw) == summary["metrics"]["n_flux_sweep_unique"]
    assert len(fx_ex) == summary["metrics"]["n_flux_extra_runs"]
    fx_all = fx_sw + fx_ex
    assert len(fx_all) == summary["metrics"]["n_flux_total_runs"]
    fx_map = {r["archive_key"]: r for r in fx_all}

    # Apply direct Phi_abs tamper if requested (proves -dPhi/dt is recomputed from Phi_abs)
    if tamper == "perturbed_flux_phi":
        r_t = json.loads(json.dumps(fx_map["ref_2d_Bg0_256x128"]))
        for p in r_t["series"]:
            if abs(p["t"] - 19.0) < 0.2:
                p["Phi_abs"] += 0.25
        fx_map["ref_2d_Bg0_256x128"] = r_t

    # Exact rev-1 trajectory identity (63 matched runs) + Phi symmetry + wall check
    arch_by_sh = {fn: {r["label"]: r for r in shards[fn]["runs"]} for fn in summary["shard_files"]}
    matched = 0
    for r in fx_all:
        assert r["finite_ok"] is True
        nm = r["archive_key"]
        for p in r["series"]:
            if tamper != "perturbed_flux_phi" or nm != "ref_2d_Bg0_256x128":
                assert abs(p["Phi_abs"] - p["Phi_up"]) < 1e-8
                assert abs(p["Phi_abs"] - p["Phi_lo"]) < 1e-8
                assert abs(p["Phi_abs"] - p["Phi_abs_up"]) < 1e-8
                assert abs(p["Phi_abs"] - p["Phi_abs_ic"]) < 1e-8
            assert abs(p["Ez_res_wall"]) < 1e-3
        ar = None
        if nm.startswith("2d_ref_Bg"):
            sh = {"0": "results_0.json.gz", "0.5": "results_1.json.gz", "1": "results_2.json.gz", "2": "results_3.json.gz"}[nm[9:]]
            ar = arch_by_sh[sh]["2d_ref"]
        elif nm.startswith("s0_"): ar = arch_by_sh["results_0.json.gz"][nm[3:]]
        elif nm.startswith("s1_"): ar = arch_by_sh["results_1.json.gz"][nm[3:]]
        elif nm.startswith("s2_"): ar = arch_by_sh["results_2.json.gz"][nm[3:]]
        elif nm.startswith("s3_"): ar = arch_by_sh["results_3.json.gz"][nm[3:]]
        elif nm.startswith("s12_"): ar = arch_by_sh["results_12.json.gz"][nm[4:]]
        elif nm.startswith("ref_"): ar = ref_runs.get(r["label"])
        elif nm.startswith("bg_"): ar = bg_runs.get(r["label"])
        if ar is not None:
            assert r["steps"] == ar["steps"] and len(r["series"]) == len(ar["series"])
            for a, b in zip(r["series"], ar["series"]):
                approx(a["R_glob"], b["R_glob"], rtol=1e-6, atol=1e-7, msg=f"rev1 match {nm}")
            matched += 1
    assert matched == summary["metrics"]["n_flux_matched_rev1"]

    # Reviewer benchmarks (2D Bg=0 t=19)
    p256_19 = min(dphi_series(fx_map["ref_2d_Bg0_256x128"]), key=lambda x: abs(x[0] - 19.0))
    p128_19 = min(dphi_series(fx_map["ref_2d_Bg0_128x64"]), key=lambda x: abs(x[0] - 19.0))
    approx(p256_19[1], checks_map["bench_2d_bg0_256x128_t19_dphi"], rtol=1e-5, msg="bench 256 t19"); checks_verified += 1
    approx(p128_19[1], checks_map["bench_2d_bg0_128x64_t19_dphi"], rtol=1e-5, msg="bench 128 t19"); checks_verified += 1

    # Headline -dPhi/dt ranges across all 44 unique sweep runs
    sw_vals = []
    sw_3d_vals = []
    n_f36 = n_f35 = 0
    for r in fx_sw:
        t_pk, v_pk, _ = flux_max(r)
        sw_vals.append(v_pk)
        if r["mode"] != "2d":
            sw_3d_vals.append(v_pk)
        if t_pk >= 35.99:
            n_f36 += 1
        elif t_pk >= 34.99:
            n_f35 += 1
    assert n_f36 == summary["metrics"]["n_flux_at_t_end_36"]
    assert n_f35 == summary["metrics"]["n_flux_at_t_35"]
    approx(max(sw_vals), checks_map["flux_all_max"], rtol=1e-5, msg="flux all max"); checks_verified += 1
    approx(min(sw_vals), checks_map["flux_all_min"], rtol=1e-5, msg="flux all min"); checks_verified += 1
    approx(max(sw_3d_vals), checks_map["flux_3d_max"], rtol=1e-5, msg="flux 3d max"); checks_verified += 1
    approx(flux_max(fx_map["ref_2d_Bg0_384x192"])[1], checks_map["flux_2d_bg0_384x192_max"], rtol=1e-5, msg="flux 2d 384"); checks_verified += 1

    # Bg=0 L=32 matched t=19 (5 grids) and full t<=36 (320x160x200)
    for k2, k3, chk in [
        ("ref_2d_Bg0_128x64", "ref_3d_Bg0_L32_128x64x80", "flux_bg0_L32_t19_128_ratio"),
        ("ref_2d_Bg0_192x96", "ref_3d_Bg0_L32_192x96x120", "flux_bg0_L32_t19_192_ratio"),
        ("ref_2d_Bg0_256x128", "s0_single_L32", "flux_bg0_L32_t19_256_ratio"),
        ("ref_2d_Bg0_320x160", "ref_3d_Bg0_L32_320x160x200_t36", "flux_bg0_L32_t19_320_ratio"),
        ("ref_2d_Bg0_384x192", "ref_3d_Bg0_L32_384x192x160", "flux_bg0_L32_t19_384_ratio"),
    ]:
        r_t19 = flux_max(fx_map[k3], t_lo=15.0, t_hi=22.0)[1] / flux_max(fx_map[k2], t_lo=15.0, t_hi=22.0)[1]
        approx(r_t19, checks_map[chk], rtol=1e-5, msg=chk); checks_verified += 1
    r_all_320 = flux_max(fx_map["ref_3d_Bg0_L32_320x160x200_t36"])[1] / flux_max(fx_map["ref_2d_Bg0_320x160"])[1]
    approx(r_all_320, checks_map["flux_bg0_L32_all_320_ratio"], rtol=1e-5, msg="flux_bg0_L32_all_320_ratio"); checks_verified += 1

    # Bg=1 L=16 and M4_s4_g6 non-converged ratios + bg_only Bg=1 384x192
    for k2, k3, chk in [
        ("ref_2d_Bg1_128x64", "ref_3d_Bg1_L16_128x64x80", "flux_bg1_L16_128_ratio"),
        ("ref_2d_Bg1_192x96", "ref_3d_Bg1_L16_192x96x120", "flux_bg1_L16_192_ratio"),
        ("2d_ref_Bg1", "s2_single_L16", "flux_bg1_L16_256_ratio"),
        ("ref_2d_Bg1_320x160", "ref_3d_Bg1_L16_320x160x200", "flux_bg1_L16_320_ratio"),
        ("2d_ref_Bg1", "s12_patch_M4_s4_g6", "flux_bg1_M4s4g6_256_ratio"),
        ("ref_2d_Bg1_320x160", "ref_3d_Bg1_M4s4g6_320x160x200", "flux_bg1_M4s4g6_320_ratio"),
    ]:
        rf = flux_max(fx_map[k3])[1] / flux_max(fx_map[k2])[1]
        if tamper == "perturbed_flux_ratio" and chk == "flux_bg1_L16_320_ratio":
            rf += 0.05
        approx(rf, checks_map[chk], rtol=1e-5, msg=chk); checks_verified += 1

    approx(flux_max(fx_map["ref_bg_only_Bg1_384x192"], gt0=True)[1], checks_map["flux_bg_only_bg1_384_max"], rtol=1e-5, msg="bg_only 384"); checks_verified += 1

    # Flux R_mix sign checks across all 40 unique 3D configs
    f2d_ref = {bg: flux_max(fx_map[f"2d_ref_Bg{bg}"])[1] for bg in ["0", "0.5", "1", "2"]}
    def f_unpert_at(bg_s, t):
        return min(dphi_series(fx_map[f"bg_unpert_Bg{bg_s}"]), key=lambda x: abs(x[0] - t))[1]
    for r in fx_sw:
        if r["mode"] == "2d":
            continue
        bg_s = "0.5" if abs(r["Bg"] - 0.5) < 1e-9 else str(int(round(r["Bg"])))
        t_pk, v_pk, _ = flux_max(r)
        frac = (r["ell_x"] * r["n_patches"]) / lz
        rmix = frac * f2d_ref[bg_s] + (1.0 - frac) * f_unpert_at(bg_s, t_pk)
        exc = (v_pk - rmix) / f2d_ref[bg_s]
        if bg_s == "0":
            assert exc < 0.0, f"Expected Bg=0 flux deficit at {r['archive_key']}: {exc}"
        else:
            assert exc > 0.0, f"Expected Bg>0 flux excess at {r['archive_key']}: {exc}"

    # Flux patchy fixed-L_tot=16 spread (> 20%) and M=3 L_tot=18
    f_patch16 = [
        flux_max(fx_map[k])[1]
        for k in [
            "s2_single_L16", "s12_patch_M2_s8_g2", "s12_patch_M2_s8_g4", "s12_patch_M2_s8_g8",
            "s12_patch_M2_s8_g12", "s12_patch_M4_s4_g2", "s12_patch_M4_s4_g4", "s12_patch_M4_s4_g6",
        ]
    ]
    approx(min(f_patch16), checks_map["flux_patchy_L16_min"], rtol=1e-5, msg="flux patchy min"); checks_verified += 1
    approx(max(f_patch16), checks_map["flux_patchy_L16_max"], rtol=1e-5, msg="flux patchy max"); checks_verified += 1
    approx(flux_max(fx_map["s12_patch_M3_s6_g4"])[1], checks_map["flux_patchy_M3_L18"], rtol=1e-5, msg="flux patchy M3"); checks_verified += 1
    assert (max(f_patch16) - min(f_patch16)) / min(f_patch16) > 0.20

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
        "perturbed_flux_phi",
        "perturbed_flux_ratio",
    ):
        try:
            verify_once(data_dir, manifest, summary, tamper=tm)
            raise RuntimeError(f"Tamper {tm} unexpectedly passed")
        except AssertionError:
            tampers[tm] = "REJECTED"
    print(f"{summary['problem_id']} PHYSICS VERIFICATION (REV-2): PASS")
    print(f"shards={ns} extra_archives={len(summary['extra_files'])} physics_checks_verified={nc} manifest_files={nf}")
    print(f"rev1_records={summary['metrics']['n_run_records']} unique={summary['metrics']['n_unique_configs']} inc_strict={summary['metrics']['n_Rglob_max_gt_reported_strict']} non_peak_t0={summary['metrics']['n_non_peak_t0_runs']}")
    print(f"rev2_flux_runs={summary['metrics']['n_flux_total_runs']} flux_matched_rev1={summary['metrics']['n_flux_matched_rev1']} flux_at_t36={summary['metrics']['n_flux_at_t_end_36']} flux_at_t35={summary['metrics']['n_flux_at_t_35']}")
    print(f"tamper_tests={tampers}")


if __name__ == "__main__":
    main()
