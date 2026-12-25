#!/usr/bin/env python3
"""Pure-stdlib independent verifier for PC-1548 (Edwards-Anderson overlap exponents & PT fix)."""

import copy
import gzip
import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")


def load_json(path):
    if path.endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8") as f:
            return json.load(f)
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def check_finite(obj, path="root"):
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_finite(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            check_finite(v, f"{path}[{i}]")


def interp(xs, ys, x):
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]:
            w = (x - xs[i]) / (xs[i + 1] - xs[i])
            return ys[i] * (1.0 - w) + ys[i + 1] * w
    return None


def find_crossing(r1, r2, tmin, tmax, n=2000):
    xs1, ys1 = r1["temps"], r1["T_profile"]["binder_g"]
    xs2, ys2 = r2["temps"], r2["T_profile"]["binder_g"]
    prev = None
    crossings = []
    for k in range(n + 1):
        T = tmin + (tmax - tmin) * k / n
        y1 = interp(xs1, ys1, T)
        y2 = interp(xs2, ys2, T)
        if y1 is None or y2 is None:
            continue
        diff = y2 - y1
        if prev is not None and prev[1] * diff <= 0.0:
            T0, d0 = prev
            Tc = T0 + (T - T0) * (-d0) / (diff - d0) if diff != d0 else T
            gc = interp(xs1, ys1, Tc)
            crossings.append((Tc, gc))
        prev = (T, diff)
    return crossings


def get_run(data, D, L):
    matches = [r for r in data["runs"] if r["D"] == D and r["L"] == L]
    if len(matches) != 1:
        raise ValueError(f"Expected exactly 1 run for D={D}, L={L}, got {len(matches)}")
    return matches[0]


def validate_fixed_dataset(data):
    check_finite(data, "results_fixed")
    if data.get("problem") != "PC-001548":
        raise ValueError("Unexpected problem id")
    if len(data["runs"]) != 7:
        raise ValueError(f"Expected 7 runs, got {len(data['runs'])}")

    gs_bounds = {3: -1.7863 - 0.002, 4: -2.095 - 0.005}
    equil_status = {}

    for r in data["runs"]:
        D, L = r["D"], r["L"]
        temps = r["temps"]
        prof = r["T_profile"]
        pE, pq2, pq4, pql, pg = (
            prof["mean_E"],
            prof["mean_q2"],
            prof["mean_q4"],
            prof["mean_q_link"],
            prof["binder_g"],
        )
        # 1. Strict temperature ordering
        for i in range(len(temps) - 1):
            if not (temps[i + 1] > temps[i]):
                raise ValueError(f"D={D} L={L}: temperatures not strictly increasing at {i}")
        # 2. Strictly positive specific heat across all adjacent T pairs
        for i in range(len(pE) - 1):
            if not (pE[i + 1] > pE[i]):
                raise ValueError(f"D={D} L={L}: negative specific heat at idx {i}: {pE[i]} -> {pE[i+1]}")
        # 3. Ground-state & energy bounds
        for i, e in enumerate(pE):
            if not (gs_bounds[D] < e <= D):
                raise ValueError(f"D={D} L={L}: energy out of physical range at {i}: {e}")
        # 4. Monotonic order parameters from T_min to T_max
        if not (pq2[-1] < pq2[0] and pql[-1] < pql[0] and pg[-1] < pg[0]):
            raise ValueError(f"D={D} L={L}: order parameters fail global decrease with T")
        # 5. Moments and Binder formula
        for i in range(len(temps)):
            q2, q4, g = pq2[i], pq4[i], pg[i]
            if not (0.0 <= q2 <= 1.0):
                raise ValueError(f"D={D} L={L}: q2 out of [0,1]: {q2}")
            if not (q2 * q2 - 1e-12 <= q4 <= q2 + 1e-12):
                raise ValueError(f"D={D} L={L}: Cauchy-Schwarz violated at T idx {i}: q2={q2}, q4={q4}")
            if q2 > 1e-12:
                g_exp = 0.5 * (3.0 - q4 / (q2 * q2))
                if abs(g - g_exp) > 1e-5:
                    raise ValueError(f"D={D} L={L}: binder mismatch at {i}: {g} vs {g_exp}")
        # 6. PT swap health and round trips
        for name in ("swap_acc_A", "swap_acc_B"):
            for i, acc in enumerate(r[name]):
                if not (0.35 < acc < 0.85):
                    raise ValueError(f"D={D} L={L}: unhealthy {name}[{i}]={acc}")
        if r["mean_round_trips_per_sample_AB"] <= 40.0:
            raise ValueError(f"D={D} L={L}: low PT round trips {r['mean_round_trips_per_sample_AB']}")

        # 7. Target temperature checks & algebraic identities
        t0, t1 = r["targets"][0], r["targets"][1]
        if not (t1["mean_E_per_spin"] > t0["mean_E_per_spin"]):
            raise ValueError(f"D={D} L={L}: target E not increasing with T")
        if not (t1["mean_q2"] < t0["mean_q2"]):
            raise ValueError(f"D={D} L={L}: target q2 not decreasing with T")

        for ti, t in enumerate(r["targets"]):
            if abs(sum(t["hist_abs_q"]) - 1.0) > 1e-8:
                raise ValueError(f"D={D} L={L} t{ti}: hist_abs_q does not sum to 1")
            tot = t["total_measurements"]
            if sum(b["meas_count"] for b in t["q_bins"]) != tot:
                raise ValueError(f"D={D} L={L} t{ti}: coarse bin count mismatch")
            if sum(b["meas_count"] for b in t["q_bins_fine"]) != tot:
                raise ValueError(f"D={D} L={L} t{ti}: fine bin count mismatch")
            if abs(t["uncond_conn"][0] - (1.0 - t["mean_q2"])) > 1e-7:
                raise ValueError(f"D={D} L={L} t{ti}: uncond_conn[0] != 1 - mean_q2")
            if abs((t["uncond_conn"][1] + t["mean_q2"]) - t["mean_q_link"]) > 1e-7:
                raise ValueError(f"D={D} L={L} t{ti}: C(1) != mean_q_link")
            # Fine q=0 bin strictly positive & monotonically decreasing with r
            f0 = t["q_bins_fine"][0]["pooled_conn"]
            for k in range(1, len(f0) - 1):
                if not (f0[k] > 0.0 and f0[k + 1] > 0.0 and f0[k] > f0[k + 1]):
                    raise ValueError(f"D={D} L={L} t{ti}: G(r|q~0) not positive decreasing at r={k}: {f0}")

        # 8. Equilibration-window audit
        ws = t0["equil_windows"]
        dz_q14 = abs(ws[4]["mean_q2"] - ws[1]["mean_q2"]) / t0["err_q2"]
        dz_q24 = abs(ws[4]["mean_q2"] - ws[2]["mean_q2"]) / t0["err_q2"]
        if (D, L) in ((3, 8), (3, 10), (4, 4), (4, 6), (4, 8)):
            if dz_q14 >= 1.0:
                raise ValueError(f"D={D} L={L}: unexpected equilibration drift Q4-Q1 = {dz_q14:.2f} sigma")
            equil_status[(D, L)] = ("EQUILIBRATED", dz_q14, dz_q24)
        elif (D, L) == (3, 12):
            if dz_q24 >= 1.5:
                raise ValueError(f"D={D} L={L}: unexpected Q4-Q2 drift = {dz_q24:.2f} sigma")
            equil_status[(D, L)] = ("NEAR_EQUIL_Q2_Q4", dz_q14, dz_q24)
        elif (D, L) == (3, 16):
            if dz_q14 <= 10.0:
                raise ValueError(f"D={D} L={L}: expected segregated under-equilibrated drift > 10 sigma")
            equil_status[(D, L)] = ("SEGREGATED_UNDER_EQUIL", dz_q14, dz_q24)

    # 9. Fixed-aspect-ratio decay check at q in [0, 0.05) across equilibrated sizes
    def g_half(D, L):
        return get_run(data, D, L)["targets"][0]["q_bins_fine"][0]["pooled_conn"][L // 2]

    if not (g_half(3, 8) > g_half(3, 10) > g_half(3, 12) > 0.0):
        raise ValueError("3D G(L/2 | q~0) fails strict decrease across L=8,10,12")
    if not (g_half(4, 4) > g_half(4, 6) > g_half(4, 8) > 0.0):
        raise ValueError("4D G(L/2 | q~0) fails strict decrease across L=4,6,8")

    # 10. Finite-size periodic-BC sum rule signature: G(L/2 | q~q_EA) < 0 in 3D L=8,10,12
    for L in (8, 10, 12):
        r = get_run(data, 3, L)
        pk = r["targets"][0]["q_EA_peak_est"]
        bc = min(r["targets"][0]["q_bins"], key=lambda b: abs(0.5 * (b["q_lo"] + b["q_hi"]) - pk))
        if not (bc["pooled_conn"][L // 2] < 0.0):
            raise ValueError(f"3D L={L}: expected negative sum-rule tail at r=L/2 near q_EA")

    # 11. Binder crossing sanity
    c3 = find_crossing(get_run(data, 3, 10), get_run(data, 3, 12), 0.95, 1.40)
    if not any(1.02 <= tc <= 1.16 for tc, _ in c3):
        raise ValueError(f"3D L=10,12 Binder crossing outside [1.02, 1.16]: {c3}")
    c4 = find_crossing(get_run(data, 4, 6), get_run(data, 4, 8), 1.80, 2.25)
    if not any(1.98 <= tc <= 2.08 for tc, _ in c4):
        raise ValueError(f"4D L=6,8 Binder crossing outside [1.98, 2.08]: {c4}")

    return equil_status, c3, c4


def fss_pair(data, D, L1, L2, ti, bin_key, bidx, r1, r2):
    rr1, rr2 = get_run(data, D, L1), get_run(data, D, L2)
    b1 = rr1["targets"][ti][bin_key][bidx]
    b2 = rr2["targets"][ti][bin_key][bidx]
    g1, e1 = b1["pooled_conn"][r1], b1["jk_err"][r1]
    g2, e2 = b2["pooled_conn"][r2], b2["jk_err"][r2]
    dl = math.log(L2 / L1)
    th = -math.log(g2 / g1) / dl
    eth = math.hypot(e1 / g1, e2 / g2) / dl
    return th, eth


def diff_pair(data, D, L1, L2, ti, bin_key="q_bins_fine", bidx=0):
    rr1, rr2 = get_run(data, D, L1), get_run(data, D, L2)
    b1 = rr1["targets"][ti][bin_key][bidx]
    b2 = rr2["targets"][ti][bin_key][bidx]
    d1 = b1["pooled_conn"][L1 // 4] - b1["pooled_conn"][L1 // 2]
    d2 = b2["pooled_conn"][L2 // 4] - b2["pooled_conn"][L2 // 2]
    e1_q = math.hypot(b1["jk_err"][L1 // 4], b1["jk_err"][L1 // 2])
    e2_q = math.hypot(b2["jk_err"][L2 // 4], b2["jk_err"][L2 // 2])
    e1_m = b1["jk_err"][L1 // 4] + b1["jk_err"][L1 // 2]
    e2_m = b2["jk_err"][L2 // 4] + b2["jk_err"][L2 // 2]
    dl = math.log(L2 / L1)
    th = -math.log(d2 / d1) / dl
    eth_q = math.hypot(e1_q / d1, e2_q / d2) / dl
    eth_m = math.hypot(e1_m / d1, e2_m / d2) / dl
    return th, eth_q, eth_m, d1, d2


def main():
    # 1. Data manifest SHA-256 verification
    dm = load_json(os.path.join(DATA, "manifest.json"))
    for fn, meta in sorted(dm["files"].items()):
        p = os.path.join(DATA, fn)
        raw = open(p, "rb").read()
        sha = hashlib.sha256(raw).hexdigest()
        if len(raw) != meta["bytes"] or sha != meta["sha256"]:
            raise ValueError(f"data/manifest mismatch for {fn}")
    print(f"DATA_MANIFEST_OK files={len(dm['files'])}")

    # 2. Verify archived source bug signature & fix
    with gzip.open(os.path.join(DATA, "solve.cpp.gz"), "rt", encoding="utf-8") as f:
        src_orig = f.read()
    with gzip.open(os.path.join(DATA, "solve_fixed.cpp.gz"), "rt", encoding="utf-8") as f:
        src_fixed = f.read()
    if src_orig.count("if (delta <= 0.0 || rng.uniform() < std::exp(-delta))") != 2:
        raise ValueError("Original inverted PT swap signature not found twice in solve.cpp.gz")
    if "if (delta >= 0.0 || rng.uniform() < std::exp(delta))" not in src_fixed:
        raise ValueError("Fixed PT swap criterion missing from solve_fixed.cpp.gz")
    print("SOURCE_PATCH_SIGNATURE_OK orig_inverted=2 fixed_exact=1")

    # 3. Verify original 8-shard forensic audit
    orig = load_json(os.path.join(DATA, "orig_audit_summary.json"))
    check_finite(orig, "orig_audit_summary")
    assert orig["n_shards"] == 8 and orig["nonfinite_floats"] == 0
    neg_cv = [(r["D"], r["L"]) for r in orig["runs"] if not r["dE_dT_positive"]]
    pos_dq2 = [(r["D"], r["L"]) for r in orig["runs"] if not r["dq2_dT_negative"]]
    assert neg_cv == [(3, 8), (3, 10)], f"Unexpected neg_cv: {neg_cv}"
    assert (3, 8) in pos_dq2 and (3, 10) in pos_dq2 and (3, 12) in pos_dq2 and (3, 16) in pos_dq2
    assert all(r["swap_acc_A_min"] > 0.80 for r in orig["runs"])
    print(f"ORIG_AUDIT_OK shards=8 nonfinite=0 neg_cv={neg_cv} inverted_dq2_count={len(pos_dq2)}")

    # 4. Verify exact enumeration validation
    ex = load_json(os.path.join(DATA, "exact_validation.json"))
    check_finite(ex, "exact_validation")
    t1 = ex["test_d2l4_exact_enumeration"]
    assert t1["orig_max_abs_diff_E"] > 0.25 and t1["orig_max_abs_diff_q2"] > 0.45
    assert t1["fixed_max_abs_diff_E"] < 0.002 and t1["fixed_max_abs_diff_q2"] < 0.005
    t2 = ex["test_d2l4_msc_64sample_exact_enumeration"]
    assert t2["max_abs_diff_E"] < 0.001
    print(
        f"EXACT_ENUM_OK orig_max_dE={t1['orig_max_abs_diff_E']:.5f} orig_max_dq2={t1['orig_max_abs_diff_q2']:.5f} "
        f"fixed_max_dE={t1['fixed_max_abs_diff_E']:.5f} fixed_max_dq2={t1['fixed_max_abs_diff_q2']:.5f} "
        f"msc64_max_dE={t2['max_abs_diff_E']:.5f}"
    )

    # 5. Validate full fixed production dataset
    fixed = load_json(os.path.join(DATA, "results_fixed.json.gz"))
    equil_status, c3, c4 = validate_fixed_dataset(fixed)
    print("FIXED_PHYSICS_OK runs=7 nonfinite=0 dE_neg_pairs=0")
    for (D, L), (st, dz14, dz24) in sorted(equil_status.items()):
        print(f"EQUIL D={D} L={L:2d} status={st} drift_Q4_Q1={dz14:.2f}sigma drift_Q4_Q2={dz24:.2f}sigma")

    # 6. Dynamic effective-exponent, Eq. (54) difference-estimator & Binder cross-check against summary.json
    th3_q4, eth3_q4 = fss_pair(fixed, 3, 8, 12, 0, "q_bins_fine", 0, 2, 3)
    th3_h810, eth3_h810 = fss_pair(fixed, 3, 8, 10, 0, "q_bins_fine", 0, 4, 5)
    th3_h812, eth3_h812 = fss_pair(fixed, 3, 8, 12, 0, "q_bins_fine", 0, 4, 6)
    th3_h1012, eth3_h1012 = fss_pair(fixed, 3, 10, 12, 0, "q_bins_fine", 0, 5, 6)
    th4_q4, eth4_q4 = fss_pair(fixed, 4, 4, 8, 0, "q_bins_fine", 0, 1, 2)
    th4_h46, eth4_h46 = fss_pair(fixed, 4, 4, 6, 0, "q_bins_fine", 0, 2, 3)
    th4_h48, eth4_h48 = fss_pair(fixed, 4, 4, 8, 0, "q_bins_fine", 0, 2, 4)
    th4_h68, eth4_h68 = fss_pair(fixed, 4, 6, 8, 0, "q_bins_fine", 0, 3, 4)
    d3_t0 = diff_pair(fixed, 3, 8, 12, 0)
    d3_t1 = diff_pair(fixed, 3, 8, 12, 1)
    d4_t0 = diff_pair(fixed, 4, 4, 8, 0)
    d4_t1 = diff_pair(fixed, 4, 4, 8, 1)
    c3_last = c3[-1]
    c4_last = c4[-1]
    print(f"BINDER_3D_L10_L12 T_cross={c3_last[0]:.4f} g_cross={c3_last[1]:.4f}")
    print(f"BINDER_4D_L6_L8 T_cross={c4_last[0]:.4f} g_cross={c4_last[1]:.4f}")
    print(f"FSS_EFF_3D_q0(stat) r=L/4(8->12)={th3_q4:.4f}+/-{eth3_q4:.4f} r=L/2(8->10)={th3_h810:.4f}+/-{eth3_h810:.4f} r=L/2(8->12)={th3_h812:.4f}+/-{eth3_h812:.4f} r=L/2(10->12)={th3_h1012:.4f}+/-{eth3_h1012:.4f}")
    print(f"FSS_EFF_4D_q0(stat) r=L/4(4->8,r1=1)={th4_q4:.4f}+/-{eth4_q4:.4f} r=L/2(4->6)={th4_h46:.4f}+/-{eth4_h46:.4f} r=L/2(4->8)={th4_h48:.4f}+/-{eth4_h48:.4f} r=L/2(6->8)={th4_h68:.4f}+/-{eth4_h68:.4f}")
    print(f"DIFF_EQ54_3D_8_12(stat) T0={d3_t0[0]:.4f}+/-{d3_t0[1]:.4f}[max={d3_t0[2]:.4f}] T1={d3_t1[0]:.4f}+/-{d3_t1[1]:.4f}[max={d3_t1[2]:.4f}]")
    print(f"DIFF_EQ54_4D_4_8(stat) T0={d4_t0[0]:.4f}+/-{d4_t0[1]:.4f}[max={d4_t0[2]:.4f}] T1={d4_t1[0]:.4f}+/-{d4_t1[1]:.4f}[max={d4_t1[2]:.4f}]")

    summary = load_json(os.path.join(HERE, "summary.json"))
    assert abs(summary["binder_crossings"]["3D_L10_L12"]["T_cross"] - c3_last[0]) < 1e-3
    assert abs(summary["binder_crossings"]["4D_L6_L8"]["T_cross"] - c4_last[0]) < 1e-3
    assert abs(summary["theta_fss_q0_0p05"]["3D_L8_L12_r_L4"]["theta"] - th3_q4) < 1e-3
    assert abs(summary["theta_fss_q0_0p05"]["4D_L4_L8_r_L4"]["theta"] - th4_q4) < 1e-3
    assert abs(summary["theta_fss_q0_0p05"]["4D_L4_L8_r_L2"]["theta"] - th4_h48) < 1e-3
    assert abs(summary["theta_fss_q0_0p05"]["4D_L6_L8_r_L2"]["theta"] - th4_h68) < 1e-3
    for key, vals in (
        ("3D_L8_L12_T0", d3_t0),
        ("3D_L8_L12_T1", d3_t1),
        ("4D_L4_L8_T0", d4_t0),
        ("4D_L4_L8_T1", d4_t1),
    ):
        rec = summary["theta_diff_eq54_q0_0p05"][key]
        assert abs(rec["theta"] - vals[0]) < 1e-4, f"{key} theta mismatch"
        assert abs(rec["err_quad"] - vals[1]) < 1e-4, f"{key} err_quad mismatch"
        assert abs(rec["err_max_bound"] - vals[2]) < 1e-4, f"{key} err_max_bound mismatch"
        assert abs(rec["D1"] - vals[3]) < 1e-5, f"{key} D1 mismatch"
        assert abs(rec["D2"] - vals[4]) < 1e-5, f"{key} D2 mismatch"
    print("SUMMARY_CROSSCHECK_OK")

    # 7. Fail-closed tamper tests perturbing real observables
    def run_tamper(name, mutate):
        cand = copy.deepcopy(fixed)
        mutate(cand)
        try:
            validate_fixed_dataset(cand)
        except ValueError as exc:
            print(f"TAMPER_CAUGHT {name}: {exc}")
            return
        raise RuntimeError(f"TAMPER_MISSED {name}")

    run_tamper("T1_negative_specific_heat", lambda d: d["runs"][0]["T_profile"]["mean_E"].__setitem__(1, d["runs"][0]["T_profile"]["mean_E"][0] - 0.01))
    run_tamper("T2_ground_state_bound", lambda d: d["runs"][2]["T_profile"]["mean_E"].__setitem__(0, -1.82))
    run_tamper("T3_link_overlap_identity", lambda d: d["runs"][1]["targets"][0]["uncond_conn"].__setitem__(1, d["runs"][1]["targets"][0]["uncond_conn"][1] + 0.02))
    run_tamper("T4_binder_cauchy_schwarz", lambda d: d["runs"][5]["T_profile"]["mean_q4"].__setitem__(0, d["runs"][5]["T_profile"]["mean_q2"][0] ** 2 - 0.01))
    run_tamper("T5_pt_swap_inverted", lambda d: d["runs"][6]["swap_acc_A"].__setitem__(0, 0.96))
    run_tamper("T6_equil_drift_hidden", lambda d: d["runs"][0]["targets"][0]["equil_windows"][4].__setitem__("mean_q2", d["runs"][0]["targets"][0]["equil_windows"][1]["mean_q2"] + 0.05))
    run_tamper("T7_g_q0_tree_level_sign_flip", lambda d: d["runs"][2]["targets"][0]["q_bins_fine"][0]["pooled_conn"].__setitem__(6, 0.05))

    print("ALL_CHECKS_PASSED tamper_caught=7/7")


if __name__ == "__main__":
    main()
