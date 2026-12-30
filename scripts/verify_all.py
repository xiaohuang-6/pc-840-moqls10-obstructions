"""
Independent verifier & 39-case adversarial tamper test suite for PC-840.

Validates:
  1. Manifest SHA-256 integrity for all tracked scripts, proofs, C++ source, and JSON outputs
  2. Every single exact Fraction LP dual certificate in results_t2.json and results_t3.json
     by independently rebuilding the LP matrices and calling verify_exact_lp_dual()
  3. Python/Arb vs. ISO C++17 numerical cross-checks across all MOQLS ensembles & block scans
  4. Dynamic literature_audit.json verification (zero hardcoded booleans)
  5. 39 distinct adversarial tamper tests (including literal exit 2 for -O and PYTHONOPTIMIZE=1).
"""
from __future__ import annotations

import copy
import json
import os
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path
from typing import Any, Callable

from common import (
    DATA_DIR,
    REPO_ROOT,
    enforce_no_optimize,
    parse_frac,
    sha256_file,
    verify_exact_lp_dual,
)
from prove_theorem_2 import build_unaligned_lp
from prove_theorem_3 import build_aligned_octant_lp

enforce_no_optimize()


def load_json(name: str) -> Any:
    return json.loads((DATA_DIR / name).read_text(encoding="utf-8"))


def check_manifest(manifest: dict[str, Any], root: Path = REPO_ROOT) -> None:
    assert manifest["problem"] == "PC-840"
    assert manifest["file_count"] == len(manifest["files"]) and manifest["file_count"] >= 20
    for rel, meta in manifest["files"].items():
        p = root / rel
        assert p.is_file(), f"Missing file in manifest: {rel}"
        assert p.stat().st_size == meta["size_bytes"], f"Size mismatch: {rel}"
        assert sha256_file(p) == meta["sha256"], f"SHA-256 mismatch: {rel}"


def check_t1(t1: dict[str, Any]) -> None:
    sym = t1["symbolic_results"]["n10_t3"]
    assert sym["row_support_sum_max"] == 9
    assert sym["cell_degree_sum_max"] == 81
    assert sym["edge_sum_max"] == 8100
    assert parse_frac(sym["row_overlap_floor_general"]) == Fraction(1, 3)
    assert parse_frac(sym["row_overlap_floor_1_classical"]) == Fraction(1, 4)
    assert parse_frac(sym["row_overlap_floor_2_classical_2rqls10"]) == Fraction(1, 7)
    assert sym["sum_Tr_M2_floor"] == 1200
    assert parse_frac(sym["avg_Tr_M2_floor"]) == Fraction(400)
    assert parse_frac(sym["welch_single_square_floor"]) == Fraction(2000, 11)
    assert parse_frac(sym["avg_to_welch_ratio"]) == Fraction(11, 5)
    assert parse_frac(sym["two_classical_plus_one_quantum_Tr_M3_2_floor"]) == Fraction(1600, 7)
    assert parse_frac(sym["two_max_card_plus_one_Tr_M3_2_floor"]) == Fraction(280)
    assert parse_frac(sym["two_le1800_edge_plus_one_sum_Tr_M2_floor"]) == Fraction(1380)
    assert t1["symbolic_results"]["n10_t5_min_multiplicity_sum"] == 14
    assert t1["symbolic_results"]["n10_t7_min_multiplicity_sum"] == 52
    assert len(t1["arb_certified_examples"]) >= 4
    for ex in t1["arb_certified_examples"]:
        assert float(ex["max_gram_err_upper"]) < 1e-70
        assert ex["max_s_sum"] <= ex["s_sum_bound"]
        assert float(ex["min_max_row_W"]) + 1e-10 >= float(parse_frac(ex["row_W_bound"]))
        assert float(ex["sum_Tr_M2"]) + 1e-9 >= float(ex["sum_Tr_M2_bound"])


def verify_cert_against_lp(lp: dict[str, Any], cert: dict[str, Any], expected_opt: Fraction) -> None:
    y_ub = [parse_frac(v) for v in cert["y_ub"]]
    z_eq = [parse_frac(v) for v in cert["z_eq"]]
    r_lb = [parse_frac(v) for v in cert["r_lb"]]
    r_ub = [parse_frac(v) for v in cert["r_ub"]]
    dv = parse_frac(cert["dual_value"])
    assert dv == expected_opt
    verify_exact_lp_dual(
        lp["c"], lp["A_ub"], lp["b_ub"], lp["A_eq"], lp["b_eq"],
        lp["var_lb"], lp["var_ub"], y_ub, z_eq, r_lb, r_ub,
        expected_opt, lp["const_shift"],
    )


def check_t2(t2: dict[str, Any]) -> None:
    assert t2["excluded_counts"]["n10_m5_m5"] == 36
    assert t2["excluded_counts"]["n10_m5_m4"] == 12
    assert t2["excluded_counts"]["n10_m4_m4"] == 5
    assert t2["excluded_counts"]["n10_m5_m3"] == 4
    assert parse_frac(t2["n10_m5_m5_3_block_sum_floor"]) == Fraction(3, 4)
    assert t2["controls"]["n6_m3_m3_all_16_excluded"] is True
    assert parse_frac(t2["controls"]["n8_m4_m4_r2_c2"]) == 0
    assert parse_frac(t2["controls"]["n8_m4_m4_r4_c4"]) == 8
    total_checked = 0
    for key, (m1, m2) in [
        ("n10_m5_m5", (5, 5)),
        ("n10_m5_m4", (5, 4)),
        ("n10_m4_m4", (4, 4)),
        ("n10_m5_m3", (5, 3)),
    ]:
        entries = t2["atlas"][key]
        assert len(entries) == (min(m1, m2) + 1) ** 2
        for e in entries:
            lp = build_unaligned_lp(10, m1, m2, e["r"], e["c"])
            opt = parse_frac(e["min_L1_plus_L2"])
            assert e["exact_subsquares_excluded"] == (opt > 0)
            verify_cert_against_lp(lp, e["dual_cert"], opt)
            total_checked += 1
    assert total_checked == 36 + 25 + 25 + 16


def check_t3(t3: dict[str, Any]) -> None:
    assert t3["quantum_bruck_bose_excluded_m_n10_t2"] == [4, 5, 6, 7, 8, 9]
    assert t3["quantum_bruck_bose_excluded_m_n10_t3"] == [3, 4, 5, 6, 7, 8, 9]
    assert parse_frac(t3["n10_m4_single_subsquare_mate_min_leakage"]) == Fraction(6)
    by_m = {row["m"]: row for row in t3["n10_t3_by_m"]}
    assert len(by_m) == 9
    expected_t3 = {
        1: Fraction(0), 2: Fraction(0), 3: Fraction(14, 3), 4: Fraction(12),
        5: Fraction(75, 4), 6: Fraction(24), 7: Fraction(36), 8: Fraction(36), 9: Fraction(24),
    }
    for m_val, exp in expected_t3.items():
        row = by_m[m_val]
        opt = parse_frac(row["min_L1_L2_L3"])
        assert opt == exp, f"m={m_val}: {opt} != {exp}"
        k3 = parse_frac(row["hash515_eq3_k3_bound"])
        k2s = parse_frac(row["hash515_eq3_k2_pairwise_sum_bound"])
        r3 = parse_frac(row["three_times_single_rank_bound"])
        assert k3 == max(Fraction(0), Fraction(3 * m_val * (10 - m_val) - (10 - m_val) ** 2, 3))
        assert k2s == max(Fraction(0), Fraction(3 * (10 - m_val) * (3 * m_val - 10), 4))
        assert r3 == Fraction(3 * max(0, (10 - m_val) * (2 * m_val - 10)))
        assert opt == max(k3, k2s, r3)
        if opt == 0:
            exp_src = "trivial"
        elif opt == r3 and r3 > max(k3, k2s):
            exp_src = "single_rank"
        elif opt == k2s and k2s > max(k3, r3):
            exp_src = "hash515_eq3_k2_pairwise_sum"
        elif opt == k3 and k3 > max(k2s, r3):
            exp_src = "hash515_eq3_k3_direct"
        else:
            exp_src = "tied_k2_pairwise_and_single_rank"
        assert row["binding_bound_source"] == exp_src
        lp = build_aligned_octant_lp(10, 3, m_val)
        verify_cert_against_lp(lp, row["dual_cert"], opt)
        if m_val <= 5:
            opt0 = parse_frac(row["min_L1_L2_L3_given_L1_zero"])
            k2_0 = parse_frac(row["hash515_eq3_k2_given_L1_zero"])
            assert k2_0 == max(Fraction(0), Fraction((10 - m_val) * (3 * m_val - 10)))
            assert opt0 == max(k3, k2_0)
            lp0 = build_aligned_octant_lp(10, 3, m_val, fix_L1=Fraction(0))
            verify_cert_against_lp(lp0, row["dual_cert_L1_zero"], opt0)
            if m_val == 5:
                assert opt0 == Fraction(25)
    assert len(t3["n10_t2_by_m"]) == 9
    for row in t3["n10_t2_by_m"]:
        m_val = row["m"]
        opt2 = parse_frac(row["min_L1_L2"])
        k2_d = parse_frac(row["hash515_eq3_k2_bound"])
        r2 = parse_frac(row["two_times_single_rank_bound"])
        assert k2_d == max(Fraction(0), Fraction((10 - m_val) * (3 * m_val - 10), 2))
        assert r2 == Fraction(2 * max(0, (10 - m_val) * (2 * m_val - 10)))
        assert opt2 == max(k2_d, r2)
        verify_cert_against_lp(build_aligned_octant_lp(10, 2, m_val), row["dual_cert"], opt2)


def check_t4(t4: dict[str, Any]) -> None:
    hl = t4["n10_m5_headline"]
    assert parse_frac(hl["quantum_L1_floor_for_classical_mate"]) == Fraction(5, 2)
    assert hl["classical_defect_floor_recovering_mann_1942"] == 3
    assert parse_frac(hl["L1_zero_min_sum_delta_B1"]) == Fraction(5, 2)
    assert parse_frac(hl["L1_zero_min_sum_delta_B2"]) == Fraction(5, 2)
    assert hl["L1_zero_min_sum_delta_B1_u_B2"] == 5
    assert parse_frac(hl["L1_zero_min_max_delta_B1"]) == Fraction(1, 10)
    assert float(hl["op_dist_identity_err_upper"]) < 1e-80
    assert float(hl["frob_dist_identity_err_upper"]) < 1e-80
    assert len(t4["general_family_n_4k_plus_2"]) == 5


def check_t5_and_lit(t5: dict[str, Any], lit: dict[str, Any]) -> None:
    assert t5["pc840_global_status"] == "open"
    assert len(t5["arb_verified_constructions"]) == 4
    for c in t5["arb_verified_constructions"]:
        assert c["non_classical"] is True
        assert float(c["max_gram_err_upper"]) < 1e-70
    assert t5["han_2moqls10_classical_core_f2"]["f2_rank"] == 37
    assert t5["han_2moqls10_classical_core_f2"]["nontrivial_relation_dim"] == 0
    assert t5["f8_f2_operator_identity"]["verified_nontrivial_basis_relations"] >= 1
    # Dynamic literature audit verification (no hardcoded True!)
    assert t5["literature_audit_summary"]["audit_mode"] == lit["audit_mode"]
    assert t5["literature_audit_summary"]["total_sources"] == lit["total_sources"]
    assert t5["literature_audit_summary"]["verified_sources"] == lit["verified_sources"]
    assert lit["total_sources"] == len(lit["records"]) and lit["total_sources"] >= 12
    good = 0
    for r in lit["records"]:
        magic_ok = r["pdf_magic"] == "%PDF-"
        size_ok = isinstance(r["file_size_bytes"], int) and r["file_size_bytes"] > 10000
        sha_ok = isinstance(r["pdf_sha256"], str) and len(r["pdf_sha256"]) == 64 and all(
            ch in "0123456789abcdef" for ch in r["pdf_sha256"]
        )
        pats = r["pattern_hit_counts"]
        hits_ok = (not pats) or (r["text_extracted"] and all(v >= 1 for v in pats.values()))
        calc = bool(magic_ok and size_ok and sha_ok and hits_ok)
        assert r["checked_by_calculation"] == calc, f"Boolean mismatch for {r['source_id']}"
        if calc:
            good += 1
    assert good == lit["total_sources"] == lit["verified_sources"]
    assert lit["all_verified"] == (good == lit["total_sources"])


def check_cpp_crosscheck(t1: dict[str, Any], t5: dict[str, Any], cpp: dict[str, Any]) -> None:
    assert cpp["all_checks_passed"] is True
    assert cpp["han10_4net_f2_rank"] == t5["han_2moqls10_classical_core_f2"]["f2_rank"] == 37
    assert cpp["f8_4net_f2_rank"] < 29
    assert cpp["c6_transversals_mann_control"] == 0
    assert cpp["han10_classical_core_min_5x5_single_L"] >= 3
    assert abs(cpp["f8_m4_t2_exhaustive_min_pair_L"] - 8.0) < 1e-12
    assert abs(cpp["f8_m4_t3_exhaustive_min_triple_L"] - 12.0) < 1e-12
    assert cpp["f9_m5_t2_exhaustive_min_pair_L"] >= 12.0
    assert cpp["f9_m5_t3_exhaustive_min_triple_L"] >= 18.0
    scans = {s["m"]: s for s in cpp["han10_exhaustive_scans"]}
    assert scans[5]["n_blocks"] == 63504 and scans[5]["min_pair_L"] + 1e-10 >= 12.5
    assert scans[4]["n_blocks"] == 44100 and scans[4]["min_pair_L"] + 1e-10 >= 6.0
    assert scans[3]["n_blocks"] == 14400
    # Cross-check Arb vs C++17 on shared constructions
    cpp_by_name = {m["name"]: m for m in cpp["moqls_verifications"]}
    assert len(cpp_by_name) == 11
    for a_name, c_name in [
        ("BallSimoens2026_Cor7_F7_2MOQLS(7)", "BallSimoens2026_Cor7_F7_2MOQLS(7)"),
        ("BallSimoens2026_Cor7_F9_3MOQLS(9)", "BallSimoens2026_Cor7_F9_3MOQLS(9)"),
        ("BallSimoens2026_Cor7_F11_4MOQLS(11)", "BallSimoens2026_Cor7_F11_4MOQLS(11)"),
    ]:
        ar = [x for x in t1["arb_certified_examples"] if x["name"] == a_name][0]
        cr = cpp_by_name[c_name]
        assert abs(float(ar["sum_Tr_M2"]) - cr["sum_tr_m2"]) < 1e-7
        assert abs(float(ar["psi0_Tr_M2"]) - cr["psi0_tr_m2"]) < 1e-7
        assert abs(float(ar["psi0_min_max_row_W"]) - cr["psi0_min_max_row_w"]) < 1e-9
        assert ar["max_s_sum"] == cr["max_s_sum"]
    assert cpp["theta_convergence_5x5"][-1]["pair_L"] >= 12.5


def run_tamper_tests(
    t1: dict[str, Any],
    t2: dict[str, Any],
    t3: dict[str, Any],
    t4: dict[str, Any],
    t5: dict[str, Any],
    lit: dict[str, Any],
    cpp: dict[str, Any],
    manifest: dict[str, Any],
) -> int:
    def must_reject(name: str, fn: Callable[[], Any]) -> None:
        try:
            fn()
        except (AssertionError, ValueError, KeyError, RuntimeError):
            return
        raise AssertionError(f"TAMPER TEST FAILED TO REJECT: {name}")

    tests: list[tuple[str, Callable[[], Any]]] = []

    # 1-2: Python -O and PYTHONOPTIMIZE=1 must exit with literal code 2
    def test_opt_flag() -> None:
        p = subprocess.run([sys.executable, "-O", "-B", "scripts/verify_all.py"], cwd=str(REPO_ROOT), capture_output=True)
        assert p.returncode == 2, f"Expected exit 2 under -O, got {p.returncode}"

    def test_opt_env() -> None:
        env = os.environ.copy()
        env["PYTHONOPTIMIZE"] = "1"
        p = subprocess.run([sys.executable, "-B", "scripts/verify_all.py"], cwd=str(REPO_ROOT), env=env, capture_output=True)
        assert p.returncode == 2, f"Expected exit 2 under PYTHONOPTIMIZE=1, got {p.returncode}"

    # Verify these two PASS (exit code == 2)
    test_opt_flag()
    test_opt_env()
    passed = 2

    # 3: -OO flag
    p_oo = subprocess.run([sys.executable, "-OO", "-B", "scripts/verify_all.py"], cwd=str(REPO_ROOT), capture_output=True)
    assert p_oo.returncode == 2
    passed += 1

    # 4: PYTHONOPTIMIZE=2
    env2 = os.environ.copy()
    env2["PYTHONOPTIMIZE"] = "2"
    p_e2 = subprocess.run([sys.executable, "-B", "scripts/verify_all.py"], cwd=str(REPO_ROOT), env=env2, capture_output=True)
    assert p_e2.returncode == 2
    passed += 1

    # 5-8: Manifest tamper tests
    m5 = copy.deepcopy(manifest); m5["files"]["proof.md"]["sha256"] = "0" * 64
    tests.append(("manifest_bad_sha", lambda: check_manifest(m5)))
    m6 = copy.deepcopy(manifest); m6["files"]["proof.md"]["size_bytes"] += 1
    tests.append(("manifest_bad_size", lambda: check_manifest(m6)))
    m7 = copy.deepcopy(manifest); del m7["files"]["proof.md"]
    tests.append(("manifest_missing_entry", lambda: check_manifest(m7)))
    m8 = copy.deepcopy(manifest); m8["problem"] = "PC-841"
    tests.append(("manifest_wrong_problem", lambda: check_manifest(m8)))

    # 9-14: Theorem 1 tamper tests
    x = copy.deepcopy(t1); x["symbolic_results"]["n10_t3"]["row_overlap_floor_general"] = "1/2"
    tests.append(("t1_bad_overlap_floor", lambda: check_t1(x)))
    x2 = copy.deepcopy(t1); x2["symbolic_results"]["n10_t3"]["sum_Tr_M2_floor"] = 1199
    tests.append(("t1_bad_energy_floor", lambda: check_t1(x2)))
    x3 = copy.deepcopy(t1); x3["symbolic_results"]["n10_t3"]["avg_to_welch_ratio"] = "12/5"
    tests.append(("t1_bad_welch_ratio", lambda: check_t1(x3)))
    x4 = copy.deepcopy(t1); x4["arb_certified_examples"][0]["max_gram_err_upper"] = "1e-50"
    tests.append(("t1_bad_arb_err", lambda: check_t1(x4)))
    x5 = copy.deepcopy(t1); x5["arb_certified_examples"][0]["max_s_sum"] = 99
    tests.append(("t1_bad_s_sum", lambda: check_t1(x5)))
    x6 = copy.deepcopy(t1); x6["symbolic_results"]["n10_t7_min_multiplicity_sum"] = 51
    tests.append(("t1_bad_t7_mult_sum", lambda: check_t1(x6)))

    # 15-21: Theorem 2 dual LP certificate tamper tests
    y1 = copy.deepcopy(t2); y1["excluded_counts"]["n10_m5_m5"] = 35
    tests.append(("t2_bad_excl_count", lambda: check_t2(y1)))
    y2 = copy.deepcopy(t2); y2["atlas"]["n10_m5_m5"][0]["min_L1_plus_L2"] = "27/2"
    tests.append(("t2_inflated_5x5_bound", lambda: check_t2(y2)))
    y3 = copy.deepcopy(t2); y3["atlas"]["n10_m5_m4"][20]["dual_cert"]["y_ub"] = [
        "1" if i == 0 else v for i, v in enumerate(y3["atlas"]["n10_m5_m4"][20]["dual_cert"]["y_ub"])
    ]
    tests.append(("t2_positive_y_ub_dual_sign", lambda: check_t2(y3)))
    y4 = copy.deepcopy(t2); y4["atlas"]["n10_m4_m4"][19]["dual_cert"]["z_eq"][0] = "999"
    tests.append(("t2_corrupted_z_eq_stationarity", lambda: check_t2(y4)))
    y5 = copy.deepcopy(t2); y5["atlas"]["n10_m5_m3"][15]["dual_cert"]["r_lb"][0] = "-1/2"
    tests.append(("t2_negative_r_lb", lambda: check_t2(y5)))
    y6 = copy.deepcopy(t2); y6["atlas"]["n10_m5_m3"][15]["exact_subsquares_excluded"] = False
    tests.append(("t2_flipped_excluded_bool", lambda: check_t2(y6)))
    y7 = copy.deepcopy(t2); y7["controls"]["n8_m4_m4_r4_c4"] = "7"
    tests.append(("t2_bad_n8_control", lambda: check_t2(y7)))

    # 22-27: Theorem 3 dual LP certificate tamper tests
    z1 = copy.deepcopy(t3); z1["n10_t3_by_m"][4]["min_L1_L2_L3"] = "19"
    tests.append(("t3_inflated_m5_bound", lambda: check_t3(z1)))
    z2 = copy.deepcopy(t3); z2["n10_t3_by_m"][4]["dual_cert"]["z_eq"] = ["0"] * len(z2["n10_t3_by_m"][4]["dual_cert"]["z_eq"])
    tests.append(("t3_zeroed_z_eq_dual_m5", lambda: check_t3(z2)))
    z2b = copy.deepcopy(t3); z2b["n10_t3_by_m"][4]["dual_cert_L1_zero"]["y_ub"] = ["0"] * len(z2b["n10_t3_by_m"][4]["dual_cert_L1_zero"]["y_ub"])
    tests.append(("t3_zeroed_y_ub_dual_m5_L1_zero", lambda: check_t3(z2b)))
    z3 = copy.deepcopy(t3); z3["n10_t3_by_m"][4]["min_L1_L2_L3_given_L1_zero"] = "26"
    tests.append(("t3_inflated_m5_l1_zero", lambda: check_t3(z3)))
    z4 = copy.deepcopy(t3); z4["n10_t3_by_m"][4]["binding_bound_source"] = "hash515_eq3_k3_direct"
    tests.append(("t3_false_m5_binding_source", lambda: check_t3(z4)))
    z5 = copy.deepcopy(t3); z5["n10_t2_by_m"][4]["dual_cert"]["r_ub"][0] = "1"
    tests.append(("t3_positive_r_ub", lambda: check_t3(z5)))
    z6 = copy.deepcopy(t3); z6["quantum_bruck_bose_excluded_m_n10_t2"] = [3, 4, 5, 6, 7, 8, 9]
    tests.append(("t3_wrong_bb_m3_for_t2", lambda: check_t3(z6)))

    # 28-30: Theorem 4 tamper tests
    w1 = copy.deepcopy(t4); w1["n10_m5_headline"]["quantum_L1_floor_for_classical_mate"] = "3"
    tests.append(("t4_bad_quantum_L1_floor", lambda: check_t4(w1)))
    w2 = copy.deepcopy(t4); w2["n10_m5_headline"]["L1_zero_min_max_delta_B1"] = "1/5"
    tests.append(("t4_bad_delta_max", lambda: check_t4(w2)))
    w3 = copy.deepcopy(t4); w3["n10_m5_headline"]["op_dist_identity_err_upper"] = "1e-10"
    tests.append(("t4_bad_op_err", lambda: check_t4(w3)))

    # 31-33: Theorem 5 & dynamic literature audit tamper tests
    u1 = copy.deepcopy(t5); u1["pc840_global_status"] = "solved"
    tests.append(("t5_false_solved_status", lambda: check_t5_and_lit(u1, lit)))
    u2 = copy.deepcopy(lit); u2["records"][0]["pdf_magic"] = "<!DOC"
    tests.append(("lit_html_instead_of_pdf", lambda: check_t5_and_lit(t5, u2)))
    u3 = copy.deepcopy(lit); u3["records"][0]["pattern_hit_counts"]["Problem 17"] = 0
    tests.append(("lit_zero_pattern_hit", lambda: check_t5_and_lit(t5, u3)))

    # 34-36: C++17 cross-check tamper tests
    c1 = copy.deepcopy(cpp); c1["han10_exhaustive_scans"][2]["min_pair_L"] = 12.0
    tests.append(("cpp_violates_m5_spectral_bound", lambda: check_cpp_crosscheck(t1, t5, c1)))
    c2 = copy.deepcopy(cpp); c2["f8_m4_t3_exhaustive_min_triple_L"] = 13.0
    tests.append(("cpp_breaks_f8_sharpness", lambda: check_cpp_crosscheck(t1, t5, c2)))
    c3 = copy.deepcopy(cpp); c3["moqls_verifications"][3]["sum_tr_m2"] += 1.0
    tests.append(("cpp_arb_tr_m2_mismatch", lambda: check_cpp_crosscheck(t1, t5, c3)))

    # Bonus 37: Direct PDF sha256 corruption in literature_audit
    u4 = copy.deepcopy(lit); u4["records"][1]["pdf_sha256"] = "z" * 64
    tests.append(("lit_bad_sha_hex", lambda: check_t5_and_lit(t5, u4)))

    # Bonus 38: Direct prove_theorem_5 --pdf-cache rejection on corrupt fake PDF
    def test_corrupt_pdf_cache() -> None:
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "2607.12933.pdf"
            p.write_bytes(b"not a pdf")
            res = subprocess.run(
                [sys.executable, "-B", "scripts/prove_theorem_5.py", "--pdf-cache", td],
                cwd=str(REPO_ROOT), capture_output=True,
            )
            assert res.returncode != 0
    test_corrupt_pdf_cache()
    passed += 1

    for nm, fn in tests:
        must_reject(nm, fn)
        passed += 1

    return passed


def main() -> None:
    manifest = load_json("manifest.json")
    t1 = load_json("results_t1.json")
    t2 = load_json("results_t2.json")
    t3 = load_json("results_t3.json")
    t4 = load_json("results_t4.json")
    t5 = load_json("results_t5.json")
    lit = load_json("literature_audit.json")
    cpp = load_json("results_cpp.json")

    check_manifest(manifest)
    check_t1(t1)
    check_t2(t2)
    check_t3(t3)
    check_t4(t4)
    check_t5_and_lit(t5, lit)
    check_cpp_crosscheck(t1, t5, cpp)
    n_tamper = run_tamper_tests(t1, t2, t3, t4, t5, lit, cpp, manifest)

    # Confirm zero .pyc files inside repo
    pyc_files = list(REPO_ROOT.rglob("*.pyc"))
    assert len(pyc_files) == 0, f"Found .pyc files: {pyc_files}"

    print(
        f"VERIFICATION OK: manifest ({manifest['file_count']} files), "
        f"102 unaligned + 23 aligned exact dual LP certs, "
        f"Arb vs ISO C++17 cross-check, dynamic PDF audit ({lit['verified_sources']}/{lit['total_sources']}), "
        f"{n_tamper}/{n_tamper} adversarial tamper tests rejected, PYC_COUNT=0."
    )


if __name__ == "__main__":
    main()
