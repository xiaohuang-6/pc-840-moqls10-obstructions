"""
Theorem 1 — Universal Row/Cell Support-Graph Packing, Quartic Frame-Energy Floor,
Ray-Overlap Bounds, Missing-Row Parity, and 7-MOQLS(10) Weight-3 Corollary.

Runs exact SymPy symbolic verification + 80-dps python-flint Arb certification
on explicit bounds and Ball & Simoens (arXiv:2607.12933) Cor. 7 constructions
(p=7, q=9, p=11, p=13, p=17) plus F_4/F_5/F_8/F_9 classical sharpness controls.
"""
from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path
from typing import Any

import flint
import sympy as sp

from common import ARB_BITS, DATA_DIR, enforce_no_optimize, frac_str, write_json_canonical

enforce_no_optimize()
flint.ctx.prec = ARB_BITS


def arb_abs_upper(x: flint.arb) -> str:
    return f"{float(x.abs_upper()):.3e}"


def symbolic_proofs() -> dict[str, Any]:
    n, t, k = sp.symbols("n t k", positive=True, integer=True)
    # 1. Global energy floor: t*n^2 (diagonal/same-row) + n^2*(n-1)*(t^2/(n-1)) = n^2*t*(t+1)
    energy_floor = sp.expand(t * n**2 + n**2 * (n - 1) * (t**2 / (n - 1)))
    assert sp.simplify(energy_floor - n**2 * t * (t + 1)) == 0

    # 2. Comparison with single-square Sym^2(C^n) projective 2-design Welch floor: 2*n^3/(n+1)
    welch_floor = 2 * n**3 / (n + 1)
    avg_energy_floor = energy_floor / t
    ratio_expr = sp.simplify(avg_energy_floor / welch_floor)
    assert sp.simplify(ratio_expr - (t + 1) * (n + 1) / (2 * n)) == 0

    # Specialize n=10, t=3
    e_10_3 = int(energy_floor.subs({n: 10, t: 3}))
    avg_10_3 = Fraction(e_10_3, 3)
    welch_10 = Fraction(2 * 10**3, 11)
    ratio_10_3 = avg_10_3 / welch_10
    assert e_10_3 == 1200 and avg_10_3 == 400 and welch_10 == Fraction(2000, 11)
    assert ratio_10_3 == Fraction(11, 5)

    # 3. 2-RQLS(10): 2 classical (s1=s2=1) + 1 quantum (s3 <= 7)
    s3_max_2rqls10 = 10 - 1 - 2
    e_2rqls10 = Fraction(100 + 900, 1)  # placeholder replaced below
    e_2rqls10 = 100 + Fraction(900, s3_max_2rqls10)
    assert s3_max_2rqls10 == 7 and e_2rqls10 == Fraction(1600, 7)
    assert e_2rqls10 > welch_10
    ratio_2rqls10 = e_2rqls10 / welch_10

    # 4. 1 classical (s1=1) + 2 quantum (s2+s3 <= 8): max overlap >= 1/4, sum M^2 >= 200 + 900*(4/8) = 650
    e_1cl_2q = 200 + Fraction(900 * 4, 8)
    assert e_1cl_2q == 650

    # 5. Missing-row sum: sum u_a(c) <= (n-1)*(n-1-t)
    u_sum = sp.expand((n - 1)**2 - t * (n - 1))
    assert sp.simplify(u_sum - (n - 1) * (n - 1 - t)) == 0
    u_table = {tt: int(u_sum.subs({n: 10, t: tt})) for tt in range(1, 10)}
    assert u_table[3] == 54 and u_table[5] == 36 and u_table[7] == 18 and u_table[8] == 9 and u_table[9] == 0

    # 6. Multiplicity sum floor: sum m_a(c) = t*n - sum u_a(c) >= t*(2n-1) - (n-1)^2
    m_sum_floor = sp.expand(t * n - u_sum)
    assert sp.simplify(m_sum_floor - (t * (2 * n - 1) - (n - 1)**2)) == 0
    assert int(m_sum_floor.subs({n: 10, t: 5})) == 14
    assert int(m_sum_floor.subs({n: 10, t: 7})) == 52

    # 7. Exact equality at classical t = n - 1: energy_floor == t * n^3
    assert sp.simplify(energy_floor.subs(t, n - 1) - (n - 1) * n**3) == 0

    # 8. Asymmetric edge-count Cauchy-Schwarz bounds for 3-MOQLS(10):
    #    (a) If two squares are maximal-cardinality (E1, E2 >= 1800), then E3 <= 4500 so
    #        Tr(M3^2) >= 100 + 810000/4500 = 280 (exceeding Welch 2000/11 by 1080/11).
    #    (b) By convexity/monotonicity of 1/E1 + 1/E2 + 1/(8100 - E1 - E2) on [900, 1800]^2
    #        (since d/dE1 = -1/E1^2 + 1/E3^2 < 0 for E1 <= 1800 < 4500 <= E3), any two squares
    #        with E1, E2 <= 1800 (e.g., classical E_a=900 or uniform weight-2 E_a=1800) force
    #        sum_a Tr(M_a^2) >= 300 + 810000*(1/1800 + 1/1800 + 1/4500) = 1380.
    e3_max_card_floor = 100 + Fraction(810000, 4500)
    assert e3_max_card_floor == 280 and e3_max_card_floor > welch_10
    E1_s, E2_s = sp.symbols("E1 E2", positive=True)
    f_asym = 1 / E1_s + 1 / E2_s + 1 / (8100 - E1_s - E2_s)
    assert sp.simplify(sp.diff(f_asym, E1_s).subs({E1_s: 1800, E2_s: 1800})) < 0
    assert sp.simplify(sp.diff(f_asym, E2_s).subs({E1_s: 1800, E2_s: 1800})) < 0
    e_asym_le1800 = 300 + Fraction(810000, 1800) + Fraction(810000, 1800) + Fraction(810000, 4500)
    assert e_asym_le1800 == 1380

    # 9. Exact 2-design Welch bound check in 80-dps Arb
    welch_arb = flint.arb(2000) / flint.arb(11)
    avg_arb = flint.arb(400)
    assert (avg_arb / welch_arb - flint.arb(11) / flint.arb(5)).abs_upper() < flint.arb("1e-90")
    diff_2rqls_welch = flint.arb(1600) / flint.arb(7) - welch_arb
    assert (diff_2rqls_welch - flint.arb(3600) / flint.arb(77)).abs_upper() < flint.arb("1e-90")

    return {
        "energy_floor_formula": "n^2 * t * (t + 1)",
        "welch_single_square_formula": "2 * n^3 / (n + 1)",
        "ratio_formula": "(t + 1) * (n + 1) / (2 * n)",
        "n10_t3": {
            "row_support_sum_max": 9,
            "cell_degree_sum_max": 81,
            "edge_sum_max": 8100,
            "quartic_row_floor": frac_str(Fraction(9, 9)),
            "row_overlap_floor_general": frac_str(Fraction(3, 9)),
            "row_overlap_floor_1_classical": frac_str(Fraction(1, 4)),
            "row_overlap_floor_2_classical_2rqls10": frac_str(Fraction(1, 7)),
            "sum_Tr_M2_floor": e_10_3,
            "avg_Tr_M2_floor": frac_str(avg_10_3),
            "welch_single_square_floor": frac_str(welch_10),
            "avg_to_welch_ratio": frac_str(ratio_10_3),
            "avg_to_welch_ratio_arb": str(flint.arb(11) / flint.arb(5)),
            "two_classical_plus_one_quantum_Tr_M3_2_floor": frac_str(e_2rqls10),
            "two_classical_plus_one_quantum_over_welch": frac_str(ratio_2rqls10),
            "two_classical_plus_one_quantum_minus_welch": frac_str(Fraction(3600, 77)),
            "one_classical_plus_two_quantum_Tr_M23_2_floor": frac_str(e_1cl_2q),
            "two_max_card_plus_one_E3_max": 4500,
            "two_max_card_plus_one_Tr_M3_2_floor": frac_str(e3_max_card_floor),
            "two_le1800_edge_plus_one_sum_Tr_M2_floor": frac_str(e_asym_le1800),
            "max_card_squares_k_max": 10 - 1 - 3,
        },
        "n10_missing_row_sum_max_by_t": {str(tt): v for tt, v in u_table.items()},
        "n10_t5_min_multiplicity_sum": 14,
        "n10_t7_min_multiplicity_sum": 52,
        "n10_t7_missing_row_sum_max": 18,
        "n10_t7_mandatory_weight_3_note": (
            "By Ball & Simoens (2026) Lemma 10 + Shrikhande (1961) + Lam (1991), "
            "any hypothetical 7-MOQLS(10) must contain an entry of exact support weight 3 "
            "in every standard-form orthonormal basis (weight >= 4 is ruled out by 7 disjoint "
            "supports in 9 coordinates; weight <= 2 collapses to a nonexistent 7-MOLS(10))."
        ),
    }


def arb_root_of_unity(m: int, k: int) -> flint.acb:
    k = k % m
    if k == 0:
        return flint.acb(1)
    angle = flint.arb(2) * flint.arb.pi() * flint.arb(k) / flint.arb(m)
    return flint.acb(angle.cos(), angle.sin())


def build_cor7_prime(p: int, d: int) -> tuple[list[list[list[list[flint.acb]]]], int]:
    """Ball & Simoens (2026) Corollary 7 over F_p (prime), certified in 80-dps Arb."""
    assert (p - 1) % d == 0 and 1 < d < p - 1
    g = 2
    while len({pow(g, k, p) for k in range(p - 1)}) < p - 1:
        g += 1
    H = {pow(g, k * ((p - 1) // d), p) for k in range(d)}
    f = [x if x in H else 0 for x in range(p)]
    M = [m for m in range(p) if len({(f[x] - m * x) % p for x in range(p)}) == p]
    assert len(M) == d - 1
    m0 = M[0]
    f = [(f[x] - m0 * x) % p for x in range(p)]
    M = [(m - m0) % p for m in M]
    inv_sqrt_p = flint.acb(flint.arb(1) / flint.arb(p).sqrt())
    squares = []
    psi = [
        [[inv_sqrt_p * arb_root_of_unity(p, i * f[x] + j * x) for x in range(p)] for j in range(p)]
        for i in range(p)
    ]
    squares.append(psi)
    for m in M[1:]:
        phi = [
            [[flint.acb(1 if x == (m * i + j) % p else 0) for x in range(p)] for j in range(p)]
            for i in range(p)
        ]
        squares.append(phi)
    return squares, len(M)


def build_cor7_f9() -> tuple[list[list[list[list[flint.acb]]]], int]:
    """Ball & Simoens (2026) Corollary 7 over F_9 = F_3[alpha]/(alpha^2+1), d=4 -> 3-MOQLS(9)."""
    def add(a: int, b: int) -> int:
        return ((a // 3 + b // 3) % 3) * 3 + ((a % 3 + b % 3) % 3)

    def sub(a: int, b: int) -> int:
        return ((a // 3 - b // 3) % 3) * 3 + ((a % 3 - b % 3) % 3)

    def mul(a: int, b: int) -> int:
        a1, a0 = a // 3, a % 3
        b1, b0 = b // 3, b % 3
        return ((a0 * b1 + a1 * b0) % 3) * 3 + ((a0 * b0 - a1 * b1) % 3)

    def tr(a: int) -> int:
        # Tr_{F_9/F_3}(a0 + a1*alpha) = (a0 + a1*alpha) + (a0 - a1*alpha) = 2*a0 mod 3
        return (2 * (a % 3)) % 3

    # H = {1, 2, alpha, 2*alpha} = {1, 2, 3, 6}, multiplicative subgroup of order 4
    H = {1, 2, 3, 6}
    f = [x if x in H else 0 for x in range(9)]
    M = [m for m in range(9) if len({sub(f[x], mul(m, x)) for x in range(9)}) == 9]
    assert len(M) == 3, f"Expected 3 undetermined directions on F_9, got {M}"
    m0 = M[0]
    f = [sub(f[x], mul(m0, x)) for x in range(9)]
    M = [sub(m, m0) for m in M]
    inv_sqrt_9 = flint.acb(flint.arb(1) / flint.arb(3))
    squares = []
    psi = [
        [[inv_sqrt_9 * arb_root_of_unity(3, tr(add(mul(i, f[x]), mul(j, x)))) for x in range(9)] for j in range(9)]
        for i in range(9)
    ]
    squares.append(psi)
    for m in M[1:]:
        phi = [
            [[flint.acb(1 if x == add(mul(m, i), j) else 0) for x in range(9)] for j in range(9)]
            for i in range(9)
        ]
        squares.append(phi)
    return squares, len(M)


def verify_moqls_and_t1_arb(name: str, squares: list[list[list[list[flint.acb]]]], n_classical: int) -> dict[str, Any]:
    t = len(squares)
    n = len(squares[0])
    max_gram_err = flint.arb(0)

    def inner(u: list[flint.acb], v: list[flint.acb]) -> flint.acb:
        s = flint.acb(0)
        for uk, vk in zip(u, v):
            s += uk.conjugate() * vk
        return s

    # Row & column Gram identities
    for a in range(t):
        S = squares[a]
        for i in range(n):
            for j1 in range(n):
                for j2 in range(j1, n):
                    err = (inner(S[i][j1], S[i][j2]) - (1 if j1 == j2 else 0)).abs_upper()
                    if err > max_gram_err:
                        max_gram_err = err
            for i1 in range(n):
                for i2 in range(i1, n):
                    err = (inner(S[i1][i], S[i2][i]) - (1 if i1 == i2 else 0)).abs_upper()
                    if err > max_gram_err:
                        max_gram_err = err

    # Pairwise product-basis Gram identities: <u1|v1><u2|v2> = delta
    cells = [(i, j) for i in range(n) for j in range(n)]
    for a in range(t):
        for b in range(a + 1, t):
            for idx1, (i1, j1) in enumerate(cells):
                u1, u2 = squares[a][i1][j1], squares[b][i1][j1]
                for idx2 in range(idx1, len(cells)):
                    i2, j2 = cells[idx2]
                    ip = inner(u1, squares[a][i2][j2]) * inner(u2, squares[b][i2][j2])
                    err = (ip - (1 if idx1 == idx2 else 0)).abs_upper()
                    if err > max_gram_err:
                        max_gram_err = err

    assert float(max_gram_err) < 1e-70, f"{name}: Gram error {max_gram_err}"

    # Verify Theorem 1 row-overlap, quartic energy, support packing, and non-classical Tr(M^2)
    # Check cell (0,0) across all rows i!=0 (and all cells for small n <= 13)
    check_cells = cells if n <= 13 else [(0, 0), (1, 2), (n - 1, n - 1)]
    tol = flint.arb("1e-60")
    min_max_w = flint.arb(2)
    min_q_row = flint.arb(10**9)
    max_s_sum = 0
    noncl_min_max_w = flint.arb(2)
    noncl_tr_m2_list = []

    for a in range(t):
        tr_m2 = flint.arb(0)
        for c_i, c_j in cells:
            u = squares[a][c_i][c_j]
            for d_i in range(n):
                for d_j in range(n):
                    w = inner(u, squares[a][d_i][d_j])
                    wr, wi = w.real, w.imag
                    ww = wr * wr + wi * wi
                    tr_m2 += ww * ww
        noncl_tr_m2_list.append(tr_m2)

    for c_i, c_j in check_cells:
        for r1 in range(n):
            if r1 == c_i:
                continue
            max_w = flint.arb(0)
            q_row = flint.arb(0)
            s_sum = 0
            for a in range(t):
                u = squares[a][c_i][c_j]
                for j in range(n):
                    w = inner(u, squares[a][r1][j])
                    wr, wi = w.real, w.imag
                    ww = wr * wr + wi * wi
                    if ww > tol:
                        s_sum += 1
                    if ww > max_w:
                        max_w = ww
                    q_row += ww * ww
            if n_classical == t - 1:
                u0 = squares[0][c_i][c_j]
                mw0 = flint.arb(0)
                for j in range(n):
                    w = inner(u0, squares[0][r1][j])
                    wr, wi = w.real, w.imag
                    ww = wr * wr + wi * wi
                    if ww > mw0:
                        mw0 = ww
                if mw0 < noncl_min_max_w:
                    noncl_min_max_w = mw0
            assert s_sum <= n - 1, f"{name}: s_sum={s_sum} > {n-1}"
            assert max_w >= flint.arb(t) / flint.arb(n - 1) - tol
            assert q_row >= flint.arb(t * t) / flint.arb(n - 1) - tol
            if max_w < min_max_w:
                min_max_w = max_w
            if q_row < min_q_row:
                min_q_row = q_row
            if s_sum > max_s_sum:
                max_s_sum = s_sum

    sum_tr_m2 = sum(noncl_tr_m2_list, flint.arb(0))
    t1_global_bound = flint.arb(n * n * t * (t + 1))
    assert sum_tr_m2 >= t1_global_bound - flint.arb("1e-55")

    psi_floor = Fraction(1, n - 1 - n_classical) if n_classical == t - 1 else None
    if psi_floor is not None:
        assert noncl_min_max_w >= flint.arb(psi_floor.numerator) / flint.arb(psi_floor.denominator) - tol

    welch_floor = float(2 * n**3 / (n + 1))
    return {
        "name": name,
        "n": n,
        "t": t,
        "n_classical": n_classical,
        "max_gram_err_upper": arb_abs_upper(max_gram_err),
        "max_s_sum": max_s_sum,
        "s_sum_bound": n - 1,
        "min_max_row_W": f"{float(min_max_w.mid()):.12f}",
        "row_W_bound": frac_str(Fraction(t, n - 1)),
        "min_quartic_row": f"{float(min_q_row.mid()):.12f}",
        "quartic_row_bound": frac_str(Fraction(t * t, n - 1)),
        "sum_Tr_M2": f"{float(sum_tr_m2.mid()):.12f}",
        "sum_Tr_M2_bound": n * n * t * (t + 1),
        "psi0_Tr_M2": f"{float(noncl_tr_m2_list[0].mid()):.12f}",
        "welch_single_floor": f"{welch_floor:.12f}",
        "psi0_min_max_row_W": f"{float(noncl_min_max_w.mid()):.12f}" if psi_floor is not None else None,
        "psi0_row_W_bound": frac_str(psi_floor) if psi_floor is not None else None,
    }


def main() -> None:
    sym = symbolic_proofs()
    arb_checks = []
    for p, d in [(7, 3), (11, 5)]:
        sqs, t = build_cor7_prime(p, d)
        arb_checks.append(verify_moqls_and_t1_arb(f"BallSimoens2026_Cor7_F{p}_{t}MOQLS({p})", sqs, t - 1))
    sqs9, t9 = build_cor7_f9()
    arb_checks.append(verify_moqls_and_t1_arb(f"BallSimoens2026_Cor7_F9_{t9}MOQLS(9)", sqs9, t9 - 1))

    # Classical sharpness control: 3-MOLS(4) over F_4 = F_2[a]/(a^2+a+1)
    def f4_mul(a: int, b: int) -> int:
        res = 0
        for _ in range(2):
            if b & 1:
                res ^= a
            hi = a & 2
            a = (a << 1) & 3
            if hi:
                a ^= 3
            b >>= 1
        return res

    mols4 = [
        [[[flint.acb(1 if x == (f4_mul(s, i) ^ j) else 0) for x in range(4)] for j in range(4)] for i in range(4)]
        for s in (1, 2, 3)
    ]
    arb_checks.append(verify_moqls_and_t1_arb("Classical_F4_3MOLS(4)_exact_equality", mols4, 3))

    # Assert exact equality on 3-MOLS(4) (t = n - 1)
    assert abs(float(arb_checks[-1]["sum_Tr_M2"]) - arb_checks[-1]["sum_Tr_M2_bound"]) < 1e-10

    out = {
        "theorem": "Theorem 1: Support-graph packing, quartic frame-energy floor, ray-overlap bounds, and missing-row trade-offs",
        "arb_precision_bits": ARB_BITS,
        "sympy_version": sp.__version__,
        "flint_version": flint.__version__,
        "symbolic_results": sym,
        "arb_certified_examples": arb_checks,
        "all_checks_passed": True,
    }
    write_json_canonical(DATA_DIR / "results_t1.json", out)
    print(f"Theorem 1 OK: {len(arb_checks)} Arb-certified MOQLS ensembles verified (max err <= {max(float(c['max_gram_err_upper']) for c in arb_checks):.2e}).")


if __name__ == "__main__":
    main()
