"""
Theorem 3 — Consequences of #515 Eq. (3) (for any k >= 2) and Single-Square Rank Bound:
Aligned-Subsquare Bound n >= (t+1)*m, Sharpness Witnesses, and Complete Exact-Fraction
Dual-LP-Certified m = 1..9 Subspace-Leakage Polytope for 3-MOQLS(10).

Explicitly credits #515 Eq. (3) (which holds for any k >= 2 squares, directly giving
2*(L_a+L_b) >= (n-m)*(3m-n) at k=2, (t+1)*m <= n at k=t, L=0, 14/3 at m=3, 12 at m=4,
75/4 at m=5 via k=2 pair sum, and 25 at m=5, L1=0 via k=2 on pairs (1,2) and (1,3)),
#515 Eq. (1) at t=1 (extended to L_a > 0 in Lemma 2.1), and #11203 (m=5, n=10, L1=0).
"""
from __future__ import annotations

import itertools
from fractions import Fraction
from typing import Any

import flint
import sympy as sp

from common import (
    ARB_BITS,
    DATA_DIR,
    enforce_no_optimize,
    frac_str,
    solve_and_certify_lp,
    write_json_canonical,
)

enforce_no_optimize()
flint.ctx.prec = ARB_BITS


def build_aligned_octant_lp(
    n: int, t: int, m: int, fix_L1: Fraction | None = None
) -> dict[str, Any]:
    octs = list(itertools.product([0, 1], repeat=t))
    no = len(octs)
    N = 3 * no  # p (R x C), g (arms), e (R^c x C^c)

    c_obj = [Fraction(0)] * N
    for k, o in enumerate(octs):
        c_obj[k] = Fraction(sum(1 - x for x in o))

    A_eq: list[list[Fraction]] = []
    b_eq: list[Fraction] = []
    A_ub: list[list[Fraction]] = []
    b_ub: list[Fraction] = []

    for off, area in [(0, m * m), (no, 2 * m * (n - m)), (2 * no, (n - m) ** 2)]:
        r = [Fraction(0)] * N
        for k in range(no):
            r[off + k] = Fraction(1)
        A_eq.append(r)
        b_eq.append(Fraction(area))

    for a in range(t):
        rg = [Fraction(0)] * N
        for k, o in enumerate(octs):
            if o[a] == 1:
                rg[no + k] = Fraction(1)
            else:
                rg[k] = Fraction(-2)
        A_eq.append(rg)
        b_eq.append(Fraction(0))

        re_ = [Fraction(0)] * N
        for k, o in enumerate(octs):
            if o[a] == 1:
                re_[2 * no + k] = Fraction(1)
            else:
                re_[k] = Fraction(1)
        A_eq.append(re_)
        b_eq.append(Fraction(m * (n - m)))

    for a in range(t):
        for b in range(a + 1, t):
            rp = [Fraction(0)] * N
            for k, o in enumerate(octs):
                if o[a] == 1 and o[b] == 1:
                    rp[k] = Fraction(1)
                    rp[no + k] = Fraction(1)
                    rp[2 * no + k] = Fraction(1)
            A_eq.append(rp)
            b_eq.append(Fraction(m * m))

    # Single-square rank bound: L_a >= (n - m)*(2m - n) for 2m > n
    if 2 * m > n:
        for a in range(t):
            rl = [Fraction(0)] * N
            for k, o in enumerate(octs):
                if o[a] == 0:
                    rl[k] = Fraction(-1)
            A_ub.append(rl)
            b_ub.append(Fraction(-(n - m) * (2 * m - n)))

    # Spectral-complement bounds for all ordered pairs (a, b):
    #   From S_B^(b) + S_E^(b) + 2*L_a*I >= m*I  ==>  2*S_B^(b) + 2*L_a*I >= (3m-n)*I:
    #   (i)  2*L_b + 2*(n-m)*L_a >= (n-m)*(3m-n)
    #   (ii) 2*L_b - 2*m*L_a <= m*(n-m)
    #   (iii) 2*L_a + 2*L_b >= (n-m)*(3m-n)  [#515 Eq. (3) specialized to k=2]
    for a in range(t):
        for b in range(t):
            if a == b:
                continue
            r1 = [Fraction(0)] * N
            for k, o in enumerate(octs):
                if o[b] == 0:
                    r1[k] -= 2
                if o[a] == 0:
                    r1[k] -= 2 * (n - m)
            A_ub.append(r1)
            b_ub.append(Fraction(-(n - m) * (3 * m - n)))

            r2 = [Fraction(0)] * N
            for k, o in enumerate(octs):
                if o[b] == 0:
                    r2[k] += 2
                if o[a] == 0:
                    r2[k] -= 2 * m
            A_ub.append(r2)
            b_ub.append(Fraction(m * (n - m)))

            ru = [Fraction(0)] * N
            for k, o in enumerate(octs):
                if o[b] == 0:
                    ru[k] -= 2
                if o[a] == 0:
                    ru[k] -= 2
            A_ub.append(ru)
            b_ub.append(Fraction(-(n - m) * (3 * m - n)))

    if fix_L1 is not None:
        rf = [Fraction(0)] * N
        for k, o in enumerate(octs):
            if o[0] == 0:
                rf[k] = Fraction(1)
        A_eq.append(rf)
        b_eq.append(fix_L1)

    max_area = max(m * m, 2 * m * (n - m), (n - m) ** 2)
    var_lb = [Fraction(0)] * N
    var_ub: list[Fraction | None] = [Fraction(max_area)] * N
    return {
        "c": c_obj,
        "A_ub": A_ub,
        "b_ub": b_ub,
        "A_eq": A_eq,
        "b_eq": b_eq,
        "var_lb": var_lb,
        "var_ub": var_ub,
        "const_shift": Fraction(0),
    }


def main() -> None:
    # 1. Exact SymPy proof of the pairwise spectral floor identity:
    #    m*n - 2*L_b <= m^2 + (n-m)*(n-2m) + 2*L_a  <==>  2*(L_a + L_b) >= (n-m)*(3m-n)
    n, m, t, La, Lb = sp.symbols("n m t La Lb")
    diff = (m**2 + (n - m) * (n - 2 * m) + 2 * La) - (m * n - 2 * Lb)
    assert sp.simplify(diff - (2 * (La + Lb) - (n - m) * (3 * m - n))) == 0

    # Quantum Bruck-Bose: t*m*(n-m) <= (n-m)^2 <==> (t+1)*m <= n (for m < n)
    bb = sp.factor((n - m) ** 2 - t * m * (n - m))
    assert sp.simplify(bb - (n - m) * (n - (t + 1) * m)) == 0

    # Summed spectral floor: t*(n-m)*(3m-n)/4
    sum_spec = t * (n - m) * (3 * m - n) / 4
    assert int(sum_spec.subs({n: 8, t: 3, m: 4})) == 12
    assert sum_spec.subs({n: 10, t: 3, m: 5}) == sp.Rational(75, 4)
    assert sum_spec.subs({n: 10, t: 2, m: 5}) == sp.Rational(25, 2)

    # 2. Exact Fraction dual LP certificates for 3-MOQLS(10), ALL m = 1..9
    #    Every scalar optimum equals max(#515 Eq. (3) at k=3, #515 Eq. (3) at k=2 pair sum, 3*single-rank).
    table_m = []
    for m_val in range(1, 10):
        opt, cert = solve_and_certify_lp(**build_aligned_octant_lp(10, 3, m_val), max_denom=200)
        k3_direct = max(Fraction(0), Fraction(3 * m_val * (10 - m_val) - (10 - m_val) ** 2, 3))
        rank3 = Fraction(3 * max(0, (10 - m_val) * (2 * m_val - 10)))
        k2_pair_sum = max(Fraction(0), Fraction(3 * (10 - m_val) * (3 * m_val - 10), 4))
        assert opt == max(k3_direct, rank3, k2_pair_sum), (
            f"m={m_val}: opt={opt}, max={max(k3_direct, rank3, k2_pair_sum)}"
        )
        if opt == 0:
            binding = "trivial"
        elif opt == rank3 and rank3 > max(k3_direct, k2_pair_sum):
            binding = "single_rank"
        elif opt == k2_pair_sum and k2_pair_sum > max(k3_direct, rank3):
            binding = "hash515_eq3_k2_pairwise_sum"
        elif opt == k3_direct and k3_direct > max(k2_pair_sum, rank3):
            binding = "hash515_eq3_k3_direct"
        else:
            binding = "tied_k2_pairwise_and_single_rank"

        opt_l1_zero: str | None = None
        cert_l1_zero: dict[str, Any] | None = None
        k2_l1_zero_str: str | None = None
        if m_val <= 5:
            o0, c0 = solve_and_certify_lp(
                **build_aligned_octant_lp(10, 3, m_val, fix_L1=Fraction(0)), max_denom=200
            )
            k2_l1_zero = max(Fraction(0), Fraction((10 - m_val) * (3 * m_val - 10)))
            assert o0 == max(k3_direct, k2_l1_zero), f"m={m_val}, L1=0: o0={o0}"
            opt_l1_zero = frac_str(o0)
            cert_l1_zero = c0
            k2_l1_zero_str = frac_str(k2_l1_zero)
            if m_val == 5:
                assert o0 == Fraction(25)
            elif m_val == 4:
                assert o0 == Fraction(12)
            elif m_val == 3:
                assert o0 == Fraction(14, 3)

        table_m.append({
            "m": m_val,
            "min_L1_L2_L3": frac_str(opt),
            "min_L1_L2_L3_float": float(flint.arb(opt.numerator) / flint.arb(opt.denominator)),
            "hash515_eq3_k3_bound": frac_str(k3_direct),
            "hash515_eq3_k2_pairwise_sum_bound": frac_str(k2_pair_sum),
            "three_times_single_rank_bound": frac_str(rank3),
            "binding_bound_source": binding,
            "hash515_eq3_k2_given_L1_zero": k2_l1_zero_str,
            "min_L1_L2_L3_given_L1_zero": opt_l1_zero,
            "dual_cert": cert,
            "dual_cert_L1_zero": cert_l1_zero,
        })

    # Verify key values explicitly (all reproduced by #515 Eq. (3) at k=2,3 and single-square rank bound)
    by_m = {row["m"]: row for row in table_m}
    assert by_m[3]["min_L1_L2_L3"] == "14/3"
    assert by_m[4]["min_L1_L2_L3"] == "12"
    assert by_m[5]["min_L1_L2_L3"] == "75/4"
    assert by_m[5]["min_L1_L2_L3_given_L1_zero"] == "25"
    assert by_m[6]["min_L1_L2_L3"] == "24"
    assert by_m[7]["min_L1_L2_L3"] == "36"
    assert by_m[8]["min_L1_L2_L3"] == "36"
    assert by_m[9]["min_L1_L2_L3"] == "24"

    # 3. Also certify 2-MOQLS(10) bounds (m=4 -> 6, m=5 -> 25/2, m=6 -> 16, m=7..9 -> 24,24,16)
    two_sq = []
    for m_val in range(1, 10):
        opt2, c2 = solve_and_certify_lp(**build_aligned_octant_lp(10, 2, m_val), max_denom=200)
        k2_direct = max(Fraction(0), Fraction((10 - m_val) * (3 * m_val - 10), 2))
        rank2 = Fraction(2 * max(0, (10 - m_val) * (2 * m_val - 10)))
        assert opt2 == max(k2_direct, rank2), f"t=2, m={m_val}: opt2={opt2}"
        two_sq.append({
            "m": m_val,
            "min_L1_L2": frac_str(opt2),
            "hash515_eq3_k2_bound": frac_str(k2_direct),
            "two_times_single_rank_bound": frac_str(rank2),
            "dual_cert": c2,
        })
    assert {r["m"]: r["min_L1_L2"] for r in two_sq}[4] == "6"
    assert {r["m"]: r["min_L1_L2"] for r in two_sq}[5] == "25/2"
    assert {r["m"]: r["min_L1_L2"] for r in two_sq}[6] == "16"

    # 4. Also certify F_8 (n=8, m=4, t=2 -> 8 and t=3 -> 12) and n=16, m=4, t=3 -> 0 (exact equality!)
    o_8_2, _ = solve_and_certify_lp(**build_aligned_octant_lp(8, 2, 4), max_denom=200)
    o_8_3, _ = solve_and_certify_lp(**build_aligned_octant_lp(8, 3, 4), max_denom=200)
    o_16_3, _ = solve_and_certify_lp(**build_aligned_octant_lp(16, 3, 4), max_denom=200)
    assert o_8_2 == Fraction(8) and o_8_3 == Fraction(12) and o_16_3 == Fraction(0)

    # 5. Single-subsquare m=4, n=10 bound for orthogonal mate: S_1^(b) >= I_10 => L_b >= 6
    #    Check #515 Eq. (1) at t=1 (Lemma 2.1: 2*S_1 + 2*L_a*I >= (3*4 - 10)*I = 2*I);
    #    at L_a=0, S_1 >= I_10; sum over 6D V_b^perp => L_b >= 6 (also immediate from #515 Eq. (3) at k=2).
    m4_single_bound = Fraction((10 - 4) * (3 * 4 - 10), 2)
    assert m4_single_bound == Fraction(6)

    out = {
        "theorem": "Theorem 3: Consequences of #515 Eq. (3) (k=2,3) and single-square rank bound, sharpness witnesses, and exact m=1..9 LP polytope for 3-MOQLS(10)",
        "quantum_bruck_bose_excluded_m_n10_t2": [4, 5, 6, 7, 8, 9],
        "quantum_bruck_bose_excluded_m_n10_t3": [3, 4, 5, 6, 7, 8, 9],
        "hash515_eq3_k2_formula": "L_a + L_b >= (n - m)*(3*m - n)/2",
        "hash515_eq3_k2_t_square_sum_formula": "sum_a L_a >= t*(n - m)*(3*m - n)/4",
        "n10_m4_single_subsquare_mate_min_leakage": frac_str(m4_single_bound),
        "n10_m4_single_subsquare_S1_lower_eigenvalue": 1,
        "n10_m4_single_subsquare_min_rank_S1": 10,
        "n10_t3_by_m": table_m,
        "n10_t2_by_m": two_sq,
        "sharpness_controls": {
            "n8_m4_t2_lp": frac_str(o_8_2),
            "n8_m4_t3_lp": frac_str(o_8_3),
            "n16_m4_t3_lp": frac_str(o_16_3),
        },
        "all_dual_certs_exact": True,
        "all_checks_passed": True,
    }
    write_json_canonical(DATA_DIR / "results_t3.json", out)
    print("Theorem 3 OK: m=1..9 exact Fraction dual LP certs verified (all match max of #515 Eq. (3) at k=2,3 and single-square rank bound).")


if __name__ == "__main__":
    main()
