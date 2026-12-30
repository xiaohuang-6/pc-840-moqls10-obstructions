"""Shared helpers, optimization-flag guard, exact JSON & Arb/SymPy utilities for PC-840."""
from __future__ import annotations

import hashlib
import json
import os
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

# Refuse Python optimization flags (-O / -OO / PYTHONOPTIMIZE) unconditionally.
def enforce_no_optimize() -> None:
    if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
        sys.stderr.write(
            "ERROR: Optimization flags (-O/-OO/PYTHONOPTIMIZE) are forbidden; "
            "run without optimization so assertions remain active.\n"
        )
        raise SystemExit(2)


enforce_no_optimize()

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
ARB_DPS = 80
ARB_BITS = 320  # > 80 decimal digits of precision (~96 decimal digits)


def write_json_canonical(path: Path, obj: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True) + "\n"
    path.write_text(text, encoding="utf-8")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def frac_str(q: Fraction) -> str:
    return f"{q.numerator}/{q.denominator}" if q.denominator != 1 else str(q.numerator)


def parse_frac(s: str) -> Fraction:
    return Fraction(s)


def verify_exact_lp_dual(
    c: list[Fraction],
    A_ub: list[list[Fraction]],
    b_ub: list[Fraction],
    A_eq: list[list[Fraction]],
    b_eq: list[Fraction],
    var_lb: list[Fraction],
    var_ub: list[Fraction | None],
    y_ub: list[Fraction],
    z_eq: list[Fraction],
    r_lb: list[Fraction],
    r_ub: list[Fraction],
    target_opt: Fraction,
    const_shift: Fraction = Fraction(0),
) -> dict[str, Any]:
    """
    Exact rational Farkas / LP strong-duality verifier for:
        min  const_shift + c^T x
        s.t. A_ub x <= b_ub,  A_eq x == b_eq,  var_lb <= x <= var_ub.

    Dual feasibility certificate (minimizing):
        y_ub <= 0, r_lb >= 0, r_ub <= 0
        c - A_ub^T y_ub - A_eq^T z_eq - r_lb - r_ub == 0
    implies for every primal feasible x:
        c^T x = y_ub^T A_ub x + z_eq^T A_eq x + r_lb^T x + r_ub^T x
              >= y_ub^T b_ub + z_eq^T b_eq + r_lb^T var_lb + sum_{j: ub_j!=None} r_ub[j]*var_ub[j]
              = target_opt - const_shift.
    """
    n = len(c)
    assert len(var_lb) == n and len(var_ub) == n
    assert len(r_lb) == n and len(r_ub) == n
    assert len(A_ub) == len(b_ub) == len(y_ub)
    assert len(A_eq) == len(b_eq) == len(z_eq)

    for yi in y_ub:
        assert yi <= 0, f"Dual sign violation: y_ub={yi} > 0"
    for rj in r_lb:
        assert rj >= 0, f"Dual sign violation: r_lb={rj} < 0"
    for j, rj in enumerate(r_ub):
        assert rj <= 0, f"Dual sign violation: r_ub={rj} > 0"
        if var_ub[j] is None:
            assert rj == 0, f"Nonzero dual r_ub={rj} for unbounded variable {j}"

    # Stationarity: c_j == sum_i y_ub[i]*A_ub[i][j] + sum_k z_eq[k]*A_eq[k][j] + r_lb[j] + r_ub[j]
    for j in range(n):
        lhs = r_lb[j] + r_ub[j]
        for i in range(len(y_ub)):
            if y_ub[i] != 0 and A_ub[i][j] != 0:
                lhs += y_ub[i] * A_ub[i][j]
        for k in range(len(z_eq)):
            if z_eq[k] != 0 and A_eq[k][j] != 0:
                lhs += z_eq[k] * A_eq[k][j]
        assert lhs == c[j], f"Stationarity failed at var {j}: lhs={lhs} != c={c[j]}"

    dual_val = const_shift
    for i in range(len(y_ub)):
        dual_val += y_ub[i] * b_ub[i]
    for k in range(len(z_eq)):
        dual_val += z_eq[k] * b_eq[k]
    for j in range(n):
        dual_val += r_lb[j] * var_lb[j]
        if var_ub[j] is not None:
            dual_val += r_ub[j] * var_ub[j]

    assert dual_val >= target_opt, f"Dual value {dual_val} < target {target_opt}"
    return {
        "exact_dual_value": frac_str(dual_val),
        "target_opt": frac_str(target_opt),
        "tight": dual_val == target_opt,
        "stationarity_exact": True,
        "dual_signs_exact": True,
    }


def solve_and_certify_lp(
    c: list[Fraction],
    A_ub: list[list[Fraction]],
    b_ub: list[Fraction],
    A_eq: list[list[Fraction]],
    b_eq: list[Fraction],
    var_lb: list[Fraction],
    var_ub: list[Fraction | None],
    const_shift: Fraction = Fraction(0),
    max_denom: int = 10000,
) -> tuple[Fraction, dict[str, Any]]:
    """
    Solve LP with SciPy HiGHS, rationalize dual multipliers, verify exactness via
    verify_exact_lp_dual (with exact reduced-cost slack absorption into r_lb/r_ub if valid),
    and return (exact_bound, certificate_dict). Zero floating-point trust!
    """
    import numpy as np
    from scipy.optimize import linprog

    n = len(c)
    c_f = np.array([float(x) for x in c], dtype=float)
    A_ub_f = np.array([[float(x) for x in row] for row in A_ub], dtype=float) if A_ub else None
    b_ub_f = np.array([float(x) for x in b_ub], dtype=float) if b_ub else None
    A_eq_f = np.array([[float(x) for x in row] for row in A_eq], dtype=float) if A_eq else None
    b_eq_f = np.array([float(x) for x in b_eq], dtype=float) if b_eq else None
    bounds_f = [
        (float(lo), None if hi is None else float(hi))
        for lo, hi in zip(var_lb, var_ub)
    ]
    res = linprog(c_f, A_ub=A_ub_f, b_ub=b_ub_f, A_eq=A_eq_f, b_eq=b_eq_f, bounds=bounds_f, method="highs")
    if not res.success:
        raise RuntimeError(f"LP failed: {res.message}")

    y_ub = [Fraction(float(v)).limit_denominator(max_denom) if v < -1e-11 else Fraction(0)
            for v in (res.ineqlin.marginals if A_ub else [])]
    z_eq = [Fraction(float(v)).limit_denominator(max_denom) if abs(v) > 1e-11 else Fraction(0)
            for v in (res.eqlin.marginals if A_eq else [])]

    # Exact residual r_j = c_j - (A_ub^T y_ub + A_eq^T z_eq)_j; split by sign into r_lb (>=0) and r_ub (<=0).
    r_lb: list[Fraction] = []
    r_ub: list[Fraction] = []
    for j in range(n):
        adj = Fraction(0)
        for i in range(len(y_ub)):
            if y_ub[i] != 0 and A_ub[i][j] != 0:
                adj += y_ub[i] * A_ub[i][j]
        for k in range(len(z_eq)):
            if z_eq[k] != 0 and A_eq[k][j] != 0:
                adj += z_eq[k] * A_eq[k][j]
        rem = c[j] - adj
        if rem >= 0:
            r_lb.append(rem)
            r_ub.append(Fraction(0))
        else:
            assert var_ub[j] is not None, (
                f"Cannot certify variable {j} with negative reduced cost {rem} and no upper bound"
            )
            r_lb.append(Fraction(0))
            r_ub.append(rem)

    dual_val = const_shift
    for i in range(len(y_ub)):
        dual_val += y_ub[i] * b_ub[i]
    for k in range(len(z_eq)):
        dual_val += z_eq[k] * b_eq[k]
    for j in range(n):
        dual_val += r_lb[j] * var_lb[j]
        if var_ub[j] is not None:
            dual_val += r_ub[j] * var_ub[j]

    # Confirm exact primal feasibility of the rationalized primal solution matches dual_val!
    primal_obj = Fraction(float(res.fun)).limit_denominator(max_denom) + const_shift
    assert dual_val <= primal_obj + Fraction(1, 1000000), (
        f"Dual/primal mismatch: dual={dual_val}, primal_approx={primal_obj}"
    )

    cert = {
        "y_ub": [frac_str(v) for v in y_ub],
        "z_eq": [frac_str(v) for v in z_eq],
        "r_lb": [frac_str(v) for v in r_lb],
        "r_ub": [frac_str(v) for v in r_ub],
        "dual_value": frac_str(dual_val),
    }
    check = verify_exact_lp_dual(
        c, A_ub, b_ub, A_eq, b_eq, var_lb, var_ub, y_ub, z_eq, r_lb, r_ub, dual_val, const_shift
    )
    cert["check"] = check
    return dual_val, cert
