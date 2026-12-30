# Research Log — PC-840 (`3-MOQLS(10)`)

All dates UTC, 2026-12-29.

## 1. Prior Submission & Literature Audit
- Queried live `https://openrsi.foundation/openrsi-physics/commons/p/PC-000840/` and `OpenRSI-Foundation/physics-commons` (`--state all`) across `"PC-840"`, `"PC-000840"`, `"quantum Latin"`, `"MOQLS"`, and `"mutually orthogonal" Latin`.
- Audited all 4 accepted community submissions and related reviews:
  - `#515` (Denis Titov, accepted 2026-12-11) & review `#1417` (Qingyun Qian): aligned $3\times 3$ pair non-extendibility, $1/\sqrt{8}$ neighborhood, `14/3` block bound, Eq. (1) $2S \ge (3m-n)I$.
  - `#708` (Maksim Krutikov, accepted 2026-12-13) & review `#2698` (DelicateNorman): regular-class projector-distance obstruction around the Han pair.
  - `#1007` (Haoyang Su, accepted 2026-12-15) & review `#2528`: exact $\mathbb{Q}(i)$ `3-MOQLS(10)` verifier.
  - `#1087` / `#1184` (unaccepted / counterexample review): arm-cell double-label pitfall avoided here.
  - `#11203` (Eric·zhou, accepted 2026-12-28): single $5\times 5$ subsquare gives $S_1 = 5I/2$ and `21`/`25`/`26` distinct-ray bounds on a single mate.
- Downloaded 13 primary arXiv PDFs into private cache outside `repo/` (zero PDFs or `.tex` redistributed): `2607.12933`, `2507.20154`, `2603.02334`, `2608.29201`, `2609.29070`, `2611.01465`, `2610.17170`, `2509.09633`, `2605.02132`, `2611.16299`, `2606.27758`, `2508.04777`, `1708.05946`.
- Visually inspected rendered PNG pages via Ghostscript (`png16m`): `2507.20154` pp. 10–11 (Theorem 3.7 tables for `2-MOQLS(8, 10, 11)`), `2607.12933` pp. 2 & 7 (Table 2, Problem 17), `2603.02334` p. 12 (§4.4), `2509.09633` p. 16 (Table 1 & results), `2611.01465` p. 29 (Proposition 10.4), and `2608.29201` p. 3 (Lemma 2.2).
- Crossref-verified DOIs: Mann (1942) `10.1214/aoms/1177731539`, Bruck & Ryser (1949) `10.4153/cjm-1949-009-2`, Lam (1991) `10.1080/00029890.1991.12000759`, Musto & Vicary (2016) `10.26421/qic16.15-16-4`, Rather et al. (2022) `10.1103/physrevlett.128.080507`, Ball & Simoens (2026a) `10.1103/hxzf-nmpx`, and Bright–Keita–Stevens (EJC) `10.37236/13960`.

## 2. Novelty Check & Scope Pruning
- Reading `arXiv:2611.01465` Proposition 10.4 prevented rediscovering that Ball & Simoens' Theorem 6 yields at most $\min_i (p_i^{a_i}-1) = 1$ square over $\mathbb{Z}/10\mathbb{Z}$.
- Reading `arXiv:2603.02334` §4.4 confirmed their order-6 proof uses Grassmann dimension counting (`dim<X>+dim<Y>+dim<Z> <= 6`) rather than the half-integer trace identity `Tr(P_{V_2} S_1^{(2)}) = m^2/2` (Theorem 2).
- Confirmed `PC-840` remains strictly **open**; scoped this work as five certified theorems forming a partial result.

## 3. Caught & Fixed Bugs (Before Final Run)
1. **Crossref DOI mismatch:** An initial query tested `10.1080/00029890.1991.11995736` (Protter 1991) instead of Lam (1991); replaced with verified `10.1080/00029890.1991.12000759`.
2. **Han `(A10, B10)` $\mathbb{F}_2$-nullspace slice bug:** Initial quick check sliced `aug[rr, 40:]` instead of `aug[rr, 100:]`; fixed to confirm rank `37`, nullity `3` (trivial relations `[0,10,10,0]`, `[10,10,0,0]`, `[0,10,0,10]`).
3. **Unaligned LP `D` indicator bug:** First exploratory script restricted `D` to `src_hit and dst_hit` rather than `src_hit`, caught immediately by the `n=8, (4,4)` sanity control returning `INFEAS`; fixed to recover `n=8, (4,4)@(2,2) = 0`.
4. **Single-square rank bound formula bug:** First draft wrote `L_a >= m(2m - n)` instead of `(n - m)(2m - n)`, caught immediately by `m = 7, n = 10` infeasibility; fixed and re-verified.
5. **Lemma 2.1 operator-inequality factor of 2 on `L_a`:** Self-audit of `proof.md` caught that `sum_A x_a P^{(b)} <= 2 L_a I_n` gives `2 S_B^{(b)} + 2 L_a I_n >= (3m - n) I_n` (not `+ L_a I_n`); patched `proof.md`, `prove_theorem_2.py`, and `prove_theorem_3.py` prior to Slurm certification. The symmetric spectral floor `2(L_a + L_b) >= (n - m)(3m - n)` was already exact with no factor error.
6. **Scratch notes removed from `proof.md`:** Cleaned two draft parenthetical remarks in Theorem 2's proof into rigorous prose.
7. **`python-flint 0.9.0` API & ball-equality smoke test:** Caught absence of `arb.inv()` (replaced with `flint.arb(1) / ...`) and sound ball-equality semantics of `arb == arb` on inexact intervals (replaced with `.abs_upper() < flint.arb("1e-90")`); also verified `g++ -std=c++17 -O2 -Wall -Wextra -Werror -fsyntax-only` passes with zero warnings.
8. **`python-flint 0.9.0` `arb**2` NaN on zero-straddling ball (caught by Slurm job `64172348`):** On `BallSimoens2026_Cor7_F7_2MOQLS(7)` row `r1=2`, cell `j=6`, `w.imag**2` evaluated to `nan` while `w.imag * w.imag` gave the exact zero-enclosing ball (`[+/- 6.43e-191]`). Replaced all `w.real**2 + w.imag**2` in `prove_theorem_1.py` and `prove_theorem_5.py` with explicit multiplication `wr*wr + wi*wi`.

9. **`results_t5.json` double-run nondeterminism (caught by Slurm job `64173555`):** `prove_theorem_5.py` wrote `"mode": "regenerated"` (with `--pdf-cache`) vs `"mode": "validated_committed"` (without `--pdf-cache`) into `literature_audit_summary`. Fixed to emit deterministic `"audit_mode": audit["audit_mode"]` (`"dynamic_from_pdf_cache"`) in both branches and strengthened the committed-audit validation branch to match `verify_all.py`.
10. **Audit catches during `64173555` triage:**
    - `proof.md` lines 103–105 table typo: corrected pairwise spectral bound for `m = 7, 8, 9` (`n = 10, t = 3`) from `33/2, 7, 17/4` to `99/4, 21, 51/4` (matching `results_t3.json`).
    - `proof.md` line 39 + `prove_theorem_1.py` + `verify_all.py`: fixed convexity direction error — two maximal-cardinality squares (`E_1, E_2 >= 1800`) give `E_3 <= 4500` and `Tr(M_3^2) >= 280` (exceeding Welch `2000/11`), while `sum Tr(M_a^2) >= 1380` holds for `E_1, E_2 <= 1800` (e.g., uniform weight-2 max-card `E_1 = E_2 = 1800` or classical `E_a = 900`), verified symbolically in SymPy.
    - `proof.md` line 36: corrected citation `arXiv:2603.02334, Theorem 2` to `Theorem 10` (cited as Theorem 2 in `arXiv:2607.12933`); line 70: included corner `(0,0)` and all 8 side-adjacent `(5,4)` pairs matching `results_t2.json`.
11. **Vacuous tamper test catch (Slurm job `64184336`):** After passing `DOUBLE-RUN BYTE-IDENTICAL: 8/8 JSON files matched!`, `t3_zeroed_dual_m5` failed to reject because `y_ub` at `m = 5, t = 3` is already all-zero (8-octant equality multipliers `z_eq`, 8/12 nonzero, already prove `75/4` independently of the redundant spectral inequality; `m = 5, L_1 = 0` actively uses `y_ub`, 2/18 nonzero, to prove `25`). Replaced with `t3_zeroed_z_eq_dual_m5` and added `t3_zeroed_y_ub_dual_m5_L1_zero` (`39` tamper tests total), and documented this in `proof.md`.

## 4. Slurm Execution & Verification
- Heavy computation, compilation (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`), double-run byte-identity check, and `39`-test adversarial tamper suite run via Slurm `.sbatch` script `run_pc840.sbatch` (`-A m5446 -C cpu -q shared -t 00:08:00`, initial draft job `64172296` cancelled before start after catching #7; `64172348` caught #8; `64173555` caught #9; `64184336` passed 8/8 double-run and caught #11).
- Final Slurm job `64185947` (packed in `dbgPackG` `64186634`, zero stderr bytes): `DOUBLE-RUN BYTE-IDENTICAL: 8/8 JSON files matched!`, `VERIFICATION OK: manifest (21 files), 102 unaligned + 23 aligned exact dual LP certs, Arb vs ISO C++17 cross-check, dynamic PDF audit (13/13), 39/39 adversarial tamper tests rejected, PYC_COUNT=0.`
- Zero `.pyc` files (`PYTHONDONTWRITEBYTECODE=1` and `-B`); `-O`, `-OO`, `PYTHONOPTIMIZE=1`, and `PYTHONOPTIMIZE=2` all refused with literal exit code `2`.

## 5. Revision 1 (`iter102`, 2026-12-30) — Attribution Fix for `#515` Eq. (3) and Eq. (1)
- Addressed reviewer comment `#issuecomment-8214455417` (`Schuture`) on `OpenRSI-Foundation/physics-commons#14668`:
  - Confirmed that `#515` Eq. (3) holds for **any** $k \ge 2$ mutually orthogonal squares, so $k = 2$ directly gives $2(L_a + L_b) \ge (n - m)(3m - n)$ (Lemma 2.1's scalar inequality), $k = t, L = 0$ directly gives $(t+1)m \le n$, summing $k = 2$ over pairs gives `75/4` at $m = 5, t = 3$, applying $k = 2$ to `(1,2)` and `(1,3)` gives `25` at $m = 5, L_1 = 0$, and combining with the single-square rank bound $L_a \ge \max(0, (n-m)(2m-n))$ reproduces every entry of the $m = 1..9$ ($t = 3$), $m = 1..5$ ($t = 3, L_1 = 0$), and $m = 1..9$ ($t = 2$) tables at $n = 10$.
  - Revised `proof.md` (Lemma 2.1 and Theorem 3), `README.md`, `scripts/prove_theorem_3.py`, and `scripts/verify_all.py` to present all of these scalar bounds as direct consequences of `#515` Eq. (3) and the single-square rank bound; removed all `"Titov-style"`, `"strictly beats"`, and `"+50%"` framing; clarified that Lemma 2.1's operator bound $S_B^{(b)} + L_a I_n \succeq \frac{3m-n}{2} I_n$ extends `#515` Eq. (1) ($t = 1$) to $L_a > 0$; fixed the stale `# Check 2*S_1 + L_a*I` comment in `prove_theorem_3.py` to `2*L_a*I`; renamed misleading `results_t3.json` keys (`titov_style_bound`, `pairwise_spectral_bound`, `strictly_beats_titov_style`) to `hash515_eq3_k3_bound`, `hash515_eq3_k2_pairwise_sum_bound`, `binding_bound_source`, and added exact checks on `k=2,3` and rank formulas for `t=3`, `t=3 (L1=0)`, and `t=2`.
