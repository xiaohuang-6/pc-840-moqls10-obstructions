# PC-840 Partial Result: Structural Obstructions, Unaligned Subsquare Exclusions, Spectral Leakage Polytopes, and Robust Quantum Mann Bounds for `3-MOQLS(10)`

This repository contains self-contained proofs, exact rational (`fractions.Fraction`) dual LP certificates, 80-dps `python-flint` Arb interval certifications, SymPy symbolic derivations, an independent zero-warning ISO C++17 cross-check (`-std=c++17 -O2 -Wall -Wextra -Werror`), a dynamic primary-source PDF audit, and a `39`-test adversarial tamper suite for a **partial result** on OpenRSI Physics Commons problem **[PC-840](https://openrsi.foundation/openrsi-physics/#commons/p/PC-840)** (*Do three mutually orthogonal quantum Latin squares of order ten exist?*).

**Scope:** Unrestricted existence of `3-MOQLS(10)` remains **open**. No PDFs, `.tex` sources, or official benchmark files are redistributed.

## Headline Results

1. **Theorem 1 (Support-packing, quartic energy & ray-overlap floor):** For any `3-MOQLS(10)`, every cell $c$ and row $i \neq r(c)$ satisfies $\sum_{a=1}^3 s^{(a)}_{c,i} \le 9$, $\max_{a,j} |\langle q^{(a)}_c \mid q^{(a)}_{(i,j)}\rangle|^2 \ge 1/3$ ($\ge 1/4$ if one square classical; $\ge 1/7$ for `2-RQLS(10)`), and $\sum_{a=1}^3 \mathrm{Tr}(M_a^2) \ge 1200$ (avg $\ge 400$ vs. single-square Welch 2-design floor $2000/11$, ratio $11/5 = 2.20$). Also $\sum_a u_a(c) \le (n-1)(n-1-t)$, $u_a(c) \neq 1$, and any hypothetical `7-MOQLS(10)` must contain an entry of exact support weight $3$ in every standard-form basis.
2. **Theorem 2 (Unaligned subsquare exclusion & overlap atlas):** For every odd $m \ge 3$ ($n = 2m$, incl. $n = 6, 10, 14, \dots$), **no** `2-MOQLS(2m)` (hence no `3-MOQLS(10)`) contains any pair of (aligned or completely unaligned) $m \times m$ quantum subsquares; quantitatively $L_1 + L_2 \ge |(m-2r)(m-2c)|/2 \ge 1/2$ ($L_1 + L_2 + L_3 \ge 3/4$ for `3-MOQLS(10)`). Exact rational dual LP certificates cover all $102$ overlap pairs for $(m_1, m_2) \in \{(5,5), (5,4), (4,4), (5,3)\}$ at $n = 10$ (excluding `36/36`, `12/25`, `5/25`, and `4/16` pairs, including nontrivial bounds `6` at $(5,4)@(4,0)$ and `3` at $(4,4)@(4,3)$).
3. **Theorem 3 (Consequences of `#515` Eq. (3), single-square rank bound, sharpness witnesses, & complete $m = 1..9$ leakage polytope):** Because `#515` Eq. (3) holds for any $k \ge 2$ squares, applying it at $k = t$ and $k = 2$ together with the single-square rank bound $L_a \ge \max(0, (n-m)(2m-n))$ directly yields $(t+1)m \le n$ (at $k=t, L=0$) and **every entry** of the exact-rational dual-LP-certified $m = 1..9$ ($t = 3$), $m = 1..5$ ($t = 3, L_1 = 0$), and $m = 1..9$ ($t = 2$) tables at $n = 10$ — including `14/3` ($m=3$, $k=3$), `12` ($m=4$, $k=3$), **`75/4`** ($m=5$, $k=2$ pair sum), **`25`** ($m=5, L_1=0$, $k=2$ on pairs `(1,2)` and `(1,3)`), and `24, 36, 36, 24` ($m=6..9$, single-square rank bound, tying the $k=2$ pair sum at $m=6$). Our exact dual LP certificates verify zero slack across the 8-octant relaxation, our explicit non-classical `3-MOQLS(16)` attains $(t+1)m = n$ sharply, and exhaustive $\mathbb{F}_8$ scans attain `t=2: 8` and `t=3: 12` sharply.
4. **Theorem 4 (Robust Quantum Mann Theorem):** For $n = 2m$ ($m$ odd), $2L_1 + \sum_{B_1\cup B_2} \delta_{ij} \ge m$ (`5` at $n=10$) against every classical `LS(2m)` in every basis, forbidding classical mates whenever $L_1 < 5/2$ (recovering Mann 1942's $d \ge 3$), bounding every `2-RQLS(10)` quantum square to $L_1 \ge 5/2$ on every $5\times 5$ block, and forcing $\max_{B_1}\|P^{(2)}-P^{(0)}\|_{\mathrm{op}} \ge 1/\sqrt{10}$ ($\|\cdot\|_F \ge 1/\sqrt{5}$) when $L_1 = 0$.
5. **Theorem 5 (`4`-net $\mathbb{F}_2$-relation identity & certified atlas):** Exact operator identity $\sum_{S_0} P_c - \sum_{S_4} P_c = (n - |R|/2)I_n$ (`2 I_{10}` for type `[4,4,4,4]` in `4`-net(10)), Han `(A10, B10)` $\mathbb{F}_2$-rank `37`, 80-dps Arb + ISO C++17 verification of `Han 2-MOQLS(8,10,11)`, `Ball–Simoens Cor. 7 (7, 9, 11, 13, 17)`, `3-MOQLS(16)`, exhaustive `63,504` $5\times 5$ / `44,100` $4\times 4$ / `14,400` $3\times 3$ block scans of Han `2-MOQLS(10)`, and dynamic primary-source PDF audit (`13/13` arXiv PDFs).

## Prior Community Work Credited

- `#515` (Denis Titov, accepted 2026-12-11): aligned $3\times 3$ pair non-extendibility, $1/\sqrt{8}$ neighborhood, Eq. (1) ($t=1$ gives $2S_B^{(b)} \succeq (3m-n)I_n$, extended to $L_a > 0$ in Lemma 2.1), and Eq. (3) for **any** $k \ge 2$ squares (which directly gives $2(L_a+L_b) \ge (n-m)(3m-n)$ at $k=2$, $(t+1)m \le n$ at $k=t, L=0$, `14/3` at $m=3$, `12` at $m=4$, `75/4` at $m=5$ via $k=2$ pair sum, and `25` at $m=5, L_1=0$ via $k=2$ on pairs `(1,2)` and `(1,3)`).
- `#708` (Maksim Krutikov, accepted 2026-12-13) & `#2698` (review): regular-class projector-distance obstruction around the Han pair.
- `#1007` (Haoyang Su, accepted 2026-12-15): exact $\mathbb{Q}(i)$ `3-MOQLS(10)` verifier.
- `#1087` / `#1184` (unaccepted / counterexample review): documented arm-cell multiplicity pitfall.
- `#11203` (Eric·zhou, accepted 2026-12-28): single $5\times 5$ subsquare gives $S_1 = 5I/2$ and `21`/`25`/`26` distinct-ray bounds on a single mate.

## Reproduction

Requirements: Python 3.10+ (`sympy`, `python-flint`, `numpy`, `scipy`), `g++` with C++17 support.

```bash
make all
```

Or step by step:

```bash
make cpp
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/run_all.py
PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/verify_all.py
```

Note: `-O`, `-OO`, and `PYTHONOPTIMIZE=1` are intentionally refused with literal exit code `2` so assertions remain active. Running `scripts/run_all.py` without `--pdf-cache` deterministically reproduces `data/results_t1.json` through `data/results_t5.json`, `data/results_cpp.json`, and `data/manifest.json` while verifying the committed `data/literature_audit.json` dynamically.
