# Proofs for PC-840 Partial Result: Structural Obstructions, Unaligned Subsquare Exclusions, Spectral Leakage Polytopes, and Robust Quantum Mann Bounds for `3-MOQLS(10)`

**Status:** Partial result toward `PC-840` (`PC-000840`). Unrestricted existence of three mutually orthogonal rank-one quantum Latin squares of order ten (`3-MOQLS(10)`) remains **open**.

## Notation

For $a \in \{1,\dots,t\}$, let $Q^{(a)} = (q^{(a)}_{ij})_{0 \le i,j < n}$ be a rank-one quantum Latin square of order $n$ ($\mathrm{QLS}(n)$): each $q^{(a)}_{ij} \in \mathbb{C}^n$ is a unit vector, and each row and column forms an orthonormal basis of $\mathbb{C}^n$. Write $P^{(a)}_{ij} = q^{(a)}_{ij}(q^{(a)}_{ij})^\dagger$ for its rank-one orthogonal projector. Two squares $Q^{(a)}, Q^{(b)}$ are orthogonal if $\{q^{(a)}_{ij} \otimes q^{(b)}_{ij} : 0 \le i,j < n\}$ is an orthonormal basis of $\mathbb{C}^n \otimes \mathbb{C}^n$, equivalently
$$\langle q^{(a)}_c \mid q^{(a)}_d \rangle \langle q^{(b)}_c \mid q^{(b)}_d \rangle = \delta_{cd} \qquad \forall\, c, d \in [n]^2.$$
A family $(Q^{(1)},\dots,Q^{(t)})$ is a $t\text{-}\mathrm{MOQLS}(n)$ if all pairs $a < b$ are orthogonal.

For a cell subset $B = R \times C$ with $|R| = |C| = m$ and an $m$-dimensional subspace $V \subset \mathbb{C}^n$ (orthogonal projector $\Pi_V$), define the **squared subspace leakage** of $Q^{(a)}$ on $(B, V)$ as
$$L_a(B, V) := \sum_{(i,j) \in B} \|\Pi_{V^\perp} q^{(a)}_{ij}\|^2 = m^2 - \mathrm{Tr}\!\left(\Pi_V \sum_{(i,j)\in B} P^{(a)}_{ij}\right) \ge 0.$$
Write $x_a(i,j) := \|\Pi_V q^{(a)}_{ij}\|^2 \in [0, 1]$, $A := (R \times C^c) \cup (R^c \times C)$ (arms), and $E := R^c \times C^c$ (exterior). Because every row and column of $Q^{(a)}$ resolves the identity:
$$\sum_{B} x_a = m^2 - L_a, \qquad \sum_{R\times C^c} x_a = \sum_{R^c\times C} x_a = L_a, \qquad \sum_{A} x_a = 2 L_a, \qquad \sum_{E} x_a = m(n-m) - L_a.$$
Also denote the four quadrant projector sums for square $b$ relative to $(R, C)$ by
$$S_B^{(b)} = \sum_{B} P^{(b)}_{ij}, \qquad S_{RC^c}^{(b)} = \sum_{R\times C^c} P^{(b)}_{ij}, \qquad S_{R^c C}^{(b)} = \sum_{R^c\times C} P^{(b)}_{ij}, \qquad S_E^{(b)} = \sum_{E} P^{(b)}_{ij}.$$
Since $S_B^{(b)} + S_{RC^c}^{(b)} = m I_n$, $S_B^{(b)} + S_{R^c C}^{(b)} = m I_n$, and $S_{RC^c}^{(b)} + S_E^{(b)} = (n - m) I_n$, we obtain the exact identity
$$S_{RC^c}^{(b)} = S_{R^c C}^{(b)} = m I_n - S_B^{(b)}, \qquad S_E^{(b)} = (n - 2m) I_n + S_B^{(b)}. \tag{1}$$

---

## Theorem 1 — Universal Support-Graph Packing, Quartic Frame-Energy Floor, Ray-Overlap Bounds, and Missing-Row Trade-offs

Let $(Q^{(1)},\dots,Q^{(t)})$ be any $t\text{-}\mathrm{MOQLS}(n)$ with $n \ge 2$, $t \ge 1$. For each $a \in [t]$ and $c, d \in [n]^2$, put $W^{(a)}_{cd} := |\langle q^{(a)}_c \mid q^{(a)}_d \rangle|^2$. For a cell $c = (i_0, j_0)$ and row $i \neq i_0$, define the row-support set $D_a(c, i) := \{j \in [n] \setminus \{j_0\} : W^{(a)}_{c,(i,j)} > 0\}$ with $s^{(a)}_{c,i} := |D_a(c,i)|$, and define the total non-orthogonality degree $d_a(c) := |\{d \neq c : W^{(a)}_{cd} > 0\}|$ and edge count $E_a := \sum_{c \in [n]^2} d_a(c)$.

**Claims.**
1. *(Disjoint support packing.)* For every cell $c$ and every row $i \neq r(c)$ (and analogously every column $j \neq c(c)$),
   $$s^{(a)}_{c,i} \ge 1, \qquad \sum_{a=1}^t s^{(a)}_{c,i} \le n - 1, \qquad \sum_{a=1}^t d_a(c) \le (n - 1)^2, \qquad \sum_{a=1}^t E_a \le n^2(n - 1)^2.$$
2. *(Quartic frame-energy and ray-overlap floor.)* For every $c$ and every row $i \neq r(c)$ (and every column $j \neq c(c)$),
   $$\sum_{a=1}^t \sum_{j=0}^{n-1} (W^{(a)}_{c,(i,j)})^2 \ge \sum_{a=1}^t \frac{1}{s^{(a)}_{c,i}} \ge \frac{t^2}{n - 1}, \qquad \max_{a \in [t],\; 0 \le j < n} W^{(a)}_{c,(i,j)} \ge \frac{t}{n - 1}.$$
   With $M_a := \sum_{c \in [n]^2} P^{(a)}_c \otimes P^{(a)}_c$ supported on $\mathrm{Sym}^2(\mathbb{C}^n)$, summing over all $c$ and $i$ yields
   $$\sum_{a=1}^t \mathrm{Tr}(M_a^2) \ge n^2 t(t + 1),$$
   exceeding the single-square projective 2-design Welch floor $2n^3/(n+1)$ (on average across $a$) by factor $(t+1)(n+1)/(2n)$. In particular, for `3-MOQLS(10)`:
   - $\sum_{a=1}^3 \mathrm{Tr}(M_a^2) \ge 1200$ (average $\ge 400$ vs. $2000/11$, exact ratio $11/5 = 2.20$),
   - $\max_{a, j} W^{(a)}_{c,(i,j)} \ge 1/3$ (and $\ge 1/4$ with $\mathrm{Tr}(M_2^2) + \mathrm{Tr}(M_3^2) \ge 650$ if one square is classical; $\ge 1/7$ with $\mathrm{Tr}(M_3^2) \ge 1600/7$ vs. Welch $2000/11$, excess $3600/77$, for any `2-RQLS(10)`).
   - If $t = n - 1$, then $s^{(a)}_{c,i} = 1$ and $W^{(a)}_{cd} = 1$ on all neighbors, giving an immediate proof that every $(n-1)\text{-}\mathrm{MOQLS}(n)$ is classical (recovering Ball & Simoens, arXiv:2603.02334, Theorem 10; cited as Theorem 2 in arXiv:2607.12933).
3. *(Missing-row parity and cardinality trade-offs.)* Let $m_a(c)$ be the multiplicity of ray $[q^{(a)}_c]$ in $Q^{(a)}$, and let $u_a(c) := n - m_a(c)$ be the number of rows missing $[q^{(a)}_c]$. Then $u_a(c) \neq 1$ (either $0$ or $\ge 2$), and
   $$\sum_{a=1}^t u_a(c) \le (n - 1)(n - 1 - t), \qquad \sum_{a=1}^t m_a(c) \ge t(2n - 1) - (n - 1)^2.$$
   If $k$ of the $t$ squares have maximal cardinality $c_a = n^2$ (so $u_a(c) = n - 1$), then $t + k \le n - 1$. For `3-MOQLS(10)` with two maximal-cardinality squares ($E_1, E_2 \ge 1800$), $E_3 \le 4500$ and the Cauchy–Schwarz floor $\mathrm{Tr}(M_a^2) \ge 100 + 810000/E_a$ gives $\mathrm{Tr}(M_3^2) \ge 280$ (exceeding Welch $2000/11$ by $1080/11$); moreover, if two squares satisfy $E_1, E_2 \le 1800$ (e.g., classical squares $E_a = 900$, or uniform support-weight-$2$ maximal-cardinality squares $E_a = 1800$), convexity and monotonicity of $1/E_1 + 1/E_2 + 1/(8100 - E_1 - E_2)$ on $[900, 1800]^2$ force $\sum_{a=1}^3 \mathrm{Tr}(M_a^2) \ge 1380$ (attained at $E_1 = E_2 = 1800, E_3 = 4500$). For `5-MOQLS(10)`, $\sum_{a=1}^5 m_a(c) \ge 14$ (ruling out five maximal-cardinality squares). For `7-MOQLS(10)`, $\sum_{a=1}^7 u_a(c) \le 18$ ($\sum m_a(c) \ge 52$), and combining Ball & Simoens (arXiv:2607.12933) Lemma 10 with Shrikhande (1961) and Lam (1991) shows any hypothetical `7-MOQLS(10)` must contain an entry of exact support weight $3$ in every standard-form orthonormal basis.

**Proof.**
1. Since column $j_0$ is orthonormal, $W^{(a)}_{c,(i,j_0)} = 0$ for all $a$. Row $i$ is orthonormal, so $\sum_{j \in D_a(c,i)} W^{(a)}_{c,(i,j)} = 1$, forcing $s^{(a)}_{c,i} \ge 1$. Pairwise orthogonality gives $W^{(a)}_{c,(i,j)} W^{(b)}_{c,(i,j)} = 0$ for $a \neq b$, so the $t$ sets $D_a(c,i)$ are pairwise disjoint subsets of $[n] \setminus \{j_0\}$ (size $n - 1$). Summing gives $\sum_a s^{(a)}_{c,i} \le n - 1$; summing over $i \neq i_0$ gives $\sum_a d_a(c) \le (n-1)^2$; summing over $c \in [n]^2$ gives $\sum_a E_a \le n^2(n-1)^2$.
2. By Cauchy–Schwarz on each $a$, $\sum_{j \in D_a(c,i)} (W^{(a)}_{c,(i,j)})^2 \ge 1/s^{(a)}_{c,i}$. A second Cauchy–Schwarz yields $\sum_a 1/s^{(a)}_{c,i} \ge t^2 / \sum_a s^{(a)}_{c,i} \ge t^2/(n-1)$. Because $\sum_{a,j} W^{(a)}_{c,(i,j)} = t$, the maximum term is at least $t/(n-1)$. If $r$ squares are classical ($s^{(a)}_{c,i} = 1$), the remaining $t - r$ squares have support sum at most $n - 1 - r$, yielding max overlap $\ge 1/(n-1-r)$ and quartic sum $\ge r + (t-r)^2/(n-1-r)$. Finally, $\mathrm{Tr}(M_a^2) = \sum_{c,d} (W^{(a)}_{cd})^2$; the $n^2$ diagonal terms ($i = r(c)$) contribute $t n^2$, and the $n^2(n-1)$ pairs $(c, i \neq r(c))$ contribute at least $n^2 t^2$, giving $n^2 t(t+1)$. For a single square, $\mathrm{Tr}(M_a) = n^2$ and $\mathrm{rank}(M_a) \le \dim\mathrm{Sym}^2(\mathbb{C}^n) = n(n+1)/2$, giving $\mathrm{Tr}(M_a^2) \ge 2n^3/(n+1)$. If $t = n - 1$, $s^{(a)}_{c,i} = 1$ for all $a,c,i$, forcing every $W^{(a)}_{c,(i,j)} \in \{0, 1\}$, so every square is classical.
3. If $[q]$ appears in $n - 1$ distinct rows (missing row $i_0$) and $n - 1$ distinct columns (missing column $j_0$), then in row $i_0$ all $n - 1$ entries $(i_0, j)$ with $j \neq j_0$ share a column with a copy of $[q]$ and are therefore orthogonal to $q$. Since row $i_0$ is an orthonormal basis of $\mathbb{C}^n$, $[q_{i_0,j_0}] = [q]$, contradicting $u = 1$. Next, $s^{(a)}_{c,i} = 1$ iff $[q^{(a)}_c]$ repeats in row $i$; thus $u_a(c) = |\{i \neq r(c) : s^{(a)}_{c,i} \ge 2\}|$, so $d_a(c) \ge (n-1-u_a(c)) + 2u_a(c) = n - 1 + u_a(c)$. Summing over $a$ gives $\sum_a u_a(c) \le (n-1)^2 - t(n-1) = (n-1)(n-1-t)$. The `7-MOQLS(10)` remark follows immediately from Ball & Simoens (2026) Theorem 5's setup: in standard form, 7 pairwise disjoint supports inside $9$ off-column coordinates force all weights $\le 3$; if all weights were $\le 2$, Lemma 10 would produce a classical `7-MOLS(10)`, contradicting Shrikhande (1961) + Lam (1991). $\square$

---

## Theorem 2 — Unaligned Subsquare Parity/Trace Obstruction and Overlap-Leakage Atlas

**Lemma 2.1 (Nonzero-Leakage Operator Extension of `#515` Eq. (1) and `#515` Eq. (3) at $k=2$).** For any `2-MOQLS(n)` $(Q^{(a)}, Q^{(b)})$, any $m \times m$ block $B = R \times C$ ($1 \le m \le n-1$), and any $m$-dimensional subspaces $V_a, V_b \subset \mathbb{C}^n$ with leakages $L_a = L_a(B, V_a)$ and $L_b = L_b(B, V_b)$:
$$S_B^{(b)} + L_a I_n \succeq \frac{3m - n}{2} I_n, \qquad 2(L_a + L_b) \ge (n - m)(3m - n). \tag{2}$$

*Attribution and relation to `#515`.* The **second (scalar)** inequality $2(L_a + L_b) \ge (n - m)(3m - n)$ is **directly Eq. (3) of accepted submission `#515`** (Denis Titov), which holds for any $k \ge 2$ mutually orthogonal squares ($\sum_{a=1}^k L_a \ge (n-m)((k+1)m - n)/k$), specialized to $k = 2$. We record its short derivation alongside the first inequality solely for self-containedness; it is a consequence of `#515`, not an improvement over it. The **first (operator)** inequality reduces at $L_a = 0$ to `#515` Eq. (1) specialized to $t = 1$ ($2S_B^{(b)} \succeq (3m-n)I_n$, giving $S_B^{(b)} = \frac{5}{2}I_{10}$ at $n=10, m=5$ as used in accepted `#11203` by Eric·zhou) and extends that operator bound to nonzero leakage $L_a > 0$, providing the pointwise eigenvalue floor $\lambda_{\min}(S_B^{(b)}) \ge \frac{3m-n}{2} - L_a$ used in the unaligned LP relaxations of Theorem 2. (For $L_a > 0$, its scalar trace consequence $2L_b + 2(n-m)L_a \ge (n-m)(3m-n)$ is weaker than `#515` Eq. (3) at $k = 2$ whenever $n - m > 1$.)

*Proof.* Pairwise orthogonality gives $\sum_{c \in [n]^2} x_a(c) P^{(b)}_c = m I_n$ (tracing the first factor against $\Pi_{V_a}$). Splitting into $B \cup E$ and $A$:
$$\mathrm{Tr}\!\left(\Pi_{V_b}(S_B^{(b)} + S_E^{(b)})\right) = \mathrm{Tr}\!\left(\Pi_{V_b}\sum_{B\cup E} x_a P^{(b)}\right) + \mathrm{Tr}\!\left(\Pi_{V_b}\sum_{B\cup E}(1 - x_a) P^{(b)}\right).$$
By (1), the left-hand side equals $2(m^2 - L_b) + m(n - 2m) = mn - 2L_b$. On the right-hand side, $\sum_{B\cup E} x_a P^{(b)} = m I_n - \sum_A x_a P^{(b)} \preceq m I_n$ gives first term $\le m^2$, while $\sum_{B\cup E} (1 - x_a) = L_a + (n-m)^2 - (m(n-m) - L_a) = (n-m)(n-2m) + 2L_a$ bounds the second term (since $0 \preceq \Pi_{V_b} \preceq I_n$ and $P^{(b)}_c \succeq 0$). Hence
$$mn - 2L_b \le m^2 + (n-m)(n-2m) + 2L_a \iff 2(L_a + L_b) \ge (n-m)(3m-n),$$
reproducing `#515` Eq. (3) at $k = 2$.
For the operator lower bound, $x_a \le 1$ on $B \cup E$ and $\sum_A x_a P^{(b)} \preceq (\sum_A x_a) I_n = 2L_a I_n$ give
$$S_B^{(b)} + S_E^{(b)} + 2L_a I_n \succeq \sum_{B\cup E} x_a P^{(b)} + \sum_A x_a P^{(b)} = m I_n.$$
Substituting $S_E^{(b)} = (n - 2m) I_n + S_B^{(b)}$ from (1) gives $2 S_B^{(b)} + 2 L_a I_n \succeq (3m - n) I_n$; dividing by $2$ yields the first claim of (2). $\square$

**Theorem 2 (Unaligned Subsquare Exclusion and Leakage Atlas).**
1. *(Exact half-order unaligned exclusion.)* Let $n = 2m$ with $m \ge 3$ **odd** (including $n = 6, 10, 14, 18, \dots$). **No** `2-MOQLS(2m)` (hence **no** `3-MOQLS(10)`) contains a pair of $m \times m$ quantum subsquares $(R_1 \times C_1, V_1)$ in $Q^{(1)}$ and $(R_2 \times C_2, V_2)$ in $Q^{(2)}$, **even when completely unaligned** (for all $(m+1)^2$ overlap pairs $(r, c) = (|R_1 \cap R_2|, |C_1 \cap C_2|) \in \{0,\dots,m\}^2$).
2. *(Quantitative unaligned bound.)* For every `2-MOQLS(2m)`, every pair of $m \times m$ blocks $(R_1 \times C_1, R_2 \times C_2)$ with overlaps $(r, c)$, and every pair of $m$-dimensional subspaces $(V_1, V_2)$,
   $$L_1 + L_2 \ge \left|rc + (m - r)(m - c) - \frac{m^2}{2}\right| = \frac{|(m - 2r)(m - 2c)|}{2}. \tag{3}$$
   For `n = 10, m = 5`, $L_1 + L_2$ takes lower bounds in $\{1/2, 3/2, 5/2, 9/2, 15/2, 25/2\}$ across all $36$ overlap pairs, so $L_1 + L_2 \ge 1/2$ universally; in any `3-MOQLS(10)`, summing over the three pairs yields $L_1 + L_2 + L_3 \ge 3/4$ for any triple of $5\times 5$ blocks and 5D subspaces.
3. *(Exact overlap atlas at $n = 10$.)* Exact-rational dual LP certificates (`data/results_t2.json`, $102$ certificates verified over $\mathbb{Q}$) prove that in any `2-MOQLS(10)` (hence `3-MOQLS(10)`):
   - $(m_1, m_2) = (5, 5)$: **36 / 36** overlap pairs $(r, c)$ excluded ($L_1 + L_2 \ge 1/2$ minimum, $25/2$ at $(5,5)$ and $(0,0)$).
   - $(m_1, m_2) = (5, 4)$: **12 / 25** overlap pairs excluded (four corners $(r,c) \in \{(0,0),(0,4),(4,0),(4,4)\}$ force $L_1 + L_2 \ge 6$; eight side-adjacent pairs $(0,1),(0,3),(1,0),(1,4),(3,0),(3,4),(4,1),(4,3)$ force $\ge 2$). Note that $(4,0)$ improves the naive trace deficit $10 - 5 = 5$ to $6$ via column-sum capacity in $C_1^c \cap C_2^c$.
   - $(m_1, m_2) = (4, 4)$: **5 / 25** overlap pairs excluded: $(4,4)$ forces $L_1 + L_2 \ge 6$; $(4,0),(0,4)$ force $\ge 4$; $(4,3),(3,4)$ force $\ge 3$ (sharpening the naive $V_2^\perp$ trace deficit $6 - 4 = 2$ to $3$).
   - $(m_1, m_2) = (5, 3)$: **4 / 16** overlap pairs excluded: $(0,0),(0,3),(3,0),(3,3)$ force $L_1 + L_2 \ge 3/2$.

*Proof of (1) and (2).* Let $B_1 = R_1 \times C_1$, $E_1 = R_1^c \times C_1^c$, $B_2 = R_2 \times C_2$, $E_2 = R_2^c \times C_2^c$, and let $T := (B_1 \cup E_1) \cap (B_2 \cup E_2)$. Its cardinality is $|T| = 2\big(rc + (m-r)(m-c)\big)$. By (1) at $n = 2m$, $S_{B_1}^{(2)} = S_{E_1}^{(2)}$ and $\sum_{B_1\cup E_1} (1-x_1) = 2L_1$, $\sum_{A_1} x_1 = 2L_1$. Writing
$$\mathrm{Tr}\!\left(\Pi_{V_2}(S_{B_1}^{(2)} + S_{E_1}^{(2)})\right) - m^2 = \mathrm{Tr}\!\left(\Pi_{V_2}\sum_{B_1\cup E_1}(1-x_1)P^{(2)}\right) - \mathrm{Tr}\!\left(\Pi_{V_2}\sum_{A_1} x_1 P^{(2)}\right),$$
the two nonnegative terms lie in $[0, 2L_1]$, so the difference lies in $[-2L_1, 2L_1]$. Likewise, comparing $\mathrm{Tr}(\Pi_{V_2}(S_{B_1}^{(2)} + S_{E_1}^{(2)})) = \sum_{B_1\cup E_1} x_2$ with $|T|$:
$$\sum_{B_1\cup E_1} x_2 - |T| = \sum_{(B_1\cup E_1)\cap A_2} x_2 - \sum_T (1 - x_2) \in [-2L_2, 2L_2],$$
since $\sum_{A_2} x_2 = 2L_2$ and $\sum_{B_2\cup E_2} (1 - x_2) = 2L_2$. By the triangle inequality,
$$2L_1 + 2L_2 \ge \left|2\big(rc + (m-r)(m-c)\big) - m^2\right| = |(m - 2r)(m - 2c)|.$$
Dividing by $2$ yields (3). When $m$ is odd, both $m - 2r$ and $m - 2c$ are odd integers, so $|(m - 2r)(m - 2c)| \ge 1$ and $L_1 + L_2 \ge 1/2 > 0$, contradicting $L_1 = L_2 = 0$. (3) is also confirmed directly by exact rational Farkas/LP duality certificates on the full 16-region relaxation for all $102$ pairs at $n = 10$ and all $16$ pairs at $n = 6$ (and even-$m$ control $n = 8, m = 4$ gives $0$ at $(r,c)=(2,2)$). $\square$

---

## Theorem 3 — Consequences of `#515` Eq. (3) and Single-Square Rank Bound: Aligned-Subsquare Bound, Sharpness Witnesses, and Exact Dual-LP-Certified $m = 1..9$ Leakage Polytope

Every scalar lower bound in this section — $(t+1)m \le n$, `75/4`, `25`, and **every entry** of the $m = 1..9$ ($t = 3$), $m = 1..5$ ($t = 3, L_1 = 0$), and $m = 1..9$ ($t = 2$) tables — is a direct consequence of `#515` Eq. (3) ($\sum_{a=1}^k L_a \ge \frac{(n-m)((k+1)m-n)}{k}$, which holds for **any** $k \ge 2$ squares) together with the single-square rank bound $L_a \ge \max(0, (n-m)(2m-n))$. None of these scalar entries improves upon `#515` Eq. (3) when $k = 2$ and $k = 3$ are both applied. What Theorem 3 contributes beyond restating those corollaries is: (i) exact rational dual-LP certification showing zero slack above the closed-form maximum across the entire 8-octant relaxation for $m = 1..9$; (ii) an explicit non-classical sharpness witness `3-MOQLS(16)` attaining $(t+1)m = n$; and (iii) exhaustive ISO C++17 sharpness confirmation on $\mathbb{F}_8$ (`n = 8, m = 4`) for both $t = 2$ (`8`) and $t = 3$ (`12`).

1. *(Aligned-subsquare size bound, corollary of `#515` Eq. (3) at $k = t, L = 0$.)* If a $t\text{-}\mathrm{MOQLS}(n)$ ($t \ge 2$) contains an aligned $m \times m$ quantum subsquare ($1 \le m < n$) in all $t$ squares, then $(t + 1) m \le n$.
   - *Proof.* Setting $k = t$ and $L = 0$ in `#515` Eq. (3) immediately gives $0 \ge (n - m)((t+1)m - n)/t$, hence $(t + 1)m \le n$ since $m < n$. (Equivalently, a direct pointwise proof notes that $x_a = 0$ on $A$ and $\sum_E x_a x_b = 0$ force $x_a(c) x_b(c) = 0$ on $E$, so $\sum_{a=1}^t x_a(c) \le 1$ on $E$ and summing over $|E| = (n-m)^2$ gives $tm(n-m) \le (n-m)^2$.) $\square$
   - *Sharpness:* Attained with exact equality by our explicit non-classical `3-MOQLS(16)` (constructed from $\mathbb{F}_{16}$ with aligned $\mathbb{F}_4 \times \mathbb{F}_4$ block rotated by $H_2 \otimes H_2$, verified in 320-bit Arb and ISO C++17).
   - *Consequence for `PC-840`:* No `2-MOQLS(10)` has an aligned $m \times m$ subsquare for $m \in \{4,5,6,7,8,9\}$; no `3-MOQLS(10)` has one for $m \in \{3,4,5,6,7,8,9\}$ (all immediate from `#515`).

2. *(Complete $m = 1..9$ leakage polytope from `#515` Eq. (3) and single-square rank bound.)* Applying `#515` Eq. (3) with $k = 2$ to each of the $\binom{t}{2}$ pairs $(a, b)$ and summing yields
   $$\sum_{a=1}^t L_a \ge \frac{t(n - m)(3m - n)}{4} \qquad \forall\, 1 \le m \le n - 1,$$
   while applying `#515` Eq. (3) directly with $k = t$ yields $\sum_{a=1}^t L_a \ge (n - m)((t+1)m - n)/t$. Combining both specializations of `#515` Eq. (3) with the single-square rank bound $L_a \ge \max(0, (n-m)(2m-n))$ (from $\sum_{R^c\times C} (1-x_a) = m(n-m) - L_a \le (n-m)^2$) reproduces **every single entry** of the exact-rational dual-LP-certified minimum of $L_1 + L_2 + L_3$ for $m \in \{1,\dots,9\}$ at $n = 10$ (`data/results_t3.json`), as well as every entry for $t = 2$ (`0, 0, 0, 6, 25/2, 16, 24, 24, 16`) and $t = 3, L_1 = 0$ (`m = 1..5`):

| $m$ | Exact LP $\min(L_1+L_2+L_3)$ | `#515` Eq. (3) ($k=3$) | `#515` Eq. (3) ($k=2$, pair sum) | $3\times$ single-rank bound | $\min(L_1+L_2+L_3)$ if $L_1=0$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 0 | 0 | 0 | 0 | 0 |
| 2 | 0 | 0 | 0 | 0 | 0 |
| 3 | **14/3** | **14/3** | 0 | 0 | 14/3 |
| 4 | **12** | **12** | 9 | 0 | 12 ($L_2,L_3 \ge 6$) |
| 5 | **75/4** (18.75) | 50/3 (16.67) | **75/4** | 0 | **25** ($L_2,L_3 \ge 25/2$) |
| 6 | **24** | 56/3 | **24** | **24** | infeasible |
| 7 | **36** | 18 | 99/4 | **36** | infeasible |
| 8 | **36** | 44/3 | 21 | **36** | infeasible |
| 9 | **24** | 26/3 | 51/4 | **24** | infeasible |

   - For $m = 3$ and $m = 4$, `#515` Eq. (3) at $k = 3$ attains the exact LP optimum (`14/3` and `12`).
   - For $m = 5$, `#515` Eq. (3) at $k = 2$ (summed over the 3 pairs) gives **`75/4 = 18.75`** (larger than the $k = 3$ specialization `50/3`), and when $L_1 = 0$, applying `#515` Eq. (3) at $k = 2$ to $(Q^{(1)}, Q^{(2)})$ and $(Q^{(1)}, Q^{(3)})$ directly gives $L_2 \ge 25/2$ and $L_3 \ge 25/2$, summing to **`25`**. Both values are therefore consequences of `#515` Eq. (3), and the exact dual LP certificates (`data/results_t3.json`) confirm no tighter bound exists in the 8-octant relaxation. Note also from the dual certificates that unconstrained `75/4` at $m = 5$ is already produced by the 8-octant equality constraints alone (`y_ub = 0`, `8/12` nonzero `z_eq`), whereas the $L_1 = 0$ bound `25` activates the `k = 2` inequality constraints (`2/18` nonzero `y_ub`, `1/13` nonzero `z_eq`).
   - For $m = 6$, `#515` Eq. (3) at $k = 2$ (pair sum) and $3\times$ the single-square rank bound tie at `24`; for $m = 7, 8, 9$, the single-square rank bound (`36, 36, 24`) is tight and renders $L_1 = 0$ infeasible.
   - *Sharpness control:* On $\mathbb{F}_8$ (`n = 8, m = 4`), our exhaustive ISO C++17 scan over all $\binom{8}{4}^2 = 4900$ blocks attains **exact equality** with `#515` Eq. (3) at $k = 2$ for both $t = 2$ ($\min(L_1+L_2) = 8$, `[0, 8]`) and $t = 3$ ($\min(L_1+L_2+L_3) = 12$, `[4, 4, 4]`, matching the $k = 2$ pair sum `12` rather than $k = 3$'s `32/3`).
   - *Single `4x4` subsquare at $n = 10$:* If $Q^{(1)}$ has an exact $4\times 4$ subsquare ($L_1 = 0$), `#515` Eq. (1) at $t = 1$ (equivalently Lemma 2.1 at $L_1 = 0$) yields $S_B^{(b)} \succeq I_{10}$ (so $\mathrm{rank}(S_B^{(b)}) = 10$ and $L_b \ge 6$ for every 4D subspace $V_b$, also immediate from `#515` Eq. (3) at $k = 2, L_1 = 0$, ruling out e.g. $(L_1,L_2,L_3)=(0,2,10)$ even though $2+10=12$).

---

## Theorem 4 — Robust Quantum Mann Theorem

Let $n = 2m$ with $m \ge 3$ odd, let $(Q^{(1)}, Q^{(2)})$ be any `2-MOQLS(2m)`, let $B_1 = R_1 \times C_1$ be any $m \times m$ block ($B_2 = R_1^c \times C_1^c$, $A_1 = (R_1\times C_1^c) \cup (R_1^c\times C_1)$), let $V_1 \subset \mathbb{C}^{2m}$ be any $m$-dimensional subspace with leakage $L_1$, and let $B_0 = (b^{(0)}_{ij})$ be any classical $\mathrm{LS}(2m)$ expressed in any orthonormal basis $\{|e_s\rangle\}_{s=0}^{2m-1}$. Put $\delta_{ij} := 1 - |\langle q^{(2)}_{ij} \mid b^{(0)}_{ij}\rangle|^2 = \frac{1}{2}\|P^{(2)}_{ij} - P^{(0)}_{ij}\|_F^2 = \|P^{(2)}_{ij} - P^{(0)}_{ij}\|_{\mathrm{op}}^2$. Then:
$$2 L_1 + \sum_{(i,j) \in B_1 \cup B_2} \delta_{ij} \ge m \qquad (= 5 \text{ for } n = 10, m = 5). \tag{4}$$

*Proof.* Write $p_s(i,j) := |\langle e_s \mid q^{(2)}_{ij}\rangle|^2$ and $c_s := \sum_{(i,j)\in B_1} \mathbf{1}_{b^{(0)}_{ij}=|e_s\rangle}$. Because $B_0$ is Latin, $c_s + c_s(R_1\times C_1^c) = m = c_s(R_1\times C_1^c) + c_s(B_2)$, so $c_s(B_2) = c_s$, and $\sum_{B_1\cup B_2} \mathbf{1}_{b^{(0)}_{ij}=|e_s\rangle} = 2 c_s$ is even. Orthogonality of $Q^{(1)}, Q^{(2)}$ against $V_1 \otimes \mathrm{span}\{|e_s\rangle\}$ gives $\sum_{[2m]^2} x_1 p_s = m$. Thus
$$|2c_s - m| \le \sum_{B_1\cup B_2} \left|\mathbf{1}_{b^{(0)}_{ij}=|e_s\rangle} - p_s(i,j)\right| + \sum_{B_1\cup B_2} (1 - x_1(i,j)) p_s(i,j) + \sum_{A_1} x_1(i,j) p_s(i,j).$$
Summing over $s = 0, \dots, 2m - 1$: since $m$ is odd and $2c_s$ is even, the LHS is $\ge 2m$. On the RHS, for each cell $(i,j)$ with $b^{(0)}_{ij} = |e_{s_0}\rangle$, $\sum_s |\mathbf{1}_{s=s_0} - p_s| = (1-p_{s_0}) + \sum_{s\neq s_0} p_s = 2\delta_{ij}$; and $\sum_s p_s = 1$ gives $\sum_{B_1\cup B_2}(1-x_1) + \sum_{A_1} x_1 = L_1 + L_1 + 2L_1 = 4L_1$. Thus $2m \le 2\sum_{B_1\cup B_2}\delta_{ij} + 4L_1$, proving (4). $\square$

**Corollaries for `PC-840` ($n=10, m=5$).**
1. No $\mathrm{QLS}(10)$ with leakage $L_1 < 5/2$ on any $5 \times 5$ block admits a classical orthogonal mate (for classical $Q^{(1)}$, $L_1 \in \mathbb{Z}$ gives $L_1 \ge 3$, recovering Mann 1942).
2. In every `2-RQLS(10)` (one quantum square + two classical squares), the quantum square has $L_1 \ge 5/2$ on **every** $5\times 5$ block and **every** 5D subspace.
3. If $Q^{(1)}$ has an exact $5\times 5$ subsquare ($L_1 = 0$), applying $S_{B_1}^{(2)} = S_{B_2}^{(2)} = \frac{5}{2}I_{10}$ separately gives $\sum_{B_1}\delta_{ij} \ge 5/2$ and $\sum_{B_2}\delta_{ij} \ge 5/2$, hence $\max_{B_1}\delta_{ij} \ge 1/10$, i.e., $\max_{B_1}\|P^{(2)} - P^{(0)}\|_{\mathrm{op}} \ge 1/\sqrt{10}$ and $\max_{B_1}\|P^{(2)} - P^{(0)}\|_F \ge 1/\sqrt{5}$ against every classical $\mathrm{LS}(10)$ in every orthonormal basis.

---

## Theorem 5 — `4`-net(10) $\mathbb{F}_2$-Relation Operator Identity & Certified Empirical Atlas

For any classical `2-MOLS(n)` forming a `4`-net$(n)$, let $R$ be an $\mathbb{F}_2$-relation (set of lines meeting every cell in $0, 2$, or $4$ lines, giving partition $S_0, S_2, S_4$). For any quantum third mate $Q$ (`2-RQLS(n)`), summing $\sum_{c\in\ell} P_c = I_n$ over $\ell \in R$ gives $2\sum_{S_2} P_c + 4\sum_{S_4} P_c = |R| I_n$; subtracting half of this from $\sum_{S_0\cup S_2\cup S_4} P_c = n I_n$ yields
$$\sum_{c \in S_0(R)} P_c - \sum_{c \in S_4(R)} P_c = \left(n - \frac{|R|}{2}\right) I_n.$$
For `n = 10`, Bright–Keita–Stevens (arXiv:2509.09633, Prop. 1) show every nontrivial relation is complementable to type $[4,4,4,4]$ ($|R| = 16$), giving $\sum_{S_0} P_c - \sum_{S_4} P_c = 2 I_{10}$, forcing $\lambda_{\min}(\sum_{S_0} P_c) \ge 2$ and $\sum_{d\in S_0} |\langle q_c \mid q_d\rangle|^2 \ge 3$ for every $c \in S_4$. *(Scope note: this linear operator identity follows algebraically from the 40 line constraints and only becomes nontrivial when paired with rank-1 / idempotence constraints $P_c^2 = P_c$, $W_{cd} \in [0, 1]$.)*

All explicit constructions verified in 80-dps `python-flint` Arb (`< 10^{-70}` Gram error) and zero-warning ISO C++17 (`< 10^{-11}` Gram error):
- Han et al. (2025) `2-MOQLS(8)`, `2-MOQLS(10)`, `2-MOQLS(11)` (exact transcriptions from visually inspected PNGs of pp. 10–11);
- Ball & Simoens (2026) Corollary 7: `2-MOQLS(7)`, `3-MOQLS(9)` ($\mathbb{F}_9$), `4-MOQLS(11)`, `5-MOQLS(13)`, `7-MOQLS(17)`;
- Explicit non-classical `3-MOQLS(16)` attaining $n = (t+1)m = 16$ with exact aligned $4\times 4$ quantum subsquare;
- Exhaustive ISO C++17 block scans of Han `2-MOQLS(10)`: all `63,504` $5\times 5$, `44,100` $4\times 4$, and `14,400` $3\times 3$ blocks;
- Classical core `(A10, B10)` of Han et al. has $\mathbb{F}_2$-rank `37` (nullity `3`, zero nontrivial relations) and minimum single $5\times 5$ leakage $\ge 3$ (confirming Theorem 4);
- Classical $\mathbb{F}_8$ (`m=4`) exhaustive attainment (`t=2`: `8`; `t=3`: `12`), $\mathbb{F}_9$ (`m=5`), $\mathbb{F}_4$ (`3-MOLS(4)`), $\mathbb{F}_5$ (`4-MOLS(5)`), and $C_6$ (`0` transversals, Mann control).
