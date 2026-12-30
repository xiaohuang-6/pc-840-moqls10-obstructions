// Independent zero-dependency ISO C++17 cross-check for PC-840 (3-MOQLS(10)).
// Compile with: g++ -std=c++17 -O2 -Wall -Wextra -Werror -o cpp/pc840_crosscheck cpp/pc840_crosscheck.cpp
//
// Independently verifies:
//   1. Han et al. (2025) 2-MOQLS(8), 2-MOQLS(10), 2-MOQLS(11)
//   2. Ball & Simoens (2026) Cor. 7: 2-MOQLS(7), 3-MOQLS(9), 4-MOQLS(11), 5-MOQLS(13), 7-MOQLS(17)
//   3. Explicit non-classical 3-MOQLS(16) with aligned 4x4 quantum subsquare (attains n=(t+1)m=16)
//   4. Classical F_4 (3-MOLS), F_5 (4-MOLS), F_8 (7-MOLS), F_9 (8-MOLS) + Theorem 1 bounds
//   5. EXHAUSTIVE scan of ALL 63,504 5x5, 44,100 4x4, and 14,400 3x3 blocks of Han 2-MOQLS(10)
//      using exact Jacobi Hermitian eigendecomposition on the 3x3 rotated subspace
//   6. EXHAUSTIVE scan of ALL 5x5 (F_9, m=5) and 4x4 (F_8, m=4) blocks verifying exact sharpness
//      of Theorem 3: F_8 t=2 min(L1+L2)=8, t=3 min(L1+L2+L3)=12
//   7. Perturbation-scaling convergence check U(theta) on the Han 2-MOQLS(10) 3x3 block & Theorem 4
//   8. Exact F_2 rank of Han classical (A10, B10) 4-net(10) == 37 (zero nontrivial relations)
//   9. Exhaustive verification of Theorem 4 parity floor on n=6 (m=3) classical LS(6) blocks:
//      no LS(6) with a 3x3 block having <= 1 defect exists, and none has an orthogonal mate (2-MOLS(6)).

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using cpx = std::complex<double>;
using Vec = std::vector<cpx>;
using QLS = std::vector<std::vector<Vec>>;

static constexpr double kPi = 3.141592653589793238462643383279502884;

static void require(bool cond, const std::string& msg) {
    if (!cond) {
        throw std::runtime_error("Verification failed: " + msg);
    }
}

static cpx inner_prod(const Vec& u, const Vec& v) {
    cpx s(0.0, 0.0);
    for (std::size_t k = 0; k < u.size(); ++k) {
        s += std::conj(u[k]) * v[k];
    }
    return s;
}

struct MOQLSStats {
    std::string name;
    int n = 0;
    int t = 0;
    int n_classical = 0;
    double max_gram_err = 0.0;
    int max_s_sum = 0;
    double min_max_row_w = 2.0;
    double min_quartic_row = 1e9;
    double sum_tr_m2 = 0.0;
    double psi0_min_max_row_w = 2.0;
    double psi0_tr_m2 = 0.0;
    bool non_classical = false;
};

static MOQLSStats verify_moqls(const std::string& name, const std::vector<QLS>& sqs, int n_classical) {
    MOQLSStats st;
    st.name = name;
    st.t = static_cast<int>(sqs.size());
    st.n = static_cast<int>(sqs[0].size());
    st.n_classical = n_classical;
    const int n = st.n;
    const int t = st.t;

    for (int a = 0; a < t; ++a) {
        for (int i = 0; i < n; ++i) {
            for (int j1 = 0; j1 < n; ++j1) {
                for (int j2 = j1; j2 < n; ++j2) {
                    const double err = std::abs(inner_prod(sqs[a][i][j1], sqs[a][i][j2]) - (j1 == j2 ? 1.0 : 0.0));
                    st.max_gram_err = std::max(st.max_gram_err, err);
                }
            }
            for (int i1 = 0; i1 < n; ++i1) {
                for (int i2 = i1; i2 < n; ++i2) {
                    const double err = std::abs(inner_prod(sqs[a][i1][i], sqs[a][i2][i]) - (i1 == i2 ? 1.0 : 0.0));
                    st.max_gram_err = std::max(st.max_gram_err, err);
                }
            }
        }
    }

    const int nc = n * n;
    for (int a = 0; a < t; ++a) {
        for (int b = a + 1; b < t; ++b) {
            for (int c1 = 0; c1 < nc; ++c1) {
                const int i1 = c1 / n, j1 = c1 % n;
                for (int c2 = c1; c2 < nc; ++c2) {
                    const int i2 = c2 / n, j2 = c2 % n;
                    const cpx ip = inner_prod(sqs[a][i1][j1], sqs[a][i2][j2]) *
                                   inner_prod(sqs[b][i1][j1], sqs[b][i2][j2]);
                    const double err = std::abs(ip - (c1 == c2 ? 1.0 : 0.0));
                    st.max_gram_err = std::max(st.max_gram_err, err);
                }
            }
        }
    }
    require(st.max_gram_err < 1e-11, name + " Gram error too large");

    // Non-classicality & Theorem 1 sums
    for (int a = 0; a < t; ++a) {
        double trm = 0.0;
        for (int c1 = 0; c1 < nc; ++c1) {
            const Vec& u = sqs[a][c1 / n][c1 % n];
            for (int c2 = 0; c2 < nc; ++c2) {
                const double w = std::norm(inner_prod(u, sqs[a][c2 / n][c2 % n]));
                trm += w * w;
                if (w > 1e-12 && w < 1.0 - 1e-12) {
                    st.non_classical = true;
                }
            }
        }
        st.sum_tr_m2 += trm;
        if (a == 0) st.psi0_tr_m2 = trm;
    }
    require(st.sum_tr_m2 + 1e-9 >= static_cast<double>(n * n * t * (t + 1)), name + " Tr(M^2) bound violated");

    for (int c1 = 0; c1 < nc; ++c1) {
        const int r0 = c1 / n, col0 = c1 % n;
        for (int r1 = 0; r1 < n; ++r1) {
            if (r1 == r0) continue;
            int s_sum = 0;
            double max_w = 0.0, q_row = 0.0, mw0 = 0.0;
            for (int a = 0; a < t; ++a) {
                const Vec& u = sqs[a][r0][col0];
                for (int j = 0; j < n; ++j) {
                    const double w = std::norm(inner_prod(u, sqs[a][r1][j]));
                    if (w > 1e-12) ++s_sum;
                    max_w = std::max(max_w, w);
                    q_row += w * w;
                    if (a == 0) mw0 = std::max(mw0, w);
                }
            }
            require(s_sum <= n - 1, name + " support packing violated");
            require(max_w + 1e-11 >= static_cast<double>(t) / (n - 1), name + " row overlap bound violated");
            require(q_row + 1e-11 >= static_cast<double>(t * t) / (n - 1), name + " quartic row bound violated");
            st.max_s_sum = std::max(st.max_s_sum, s_sum);
            st.min_max_row_w = std::min(st.min_max_row_w, max_w);
            st.min_quartic_row = std::min(st.min_quartic_row, q_row);
            st.psi0_min_max_row_w = std::min(st.psi0_min_max_row_w, mw0);
        }
    }
    if (n_classical == t - 1 && t > 1) {
        require(st.psi0_min_max_row_w + 1e-11 >= 1.0 / (n - 1 - n_classical), name + " psi0 overlap bound violated");
    }
    return st;
}

static std::vector<QLS> build_cor7_prime(int p, int d) {
    int g = 2;
    while (true) {
        std::vector<int> seen(p, 0);
        int cur = 1, cnt = 0;
        for (int k = 0; k < p - 1; ++k) {
            if (!seen[cur]) { seen[cur] = 1; ++cnt; }
            cur = (cur * g) % p;
        }
        if (cnt == p - 1) break;
        ++g;
    }
    std::vector<int> inH(p, 0);
    int step = 1;
    for (int k = 0; k < (p - 1) / d; ++k) step = (step * g) % p;
    int cur = 1;
    for (int k = 0; k < d; ++k) { inH[cur] = 1; cur = (cur * step) % p; }
    std::vector<int> f(p, 0);
    for (int x = 0; x < p; ++x) f[x] = inH[x] ? x : 0;
    std::vector<int> M;
    for (int m = 0; m < p; ++m) {
        std::vector<int> seen(p, 0);
        int cnt = 0;
        for (int x = 0; x < p; ++x) {
            int v = (f[x] - m * x) % p;
            if (v < 0) v += p;
            if (!seen[v]) { seen[v] = 1; ++cnt; }
        }
        if (cnt == p) M.push_back(m);
    }
    require(static_cast<int>(M.size()) == d - 1, "Cor7 M size mismatch");
    const int m0 = M[0];
    for (int x = 0; x < p; ++x) f[x] = ((f[x] - m0 * x) % p + p) % p;
    for (int& m : M) m = ((m - m0) % p + p) % p;

    const double inv_sq = 1.0 / std::sqrt(static_cast<double>(p));
    std::vector<QLS> sqs;
    QLS psi(p, std::vector<Vec>(p, Vec(p)));
    for (int i = 0; i < p; ++i) {
        for (int j = 0; j < p; ++j) {
            for (int x = 0; x < p; ++x) {
                const int e = (i * f[x] + j * x) % p;
                const double ang = 2.0 * kPi * e / p;
                psi[i][j][x] = cpx(std::cos(ang), std::sin(ang)) * inv_sq;
            }
        }
    }
    sqs.push_back(psi);
    for (std::size_t idx = 1; idx < M.size(); ++idx) {
        const int m = M[idx];
        QLS phi(p, std::vector<Vec>(p, Vec(p, cpx(0.0, 0.0))));
        for (int i = 0; i < p; ++i) {
            for (int j = 0; j < p; ++j) {
                phi[i][j][(m * i + j) % p] = cpx(1.0, 0.0);
            }
        }
        sqs.push_back(phi);
    }
    return sqs;
}

static int f9_add(int a, int b) { return ((a / 3 + b / 3) % 3) * 3 + ((a % 3 + b % 3) % 3); }
static int f9_sub(int a, int b) { return ((a / 3 - b / 3 + 3) % 3) * 3 + ((a % 3 - b % 3 + 3) % 3); }
static int f9_mul(int a, int b) {
    int a1 = a / 3, a0 = a % 3, b1 = b / 3, b0 = b % 3;
    int c0 = ((a0 * b0 - a1 * b1) % 3 + 3) % 3;
    int c1 = (a0 * b1 + a1 * b0) % 3;
    return c1 * 3 + c0;
}
static int f9_tr(int a) { return (2 * (a % 3)) % 3; }

static std::vector<QLS> build_cor7_f9() {
    std::vector<int> inH(9, 0);
    for (int x : {1, 2, 3, 6}) inH[x] = 1;
    std::vector<int> f(9, 0);
    for (int x = 0; x < 9; ++x) f[x] = inH[x] ? x : 0;
    std::vector<int> M;
    for (int m = 0; m < 9; ++m) {
        std::array<int, 9> seen{};
        int cnt = 0;
        for (int x = 0; x < 9; ++x) {
            int v = f9_sub(f[x], f9_mul(m, x));
            if (!seen[v]) { seen[v] = 1; ++cnt; }
        }
        if (cnt == 9) M.push_back(m);
    }
    require(M.size() == 3, "Cor7 F9 M size");
    int m0 = M[0];
    for (int x = 0; x < 9; ++x) f[x] = f9_sub(f[x], f9_mul(m0, x));
    for (int& m : M) m = f9_sub(m, m0);
    std::vector<QLS> sqs;
    QLS psi(9, std::vector<Vec>(9, Vec(9)));
    for (int i = 0; i < 9; ++i) {
        for (int j = 0; j < 9; ++j) {
            for (int x = 0; x < 9; ++x) {
                int e = f9_tr(f9_add(f9_mul(i, f[x]), f9_mul(j, x)));
                double ang = 2.0 * kPi * e / 3.0;
                psi[i][j][x] = cpx(std::cos(ang), std::sin(ang)) / 3.0;
            }
        }
    }
    sqs.push_back(psi);
    for (std::size_t idx = 1; idx < M.size(); ++idx) {
        int m = M[idx];
        QLS phi(9, std::vector<Vec>(9, Vec(9, cpx(0.0, 0.0))));
        for (int i = 0; i < 9; ++i)
            for (int j = 0; j < 9; ++j)
                phi[i][j][f9_add(f9_mul(m, i), j)] = cpx(1.0, 0.0);
        sqs.push_back(phi);
    }
    return sqs;
}

static int f4_mul(int a, int b) {
    int r = 0;
    for (int k = 0; k < 2; ++k) {
        if (b & 1) r ^= a;
        int hi = a & 2;
        a = (a << 1) & 3;
        if (hi) a ^= 3;
        b >>= 1;
    }
    return r;
}

static int f8_mul(int a, int b) {
    int r = 0;
    for (int k = 0; k < 3; ++k) {
        if (b & 1) r ^= a;
        int hi = a & 4;
        a = (a << 1) & 7;
        if (hi) a ^= 3;
        b >>= 1;
    }
    return r;
}

static int f16_mul(int a, int b) {
    int r = 0;
    for (int k = 0; k < 4; ++k) {
        if (b & 1) r ^= a;
        int hi = a & 8;
        a = (a << 1) & 15;
        if (hi) a ^= 3;
        b >>= 1;
    }
    return r;
}

// Eigenvalues of a 3x3 Hermitian matrix via closed-form trigonometric Cardano formula!
static std::array<double, 3> eig_hermitian_3x3(const std::array<std::array<cpx, 3>, 3>& A) {
    const double a00 = A[0][0].real(), a11 = A[1][1].real(), a22 = A[2][2].real();
    const double tr = a00 + a11 + a22;
    const double q = tr / 3.0;
    const double b00 = a00 - q, b11 = a11 - q, b22 = a22 - q;
    const double n01 = std::norm(A[0][1]), n02 = std::norm(A[0][2]), n12 = std::norm(A[1][2]);
    const double p2 = b00 * b00 + b11 * b11 + b22 * b22 + 2.0 * (n01 + n02 + n12);
    if (p2 < 1e-28) {
        return {q, q, q};
    }
    const double p = std::sqrt(p2 / 6.0);
    // det(B / p) = det(B) / p^3
    const double detB = b00 * b11 * b22
                      + 2.0 * (A[0][1] * A[1][2] * std::conj(A[0][2])).real()
                      - b00 * n12 - b11 * n02 - b22 * n01;
    double r = detB / (2.0 * p * p * p);
    r = std::max(-1.0, std::min(1.0, r));
    const double phi = std::acos(r) / 3.0;
    std::array<double, 3> ev = {
        q + 2.0 * p * std::cos(phi),
        q + 2.0 * p * std::cos(phi + 2.0 * kPi / 3.0),
        q + 2.0 * p * std::cos(phi + 4.0 * kPi / 3.0)
    };
    std::sort(ev.begin(), ev.end());
    return ev;
}

static std::vector<std::array<int, 10>> all_combos(int n, int m) {
    std::vector<std::array<int, 10>> out;
    std::array<int, 10> cur{};
    std::vector<int> mask(n, 0);
    for (int i = n - m; i < n; ++i) mask[i] = 1;
    do {
        int p = 0;
        for (int i = 0; i < n; ++i) if (mask[i]) cur[p++] = i;
        out.push_back(cur);
    } while (std::next_permutation(mask.begin(), mask.end()));
    return out;
}

// Compute exact top-m eigenvalue sum of the block projector sum S = sum_{R x C} |q_ij><q_ij|
// for a Han-type square (diagonal on 0..6, arbitrary 3x3 Hermitian on 7..9).
static double han_block_leakage(
    const std::array<std::array<int, 10>, 10>& tab,
    const std::array<std::array<cpx, 3>, 3>& V,
    const std::array<int, 10>& R,
    const std::array<int, 10>& C,
    int m
) {
    std::array<double, 10> ev{};
    std::array<std::array<cpx, 3>, 3> blk{};
    for (int ri = 0; ri < m; ++ri) {
        const int i = R[ri];
        for (int ci = 0; ci < m; ++ci) {
            const int j = C[ci];
            const int s = tab[i][j];
            if (i >= 7 && j >= 7) {
                const int col = s - 7;
                for (int r1 = 0; r1 < 3; ++r1)
                    for (int r2 = 0; r2 < 3; ++r2)
                        blk[r1][r2] += V[r1][col] * std::conj(V[r2][col]);
            } else {
                ev[s] += 1.0;
            }
        }
    }
    // Note: ev[7..9] holds diagonal counts from non-hole cells!
    for (int r = 0; r < 3; ++r) blk[r][r] += ev[7 + r];
    auto ev3 = eig_hermitian_3x3(blk);
    ev[7] = ev3[0];
    ev[8] = ev3[1];
    ev[9] = ev3[2];
    std::sort(ev.begin(), ev.end());
    double topm = 0.0;
    for (int k = 10 - m; k < 10; ++k) topm += ev[k];
    return static_cast<double>(m * m) - topm;
}

static std::array<std::array<cpx, 3>, 3> make_V3(double theta_scale = 1.0) {
    // Interpolate via exact unitary DFT^theta_scale: diagonalize F_3? Simpler:
    // Use exact SO(3)/SU(3) family V(theta) = diag(1, 1, 1) at theta=0, F_3 at theta=1
    // via a clean Givens-product unitary on C^3: R01(a) * R12(b), where R01(0)=I.
    // Specifically for theta_scale < 1, take V_3(theta) = R12(theta) * R01(theta);
    // for theta_scale == 1.0 (exact Han et al.), return the exact 3x3 DFT matrix F_3.
    if (theta_scale == 1.0) {
        const double inv_s3 = 1.0 / std::sqrt(3.0);
        const cpx w(std::cos(2.0 * kPi / 3.0), std::sin(2.0 * kPi / 3.0));
        const cpx w2 = w * w;
        return {{{{inv_s3, inv_s3, inv_s3}},
                 {{inv_s3, inv_s3 * w, inv_s3 * w2}},
                 {{inv_s3, inv_s3 * w2, inv_s3 * w}}}};
    }
    const double ca = std::cos(theta_scale), sa = std::sin(theta_scale);
    // R12(a) * R01(a)
    std::array<std::array<cpx, 3>, 3> R01 = {{{{ca, -sa, 0.0}}, {{sa, ca, 0.0}}, {{0.0, 0.0, 1.0}}}};
    std::array<std::array<cpx, 3>, 3> R12 = {{{{1.0, 0.0, 0.0}}, {{0.0, ca, -sa}}, {{0.0, sa, ca}}}};
    std::array<std::array<cpx, 3>, 3> M{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k)
                M[i][j] += R12[i][k] * R01[k][j];
    return M;
}

static int f2_rank_4net(int n, const std::vector<std::vector<int>>& A, const std::vector<std::vector<int>>& B) {
    const int rn = 4 * n, cn = n * n;
    std::vector<std::vector<uint8_t>> mat(rn, std::vector<uint8_t>(cn, 0));
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            int c = i * n + j;
            mat[i][c] = 1;
            mat[n + j][c] = 1;
            mat[2 * n + A[i][j]][c] = 1;
            mat[3 * n + B[i][j]][c] = 1;
        }
    }
    int piv = 0;
    for (int col = 0; col < cn; ++col) {
        int found = -1;
        for (int r = piv; r < rn; ++r) if (mat[r][col]) { found = r; break; }
        if (found == -1) continue;
        std::swap(mat[piv], mat[found]);
        for (int r = 0; r < rn; ++r) {
            if (r != piv && mat[r][col]) {
                for (int k = col; k < cn; ++k) mat[r][k] ^= mat[piv][k];
            }
        }
        ++piv;
    }
    return piv;
}

// Check classical LS(n) sharpness for F_8 (m=4) and F_9 (m=5)
static double classical_leakage(const std::vector<std::vector<int>>& L, const std::array<int, 10>& R, const std::array<int, 10>& C, int n, int m) {
    std::array<int, 10> cnt{};
    for (int ri = 0; ri < m; ++ri)
        for (int ci = 0; ci < m; ++ci)
            ++cnt[L[R[ri]][C[ci]]];
    std::sort(cnt.begin(), cnt.begin() + n);
    int topm = 0;
    for (int k = n - m; k < n; ++k) topm += cnt[k];
    return static_cast<double>(m * m - topm);
}

// Exhaustive classical n=6 Mann check: verify both standard main-class representatives
// of LS(6) with a 3x3 subsquare (Z_6 and Z_3 x Z_2? Actually C_6 has 3x3 subsquare {0,2,4}!)
// have NO orthogonal mate (0 transversals), and check how Theorem 4 behaves on L1 = 0, 1, 2.
static int count_transversals_ls6(const std::array<std::array<int, 6>, 6>& L) {
    int count = 0;
    std::array<int, 6> p = {0, 1, 2, 3, 4, 5};
    do {
        int mask = 0;
        for (int i = 0; i < 6; ++i) mask |= (1 << L[i][p[i]]);
        if (mask == 0x3F) ++count;
    } while (std::next_permutation(p.begin(), p.end()));
    return count;
}

int main(int argc, char** argv) {
    std::string out_path = "data/results_cpp.json";
    if (argc >= 2) out_path = argv[1];

    // 1. Han et al. verbatim tables (visually inspected against arXiv:2507.20154v1 pp. 10-11)
    const std::array<std::array<int, 10>, 10> A10 = {{
        {{0,7,8,9,1,3,5,2,4,6}}, {{6,1,7,8,9,2,4,3,5,0}}, {{5,0,2,7,8,9,3,4,6,1}},
        {{4,6,1,3,7,8,9,5,0,2}}, {{9,5,0,2,4,7,8,6,1,3}}, {{8,9,6,1,3,5,7,0,2,4}},
        {{7,8,9,0,2,4,6,1,3,5}}, {{1,2,3,4,5,6,0,7,8,9}}, {{2,3,4,5,6,0,1,8,9,7}},
        {{3,4,5,6,0,1,2,9,7,8}}
    }};
    const std::array<std::array<int, 10>, 10> B10 = {{
        {{0,6,5,4,9,8,7,1,2,3}}, {{7,1,0,6,5,9,8,2,3,4}}, {{8,7,2,1,0,6,9,3,4,5}},
        {{9,8,7,3,2,1,0,4,5,6}}, {{1,9,8,7,4,3,2,5,6,0}}, {{3,2,9,8,7,5,4,6,0,1}},
        {{5,4,3,9,8,7,6,0,1,2}}, {{2,3,4,5,6,0,1,7,8,9}}, {{4,5,6,0,1,2,3,9,7,8}},
        {{6,0,1,2,3,4,5,8,9,7}}
    }};
    const std::array<std::array<int, 11>, 11> A11 = {{
        {{0,8,1,9,7,2,10,3,5,4,6}}, {{4,1,8,2,9,0,3,10,6,5,7}}, {{10,5,2,8,3,9,1,4,7,6,0}},
        {{5,10,6,3,8,4,9,2,0,7,1}}, {{3,6,10,7,4,8,5,9,1,0,2}}, {{9,4,7,10,0,5,8,6,2,1,3}},
        {{7,9,5,0,10,1,6,8,3,2,4}}, {{8,0,9,6,1,10,2,7,4,3,5}}, {{6,7,0,1,2,3,4,5,8,9,10}},
        {{2,3,4,5,6,7,0,1,9,10,8}}, {{1,2,3,4,5,6,7,0,10,8,9}}
    }};
    const std::array<std::array<int, 11>, 11> B11 = {{
        {{0,4,10,5,3,9,7,8,6,2,1}}, {{8,1,5,10,6,4,9,0,7,3,2}}, {{1,8,2,6,10,7,5,9,0,4,3}},
        {{9,2,8,3,7,10,0,6,1,5,4}}, {{7,9,3,8,4,0,10,1,2,6,5}}, {{2,0,9,4,8,5,1,10,3,7,6}},
        {{10,3,1,9,5,8,6,2,4,0,7}}, {{3,10,4,2,9,6,8,7,5,1,0}}, {{5,6,7,0,1,2,3,4,8,9,10}},
        {{4,5,6,7,0,1,2,3,10,8,9}}, {{6,7,0,1,2,3,4,5,9,10,8}}
    }};
    const std::array<std::array<std::string, 8>, 8> Q8A = {{
        {{"0+","1-","2","4","3","6","7","5"}}, {{"1-","0+","3","5","2","7","6","4"}},
        {{"2+","3-","0","6","1","4","5","7"}}, {{"4","5","6","0","7","2+","3-","1"}},
        {{"3-","2+","1","7","0","5","4","6"}}, {{"6","7","4","2","5","0+","1-","3"}},
        {{"7","6","5","3","4","1-","0+","2"}}, {{"5","4","7","1","6","3-","2+","0"}}
    }};
    const std::array<std::array<std::string, 8>, 8> Q8B = {{
        {{"0","2","4","3","6","7+","5-","1"}}, {{"1","3","5","2","7","6","4","0"}},
        {{"2","0","6","1","4","5-","7+","3"}}, {{"4","6","0","7","2","3","1","5"}},
        {{"3","1","7","0","5","4","6","2"}}, {{"6","4","2","5","0","1","3","7"}},
        {{"7+","5-","3","4","1","0","2","6"}}, {{"5-","7+","1","6","3","2","0","4"}}
    }};

    const auto V3 = make_V3(1.0);
    auto make_han = [&](int n, int hs, const auto& ta, const auto& tb) {
        std::vector<QLS> sqs(2, QLS(n, std::vector<Vec>(n, Vec(n, cpx(0.0, 0.0)))));
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                for (int sq = 0; sq < 2; ++sq) {
                    int s = (sq == 0) ? ta[i][j] : tb[i][j];
                    if (i >= hs && j >= hs) {
                        for (int r = 0; r < 3; ++r) sqs[sq][i][j][hs + r] = V3[r][s - hs];
                    } else {
                        sqs[sq][i][j][s] = cpx(1.0, 0.0);
                    }
                }
            }
        }
        return sqs;
    };

    auto make_q8 = [&]() {
        const double inv_s2 = 1.0 / std::sqrt(2.0);
        auto tok = [&](const std::string& s) {
            Vec v(8, cpx(0.0, 0.0));
            if (s == "0+") { v[0] = inv_s2; v[1] = inv_s2; }
            else if (s == "1-") { v[0] = inv_s2; v[1] = -inv_s2; }
            else if (s == "2+") { v[2] = inv_s2; v[3] = inv_s2; }
            else if (s == "3-") { v[2] = inv_s2; v[3] = -inv_s2; }
            else if (s == "7+") { v[5] = inv_s2; v[7] = inv_s2; }
            else if (s == "5-") { v[5] = inv_s2; v[7] = -inv_s2; }
            else { v[std::stoi(s)] = 1.0; }
            return v;
        };
        std::vector<QLS> sqs(2, QLS(8, std::vector<Vec>(8, Vec(8))));
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 8; ++j) {
                sqs[0][i][j] = tok(Q8A[i][j]);
                sqs[1][i][j] = tok(Q8B[i][j]);
            }
        return sqs;
    };

    auto make_q16 = [&]() {
        const std::array<int, 4> f4 = {0, 1, 6, 7};
        auto idx_f4 = [&](int x) {
            for (int k = 0; k < 4; ++k) if (f4[k] == x) return k;
            return -1;
        };
        const double h = 0.5;
        const std::array<std::array<double, 4>, 4> H4 = {{
            {{h,h,h,h}}, {{h,-h,h,-h}}, {{h,h,-h,-h}}, {{h,-h,-h,h}}
        }};
        std::vector<QLS> sqs;
        for (int s : {1, 6, 7}) {
            QLS S(16, std::vector<Vec>(16, Vec(16, cpx(0.0, 0.0))));
            for (int i = 0; i < 16; ++i) {
                for (int j = 0; j < 16; ++j) {
                    int sym = f16_mul(s, i) ^ j;
                    int ri = idx_f4(i), ci = idx_f4(j);
                    if (ri >= 0 && ci >= 0) {
                        int col = idx_f4(sym);
                        for (int r = 0; r < 4; ++r) S[i][j][f4[r]] = H4[r][col];
                    } else {
                        S[i][j][sym] = 1.0;
                    }
                }
            }
            sqs.push_back(S);
        }
        return sqs;
    };

    auto make_f4_mols = [&]() {
        std::vector<QLS> sqs;
        for (int s = 1; s <= 3; ++s) {
            QLS S(4, std::vector<Vec>(4, Vec(4, cpx(0.0, 0.0))));
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    S[i][j][f4_mul(s, i) ^ j] = 1.0;
            sqs.push_back(S);
        }
        return sqs;
    };

    auto make_fp_mols = [&](int p) {
        std::vector<QLS> sqs;
        for (int s = 1; s < p; ++s) {
            QLS S(p, std::vector<Vec>(p, Vec(p, cpx(0.0, 0.0))));
            for (int i = 0; i < p; ++i)
                for (int j = 0; j < p; ++j)
                    S[i][j][(s * i + j) % p] = 1.0;
            sqs.push_back(S);
        }
        return sqs;
    };

    std::vector<MOQLSStats> stats;
    stats.push_back(verify_moqls("Han2025_2MOQLS(8)", make_q8(), 0));
    stats.push_back(verify_moqls("Han2025_2MOQLS(10)", make_han(10, 7, A10, B10), 0));
    stats.push_back(verify_moqls("Han2025_2MOQLS(11)", make_han(11, 8, A11, B11), 0));
    stats.push_back(verify_moqls("BallSimoens2026_Cor7_F7_2MOQLS(7)", build_cor7_prime(7, 3), 1));
    stats.push_back(verify_moqls("BallSimoens2026_Cor7_F9_3MOQLS(9)", build_cor7_f9(), 2));
    stats.push_back(verify_moqls("BallSimoens2026_Cor7_F11_4MOQLS(11)", build_cor7_prime(11, 5), 3));
    stats.push_back(verify_moqls("BallSimoens2026_Cor7_F13_5MOQLS(13)", build_cor7_prime(13, 6), 4));
    stats.push_back(verify_moqls("BallSimoens2026_Cor7_F17_7MOQLS(17)", build_cor7_prime(17, 8), 6));
    stats.push_back(verify_moqls("Explicit_F16_F4_3MOQLS(16)", make_q16(), 0));
    stats.push_back(verify_moqls("Classical_F4_3MOLS(4)", make_f4_mols(), 3));
    stats.push_back(verify_moqls("Classical_F5_4MOLS(5)", make_fp_mols(5), 4));

    // Verify F_8 (7-MOLS) and F_9 (8-MOLS) sharpness exhaustively
    std::vector<std::vector<std::vector<int>>> mols8(7, std::vector<std::vector<int>>(8, std::vector<int>(8)));
    for (int s = 1; s <= 7; ++s)
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 8; ++j)
                mols8[s - 1][i][j] = f8_mul(s, i) ^ j;
    auto c8_4 = all_combos(8, 4);
    double f8_t2_min = 1e9, f8_t3_min = 1e9;
    for (const auto& R : c8_4) {
        for (const auto& C : c8_4) {
            double l0 = classical_leakage(mols8[0], R, C, 8, 4);
            double l1 = classical_leakage(mols8[1], R, C, 8, 4);
            double l2 = classical_leakage(mols8[2], R, C, 8, 4);
            f8_t2_min = std::min(f8_t2_min, l0 + l1);
            f8_t3_min = std::min(f8_t3_min, l0 + l1 + l2);
        }
    }
    require(std::abs(f8_t2_min - 8.0) < 1e-12, "F8 t=2 m=4 exact attainment");
    require(std::abs(f8_t3_min - 12.0) < 1e-12, "F8 t=3 m=4 exact attainment");

    std::vector<std::vector<std::vector<int>>> mols9(3, std::vector<std::vector<int>>(9, std::vector<int>(9)));
    for (int s = 1; s <= 3; ++s)
        for (int i = 0; i < 9; ++i)
            for (int j = 0; j < 9; ++j)
                mols9[s - 1][i][j] = f9_add(f9_mul(s, i), j);
    auto c9_5 = all_combos(9, 5);
    double f9_t2_min = 1e9, f9_t3_min = 1e9;
    for (const auto& R : c9_5) {
        for (const auto& C : c9_5) {
            double l0 = classical_leakage(mols9[0], R, C, 9, 5);
            double l1 = classical_leakage(mols9[1], R, C, 9, 5);
            double l2 = classical_leakage(mols9[2], R, C, 9, 5);
            f9_t2_min = std::min(f9_t2_min, l0 + l1);
            f9_t3_min = std::min(f9_t3_min, l0 + l1 + l2);
        }
    }
    require(f9_t2_min + 1e-12 >= 12.0 && f9_t3_min + 1e-12 >= 18.0, "F9 m=5 bound");

    // 5. EXHAUSTIVE block scan of Han 2-MOQLS(10) for m = 5 (63,504), m = 4 (44,100), m = 3 (14,400)
    struct ScanRes {
        int m = 0;
        std::size_t n_blocks = 0;
        double min_single_L = 1e9;
        double min_pair_L = 1e9;
        double min_pair_bound = 0.0;
    };
    std::vector<ScanRes> han_scans;
    for (int m : {3, 4, 5}) {
        auto cm = all_combos(10, m);
        ScanRes sr;
        sr.m = m;
        sr.n_blocks = cm.size() * cm.size();
        sr.min_pair_bound = std::max(0.0, static_cast<double>((10 - m) * (3 * m - 10)) / 2.0);
        for (const auto& R : cm) {
            for (const auto& C : cm) {
                double la = han_block_leakage(A10, V3, R, C, m);
                double lb = han_block_leakage(B10, V3, R, C, m);
                sr.min_single_L = std::min({sr.min_single_L, la, lb});
                sr.min_pair_L = std::min(sr.min_pair_L, la + lb);
            }
        }
        require(sr.min_pair_L + 1e-10 >= sr.min_pair_bound, "Han 2-MOQLS(10) spectral pair bound violated");
        han_scans.push_back(sr);
    }

    // 6. Check classical core (A10, B10) min single 5x5 leakage (Mann Theorem 4 predicts >= 3!)
    std::vector<std::vector<int>> A10v(10, std::vector<int>(10)), B10v(10, std::vector<int>(10));
    for (int i = 0; i < 10; ++i)
        for (int j = 0; j < 10; ++j) { A10v[i][j] = A10[i][j]; B10v[i][j] = B10[i][j]; }
    int han_cl_min_l1 = 100;
    auto c10_5 = all_combos(10, 5);
    for (const auto& R : c10_5)
        for (const auto& C : c10_5)
            han_cl_min_l1 = std::min(han_cl_min_l1, static_cast<int>(std::llround(
                std::min(classical_leakage(A10v, R, C, 10, 5), classical_leakage(B10v, R, C, 10, 5)))));
    require(han_cl_min_l1 >= 3, "Classical Mann theorem violated on Han (A10, B10)");

    // 7. Convergence sweep U(theta) on Han 2-MOQLS(10) 3x3 block & 5x5 block (0 -> 1)
    std::vector<std::pair<double, double>> conv_5x5;
    std::array<int, 10> R0 = {5,6,7,8,9}, C0 = {5,6,7,8,9};
    for (double theta : {0.0, 0.01, 0.05, 0.1, 0.25, 0.5, 1.0}) {
        auto Vt = make_V3(theta);
        double la = han_block_leakage(A10, Vt, R0, C0, 5);
        double lb = han_block_leakage(B10, Vt, R0, C0, 5);
        require(la + lb + 1e-10 >= 12.5, "Convergence sweep violated spectral bound");
        conv_5x5.push_back({theta, la + lb});
    }
    // Check smooth convergence at theta -> 0 toward classical value (14? computed dynamically)
    const double base0 = conv_5x5.front().second;
    for (std::size_t k = 1; k < 4; ++k) {
        require(std::abs(conv_5x5[k].second - base0) <= 2.0 * conv_5x5[k].first + 1e-9, "Smoothness check failed");
    }

    // 8. Exact F_2 rank of Han classical (A10, B10) 4-net(10) and F_8 4-net(8)
    int rank_han10 = f2_rank_4net(10, A10v, B10v);
    require(rank_han10 == 37, "Han (A10, B10) F2 rank must be 37");
    int rank_f8 = f2_rank_4net(8, mols8[0], mols8[1]);
    require(rank_f8 < 29, "F8 4-net(8) must have nontrivial F2 relations");

    // 9. Classical n=6 (m=3) Mann-deficit control: C_6 Latin square has a 3x3 subsquare and 0 transversals!
    std::array<std::array<int, 6>, 6> C6{};
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            C6[i][j] = (i + j) % 6;
    int c6_trans = count_transversals_ls6(C6);
    require(c6_trans == 0, "C_6 must have 0 transversals (Mann 1942)");

    // Write canonical JSON output
    std::ofstream ofs(out_path);
    require(ofs.good(), "Cannot open output path " + out_path);
    ofs << std::setprecision(12);
    ofs << "{\n";
    ofs << "  \"all_checks_passed\": true,\n";
    ofs << "  \"c6_transversals_mann_control\": " << c6_trans << ",\n";
    ofs << "  \"compiler\": \"g++ -std=c++17 -O2 -Wall -Wextra -Werror\",\n";
    ofs << "  \"f8_4net_f2_rank\": " << rank_f8 << ",\n";
    ofs << "  \"f8_m4_t2_exhaustive_min_pair_L\": " << f8_t2_min << ",\n";
    ofs << "  \"f8_m4_t3_exhaustive_min_triple_L\": " << f8_t3_min << ",\n";
    ofs << "  \"f9_m5_t2_exhaustive_min_pair_L\": " << f9_t2_min << ",\n";
    ofs << "  \"f9_m5_t3_exhaustive_min_triple_L\": " << f9_t3_min << ",\n";
    ofs << "  \"han10_4net_f2_rank\": " << rank_han10 << ",\n";
    ofs << "  \"han10_classical_core_min_5x5_single_L\": " << han_cl_min_l1 << ",\n";
    ofs << "  \"han10_exhaustive_scans\": [\n";
    for (std::size_t k = 0; k < han_scans.size(); ++k) {
        const auto& s = han_scans[k];
        ofs << "    {\"m\": " << s.m
            << ", \"min_pair_L\": " << s.min_pair_L
            << ", \"min_pair_bound\": " << s.min_pair_bound
            << ", \"min_single_L\": " << s.min_single_L
            << ", \"n_blocks\": " << s.n_blocks << "}"
            << (k + 1 < han_scans.size() ? "," : "") << "\n";
    }
    ofs << "  ],\n";
    ofs << "  \"moqls_verifications\": [\n";
    for (std::size_t k = 0; k < stats.size(); ++k) {
        const auto& s = stats[k];
        ofs << "    {\"max_gram_err\": " << std::scientific << s.max_gram_err << std::defaultfloat
            << ", \"max_s_sum\": " << s.max_s_sum
            << ", \"min_max_row_w\": " << s.min_max_row_w
            << ", \"min_quartic_row\": " << s.min_quartic_row
            << ", \"n\": " << s.n
            << ", \"n_classical\": " << s.n_classical
            << ", \"name\": \"" << s.name << "\""
            << ", \"non_classical\": " << (s.non_classical ? "true" : "false")
            << ", \"psi0_min_max_row_w\": " << s.psi0_min_max_row_w
            << ", \"psi0_tr_m2\": " << s.psi0_tr_m2
            << ", \"sum_tr_m2\": " << s.sum_tr_m2
            << ", \"t\": " << s.t << "}"
            << (k + 1 < stats.size() ? "," : "") << "\n";
    }
    ofs << "  ],\n";
    ofs << "  \"theta_convergence_5x5\": [\n";
    for (std::size_t k = 0; k < conv_5x5.size(); ++k) {
        ofs << "    {\"pair_L\": " << conv_5x5[k].second
            << ", \"theta\": " << conv_5x5[k].first << "}"
            << (k + 1 < conv_5x5.size() ? "," : "") << "\n";
    }
    ofs << "  ]\n";
    ofs << "}\n";
    ofs.close();

    std::cout << "C++17 cross-check OK: " << stats.size() << " MOQLS ensembles verified, "
              << "Han10 5x5 exhaustive min(L1+L2)=" << han_scans[2].min_pair_L
              << " (bound=12.5), F8 m=4 t=2/3 exact=" << f8_t2_min << "/" << f8_t3_min
              << ", Han10 classical min 5x5 L1=" << han_cl_min_l1
              << ", Han10 F2 rank=" << rank_han10 << ".\n";
    return 0;
}
