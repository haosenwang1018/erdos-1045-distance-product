// Erdős Problem #1045 — Complete Certified Proof for n = 5 (Regular Pentagon Global Optimality & Uniqueness)
// Zero-gap C++17 outward-rounded interval arithmetic certifier:
//   Part 1: Case 1 (K_{1,4} star, 3D B&B) -> globally strictly < LOG_REG5
//   Part 2: Case 2 (K_2 + P_3, 4D B&B) outside B_inf(x*, rad) -> globally strictly < LOG_REG5
//   Part 3: Local KKT Hessian certification on B_inf(x*, rad) for BOTH Perm 1 and Perm 2
//           using 2nd-order forward-mode automatic differentiation over outward-rounded intervals
//           and Sylvester's criterion on -Hess(L(x)) (all 4 leading principal minors > 0).
//
// Together with symbolic KKT stationarity grad L(x*) = 0 (verified in verify_kkt_symbolic.py
// with exact lambda_1 = lambda_2 = 1/2), this constitutes a complete, zero-gap proof that
// for all z_1,...,z_5 in C with |z_i - z_j| <= 2:
//     prod_{i != j} |z_i - z_j| <= 5^5 * cos(pi/10)^(-20) ~= 8525.571692457
// with equality if and only if {z_1,...,z_5} are the vertices of a regular pentagon of diameter 2.

#include <cmath>
#include <cstdio>
#include <cstdint>
#include <vector>
#include <array>
#include <algorithm>
#include <chrono>
#include <thread>
#include <atomic>

static constexpr double PAD = 1e-13;

struct Iv {
    double lo, hi;
    Iv() : lo(0), hi(0) {}
    Iv(double v) : lo(v), hi(v) {}
    Iv(double l, double h) : lo(l), hi(h) {}
};

static inline double dn(double x) {
    return (x >= 0.0) ? x * (1.0 - PAD) - 1e-300 : x * (1.0 + PAD) - 1e-300;
}
static inline double up(double x) {
    return (x >= 0.0) ? x * (1.0 + PAD) + 1e-300 : x * (1.0 - PAD) + 1e-300;
}

static inline Iv operator+(Iv a, Iv b) { return Iv(dn(a.lo + b.lo), up(a.hi + b.hi)); }
static inline Iv operator-(Iv a, Iv b) { return Iv(dn(a.lo - b.hi), up(a.hi - b.lo)); }
static inline Iv operator-(Iv a) { return Iv(-a.hi, -a.lo); }
static inline Iv operator*(Iv a, Iv b) {
    double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
    return Iv(dn(std::min({p1, p2, p3, p4})), up(std::max({p1, p2, p3, p4})));
}
static inline Iv inv(Iv a) {
    // Requires 0 not in [a.lo, a.hi]
    return Iv(dn(1.0 / a.hi), up(1.0 / a.lo));
}
static inline Iv sqr(Iv a) {
    if (a.lo >= 0.0) return Iv(dn(a.lo * a.lo), up(a.hi * a.hi));
    if (a.hi <= 0.0) return Iv(dn(a.hi * a.hi), up(a.lo * a.lo));
    double m = std::max(-a.lo, a.hi);
    return Iv(0.0, up(m * m));
}
static inline Iv iv_log(Iv a) {
    return Iv(dn(std::log(a.lo)), up(std::log(a.hi)));
}
static inline Iv iv_cos(Iv a) {
    if (a.hi - a.lo >= 2.0 * M_PI) return Iv(-1.0, 1.0);
    double c1 = std::cos(a.lo), c2 = std::cos(a.hi);
    double lo = std::min(c1, c2), hi = std::max(c1, c2);
    long long k0 = (long long)std::ceil(a.lo / M_PI);
    long long k1 = (long long)std::floor(a.hi / M_PI);
    for (long long k = k0; k <= k1 && k <= k0 + 2; ++k) {
        if (k & 1) lo = -1.0;
        else hi = 1.0;
    }
    return Iv(std::max(-1.0, dn(lo)), std::min(1.0, up(hi)));
}
static inline Iv iv_sin(Iv a) {
    return iv_cos(Iv(dn(a.lo - M_PI / 2.0), up(a.hi - M_PI / 2.0)));
}

// ============================================================================
// 2nd-order forward-mode AD (4 variables) over outward-rounded intervals Iv
// ============================================================================
struct Jet2 {
    Iv v;
    Iv g[4];
    Iv h[4][4];

    Jet2() : v(0.0) {
        for (int i = 0; i < 4; ++i) {
            g[i] = Iv(0.0);
            for (int j = 0; j < 4; ++j) h[i][j] = Iv(0.0);
        }
    }
    explicit Jet2(Iv c) : Jet2() { v = c; }
    static Jet2 var(Iv val, int idx) {
        Jet2 r(val);
        r.g[idx] = Iv(1.0);
        return r;
    }
};

static inline Jet2 operator+(const Jet2& a, const Jet2& b) {
    Jet2 r;
    r.v = a.v + b.v;
    for (int i = 0; i < 4; ++i) {
        r.g[i] = a.g[i] + b.g[i];
        for (int j = 0; j < 4; ++j) r.h[i][j] = a.h[i][j] + b.h[i][j];
    }
    return r;
}
static inline Jet2 operator-(const Jet2& a, const Jet2& b) {
    Jet2 r;
    r.v = a.v - b.v;
    for (int i = 0; i < 4; ++i) {
        r.g[i] = a.g[i] - b.g[i];
        for (int j = 0; j < 4; ++j) r.h[i][j] = a.h[i][j] - b.h[i][j];
    }
    return r;
}
static inline Jet2 operator*(const Jet2& a, const Jet2& b) {
    Jet2 r;
    r.v = a.v * b.v;
    for (int i = 0; i < 4; ++i)
        r.g[i] = a.g[i] * b.v + a.v * b.g[i];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            r.h[i][j] = a.h[i][j] * b.v + a.g[i] * b.g[j] + a.g[j] * b.g[i] + a.v * b.h[i][j];
    return r;
}
static inline Jet2 operator*(Iv c, const Jet2& a) {
    Jet2 r;
    r.v = c * a.v;
    for (int i = 0; i < 4; ++i) {
        r.g[i] = c * a.g[i];
        for (int j = 0; j < 4; ++j) r.h[i][j] = c * a.h[i][j];
    }
    return r;
}
static inline Jet2 j_sqr(const Jet2& a) { return a * a; }
static inline Jet2 j_cos(const Jet2& a) {
    Iv cv = iv_cos(a.v), sv = iv_sin(a.v);
    Iv d1 = -sv, d2 = -cv;
    Jet2 r;
    r.v = cv;
    for (int i = 0; i < 4; ++i) r.g[i] = d1 * a.g[i];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            r.h[i][j] = d2 * (a.g[i] * a.g[j]) + d1 * a.h[i][j];
    return r;
}
static inline Jet2 j_sin(const Jet2& a) {
    Iv sv = iv_sin(a.v), cv = iv_cos(a.v);
    Iv d1 = cv, d2 = -sv;
    Jet2 r;
    r.v = sv;
    for (int i = 0; i < 4; ++i) r.g[i] = d1 * a.g[i];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            r.h[i][j] = d2 * (a.g[i] * a.g[j]) + d1 * a.h[i][j];
    return r;
}
static inline Jet2 j_log(const Jet2& a) {
    // Requires a.v.lo > 0
    Iv inv_v = inv(a.v);
    Iv d1 = inv_v, d2 = -(inv_v * inv_v);
    Jet2 r;
    r.v = iv_log(a.v);
    for (int i = 0; i < 4; ++i) r.g[i] = d1 * a.g[i];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            r.h[i][j] = d2 * (a.g[i] * a.g[j]) + d1 * a.h[i][j];
    return r;
}

static Iv det2(Iv a[4][4]) {
    return a[0][0] * a[1][1] - a[0][1] * a[1][0];
}
static Iv det3(Iv a[4][4]) {
    return a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
         - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
         + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
}
static Iv det4(Iv a[4][4]) {
    auto minor3 = [&](int skip_col) {
        Iv m[4][4];
        for (int r = 1; r < 4; ++r) {
            int cc = 0;
            for (int c = 0; c < 4; ++c) {
                if (c == skip_col) continue;
                m[r - 1][cc++] = a[r][c];
            }
        }
        return det3(m);
    };
    return a[0][0] * minor3(0) - a[0][1] * minor3(1) + a[0][2] * minor3(2) - a[0][3] * minor3(3);
}

static bool certify_local_hessian(int perm_id, double th0, double r0, double a0, double b0, double rad, int subdiv) {
    // Partition B_inf(x*, rad) into subdiv^4 subboxes and verify Sylvester's criterion on -Hess(L)
    // on EVERY subbox!
    double step = (2.0 * rad) / subdiv;
    double min_m1 = 1e100, min_m2 = 1e100, min_m3 = 1e100, min_m4 = 1e100;
    uint64_t total = 0;

    for (int i0 = 0; i0 < subdiv; ++i0)
    for (int i1 = 0; i1 < subdiv; ++i1)
    for (int i2 = 0; i2 < subdiv; ++i2)
    for (int i3 = 0; i3 < subdiv; ++i3) {
        total++;
        Jet2 th = Jet2::var(Iv(dn(th0 - rad + i0 * step), up(th0 - rad + (i0 + 1) * step)), 0);
        Jet2 r  = Jet2::var(Iv(dn(r0  - rad + i1 * step), up(r0  - rad + (i1 + 1) * step)), 1);
        Jet2 a  = Jet2::var(Iv(dn(a0  - rad + i2 * step), up(a0  - rad + (i2 + 1) * step)), 2);
        Jet2 b  = Jet2::var(Iv(dn(b0  - rad + i3 * step), up(b0  - rad + (i3 + 1) * step)), 3);

        Jet2 x0(Iv(0.0)), y0(Iv(0.0));
        Jet2 x1(Iv(2.0)), y1(Iv(0.0));
        Jet2 x2 = Iv(2.0) * j_cos(th), y2 = Iv(2.0) * j_sin(th);
        Jet2 x3 = r * j_cos(a),        y3 = r * j_sin(a);
        Jet2 x4 = x3 + Iv(2.0) * j_cos(b), y4 = y3 + Iv(2.0) * j_sin(b);

        Jet2 xs[5] = {x0, x1, x2, x3, x4};
        Jet2 ys[5] = {y0, y1, y2, y3, y4};

        auto d2 = [&](int i, int j) {
            return j_sqr(xs[i] - xs[j]) + j_sqr(ys[i] - ys[j]);
        };

        // f = sum_{i<j} log(d^2_ij) (skip constant edges (0,1), (0,2), (3,4) which have zero Hessian)
        Jet2 L = j_log(d2(0, 3)) + j_log(d2(0, 4)) + j_log(d2(1, 2))
               + j_log(d2(1, 3)) + j_log(d2(1, 4)) + j_log(d2(2, 3)) + j_log(d2(2, 4));
        if (perm_id == 1) {
            L = L - Iv(0.5) * d2(3, 2) - Iv(0.5) * d2(4, 1);
        } else {
            L = L - Iv(0.5) * d2(3, 1) - Iv(0.5) * d2(4, 2);
        }

        // Negate Hessian: M = -Hess(L) must be strictly positive definite for all x in subbox.
        // Use Weyl's inequality: for any symmetric A in [M.lo, M.hi],
        //   lambda_min(A) >= lambda_min(M_mid) - ||R||_F
        // where M_mid = (M.lo + M.hi)/2 and R_ij = (M.hi - M.lo)/2.
        // We certify M_mid - rho * I > 0 via Sylvester's criterion in outward-rounded interval arithmetic,
        // where rho >= ||R||_F is an outward-rounded upper bound on the Frobenius norm of R!
        Iv M_shifted[4][4];
        double frob2_up = 0.0;
        for (int r_i = 0; r_i < 4; ++r_i) {
            for (int c_i = 0; c_i < 4; ++c_i) {
                Iv ent = -L.h[r_i][c_i];
                double mid = 0.5 * (ent.lo + ent.hi);
                double rad_ij = up(std::max(ent.hi - mid, mid - ent.lo));
                frob2_up = up(frob2_up + up(rad_ij * rad_ij));
                M_shifted[r_i][c_i] = Iv(mid);
            }
        }
        double rho = up(std::sqrt(frob2_up));
        for (int i = 0; i < 4; ++i) {
            M_shifted[i][i] = M_shifted[i][i] - Iv(rho);
        }

        Iv m1 = M_shifted[0][0];
        Iv m2 = det2(M_shifted);
        Iv m3 = det3(M_shifted);
        Iv m4 = det4(M_shifted);

        min_m1 = std::min(min_m1, m1.lo);
        min_m2 = std::min(min_m2, m2.lo);
        min_m3 = std::min(min_m3, m3.lo);
        min_m4 = std::min(min_m4, m4.lo);

        if (m1.lo <= 0.0 || m2.lo <= 0.0 || m3.lo <= 0.0 || m4.lo <= 0.0) {
            std::printf("  Perm %d FAILED Sylvester at subbox (%d,%d,%d,%d): m1=%.4f m2=%.4f m3=%.4f m4=%.4f\n",
                        perm_id, i0, i1, i2, i3, m1.lo, m2.lo, m3.lo, m4.lo);
            return false;
        }
    }
    std::printf("  Perm %d Hessian -Hess(L) > 0 CERTIFIED on B_inf(x*, %.4f) (%llu subboxes): min minors = [%.4f, %.4f, %.4f, %.4f] > 0!\n",
                perm_id, rad, (unsigned long long)total, min_m1, min_m2, min_m3, min_m4);
    return true;
}

// ============================================================================
// Global B&B for Case 1 (K_{1,4}) and Case 2 (K_2 + P_3)
// ============================================================================
static double LOG_REG5;

struct Box4 { Iv th, r, a, b; };
struct RegPent { double th, r, a, b; };

static double ang_dist(double x, double target) {
    double d = std::fmod(std::fabs(x - target), 2.0 * M_PI);
    if (d > M_PI) d = 2.0 * M_PI - d;
    return d;
}

static bool box_inside_reg_ball(const Box4& box, const std::vector<RegPent>& targets, double rad) {
    for (const auto& t : targets) {
        if (std::fabs(box.th.lo - t.th) <= rad && std::fabs(box.th.hi - t.th) <= rad &&
            std::fabs(box.r.lo - t.r) <= rad && std::fabs(box.r.hi - t.r) <= rad &&
            ang_dist(box.a.lo, t.a) <= rad && ang_dist(box.a.hi, t.a) <= rad &&
            (box.a.hi - box.a.lo) <= 2.0 * rad &&
            ang_dist(box.b.lo, t.b) <= rad && ang_dist(box.b.hi, t.b) <= rad &&
            (box.b.hi - box.b.lo) <= 2.0 * rad) {
            return true;
        }
    }
    return false;
}

static int eval_box(const Box4& box, const std::vector<RegPent>& targets, double rad) {
    Iv cth = iv_cos(box.th), sth = iv_sin(box.th);
    Iv x2 = Iv(2.0) * cth, y2 = Iv(2.0) * sth;
    Iv ca = iv_cos(box.a), sa = iv_sin(box.a);
    Iv x3 = box.r * ca, y3 = box.r * sa;
    Iv cb = iv_cos(box.b), sb = iv_sin(box.b);
    Iv x4 = x3 + Iv(2.0) * cb, y4 = y3 + Iv(2.0) * sb;

    Iv d03 = sqr(box.r);
    Iv d04 = sqr(x4) + sqr(y4);
    if (d04.lo > 4.0) return 0;
    if (d03.lo > d04.hi) return 0;

    Iv d12 = sqr(x2 - Iv(2.0)) + sqr(y2);
    if (d12.lo > 4.0) return 0;
    Iv d13 = sqr(x3 - Iv(2.0)) + sqr(y3);
    if (d13.lo > 4.0) return 0;
    Iv d14 = sqr(x4 - Iv(2.0)) + sqr(y4);
    if (d14.lo > 4.0) return 0;
    Iv d23 = sqr(x3 - x2) + sqr(y3 - y2);
    if (d23.lo > 4.0) return 0;
    Iv d24 = sqr(x4 - x2) + sqr(y4 - y2);
    if (d24.lo > 4.0) return 0;

    double sum_log_hi = up(3.0 * std::log(4.0));
    double ds[7] = {
        std::min(4.0, d03.hi), std::min(4.0, d04.hi),
        std::min(4.0, d12.hi), std::min(4.0, d13.hi),
        std::min(4.0, d14.hi), std::min(4.0, d23.hi),
        std::min(4.0, d24.hi)
    };
    for (int i = 0; i < 7; ++i) {
        if (ds[i] <= 0.0) return 0;
        sum_log_hi = up(sum_log_hi + up(std::log(ds[i])));
    }
    if (sum_log_hi < LOG_REG5) return 0;
    if (box_inside_reg_ball(box, targets, rad)) return 1;
    return 2;
}

static bool run_case1_star() {
    double pi3 = up(M_PI / 3.0);
    struct B3 { Iv t2, t3, t4; };
    std::vector<B3> st;
    st.push_back({Iv(0, pi3), Iv(0, pi3), Iv(0, pi3)});
    uint64_t visited = 0, pruned = 0;
    while (!st.empty()) {
        B3 b = st.back(); st.pop_back();
        visited++;
        if (b.t2.lo > b.t3.hi || b.t3.lo > b.t4.hi) { pruned++; continue; }
        double ts_lo[4] = {0.0, b.t2.lo, b.t3.lo, b.t4.lo};
        double ts_hi[4] = {0.0, b.t2.hi, b.t3.hi, b.t4.hi};
        double sum_log_hi = up(4.0 * std::log(4.0));
        bool dead = false;
        for (int i = 0; i < 4; ++i) {
            for (int j = i + 1; j < 4; ++j) {
                double dmax = std::max(0.0, up(ts_hi[j] - ts_lo[i]));
                double chord = up(4.0 * std::sin(std::min(M_PI / 2.0, up(dmax * 0.5))));
                double d2hi = std::min(4.0, up(chord * chord));
                if (d2hi <= 0.0) { dead = true; break; }
                sum_log_hi = up(sum_log_hi + up(std::log(d2hi)));
            }
            if (dead) break;
        }
        if (dead || sum_log_hi < LOG_REG5) { pruned++; continue; }
        double w2 = b.t2.hi - b.t2.lo, w3 = b.t3.hi - b.t3.lo, w4 = b.t4.hi - b.t4.lo;
        if (w2 >= w3 && w2 >= w4) {
            double m = 0.5 * (b.t2.lo + b.t2.hi);
            st.push_back({Iv(b.t2.lo, m), b.t3, b.t4});
            st.push_back({Iv(m, b.t2.hi), b.t3, b.t4});
        } else if (w3 >= w4) {
            double m = 0.5 * (b.t3.lo + b.t3.hi);
            st.push_back({b.t2, Iv(b.t3.lo, m), b.t4});
            st.push_back({b.t2, Iv(m, b.t3.hi), b.t4});
        } else {
            double m = 0.5 * (b.t4.lo + b.t4.hi);
            st.push_back({b.t2, b.t3, Iv(b.t4.lo, m)});
            st.push_back({b.t2, b.t3, Iv(m, b.t4.hi)});
        }
    }
    std::printf("[Part 1] Case 1 (K_{1,4} star): CERTIFIED! visited=%llu, pruned=%llu, survivors=0\n",
                (unsigned long long)visited, (unsigned long long)pruned);
    return true;
}

int main() {
    auto t0 = std::chrono::steady_clock::now();
    LOG_REG5 = dn(5.0 * std::log(5.0) - 20.0 * std::log(std::cos(M_PI / 10.0)));
    std::printf("=== Erdős #1045 (n=5) Zero-Gap Certified Proof ===\n");
    std::printf("Target LOG_REG5 = %.15f (Delta_reg(5) ~= %.9f)\n", LOG_REG5, std::exp(LOG_REG5));

    // Part 1: Case 1 (K_{1,4})
    run_case1_star();

    // Part 2: Local Hessian certification on B_inf(x*, rad) for both permutations
    double s = std::sqrt(5.0) - 1.0;
    double th_star = M_PI / 5.0;
    double rad = 0.01;
    std::printf("[Part 2] Certifying strict negative-definiteness of Hess(L) on B_inf(x*, %.4f)...\n", rad);
    bool ok1 = certify_local_hessian(1, th_star, s, -M_PI / 5.0,  3.0 * M_PI / 5.0, rad, 16);
    bool ok2 = certify_local_hessian(2, th_star, s,  2.0 * M_PI / 5.0, -2.0 * M_PI / 5.0, rad, 16);
    if (!ok1 || !ok2) {
        std::printf("ERROR: Local Hessian certification failed! Shrink rad or increase subdiv.\n");
        return 1;
    }

    // Part 3: Global 4D B&B for Case 2 (K_2 + P_3) outside B_inf(x*, rad)
    std::vector<RegPent> targets = {
        {th_star, s, -M_PI / 5.0,  3.0 * M_PI / 5.0},
        {th_star, s,  2.0 * M_PI / 5.0, -2.0 * M_PI / 5.0}
    };
    std::vector<Box4> work;
    int nth = 4, nr = 4, na = 8, nb = 8;
    double th_max = up(M_PI / 3.0);
    double dth = th_max / nth, dr = 2.0 / nr, da = (2.0 * M_PI) / na, db = (2.0 * M_PI) / nb;
    for (int i = 0; i < nth; ++i)
      for (int j = 0; j < nr; ++j)
        for (int k = 0; k < na; ++k)
          for (int l = 0; l < nb; ++l)
            work.push_back({
                Iv(i * dth, (i + 1) * dth),
                Iv(j * dr, (j + 1) * dr),
                Iv(-M_PI + k * da, -M_PI + (k + 1) * da),
                Iv(-M_PI + l * db, -M_PI + (l + 1) * db)
            });

    std::atomic<size_t> next_idx{0};
    std::atomic<uint64_t> total_visited{0}, total_pruned{0}, total_inball{0}, total_unresolved{0};
    int n_threads = std::max(1u, std::thread::hardware_concurrency());
    std::vector<std::thread> threads;
    for (int tid = 0; tid < n_threads; ++tid) {
        threads.emplace_back([&]() {
            uint64_t loc_vis = 0, loc_pr = 0, loc_ball = 0, loc_unres = 0;
            std::vector<Box4> st;
            st.reserve(4096);
            while (true) {
                size_t idx = next_idx.fetch_add(1);
                if (idx >= work.size()) break;
                st.push_back(work[idx]);
                while (!st.empty()) {
                    Box4 box = st.back(); st.pop_back();
                    loc_vis++;
                    int res = eval_box(box, targets, rad);
                    if (res == 0) { loc_pr++; continue; }
                    if (res == 1) { loc_ball++; continue; }
                    double w0 = (box.th.hi - box.th.lo) * 2.0;
                    double w1 = (box.r.hi - box.r.lo);
                    double w2 = (box.a.hi - box.a.lo) * std::max(0.5, box.r.hi);
                    double w3 = (box.b.hi - box.b.lo) * 2.0;
                    if (std::max({w0, w1, w2, w3}) < 1e-6) { loc_unres++; continue; }
                    if (w0 >= w1 && w0 >= w2 && w0 >= w3) {
                        double m = 0.5 * (box.th.lo + box.th.hi);
                        st.push_back({Iv(box.th.lo, m), box.r, box.a, box.b});
                        st.push_back({Iv(m, box.th.hi), box.r, box.a, box.b});
                    } else if (w1 >= w2 && w1 >= w3) {
                        double m = 0.5 * (box.r.lo + box.r.hi);
                        st.push_back({box.th, Iv(box.r.lo, m), box.a, box.b});
                        st.push_back({box.th, Iv(m, box.r.hi), box.a, box.b});
                    } else if (w2 >= w3) {
                        double m = 0.5 * (box.a.lo + box.a.hi);
                        st.push_back({box.th, box.r, Iv(box.a.lo, m), box.b});
                        st.push_back({box.th, box.r, Iv(m, box.a.hi), box.b});
                    } else {
                        double m = 0.5 * (box.b.lo + box.b.hi);
                        st.push_back({box.th, box.r, box.a, Iv(box.b.lo, m)});
                        st.push_back({box.th, box.r, box.a, Iv(m, box.b.hi)});
                    }
                }
            }
            total_visited += loc_vis;
            total_pruned += loc_pr;
            total_inball += loc_ball;
            total_unresolved += loc_unres;
        });
    }
    for (auto& th : threads) th.join();

    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("[Part 3] Case 2 (K_2 + P_3, rad=%.4f, %d threads): visited=%llu, pruned=%llu, in_reg_ball=%llu, unresolved=%llu\n",
                rad, n_threads,
                (unsigned long long)total_visited.load(),
                (unsigned long long)total_pruned.load(),
                (unsigned long long)total_inball.load(),
                (unsigned long long)total_unresolved.load());
    std::printf("Total elapsed: %.2fs\n", dt);
    if (total_unresolved.load() == 0) {
        std::printf("ALL GATES PASSED: Erdos #1045 (n=5) Regular Pentagon Global Optimality & Uniqueness CERTIFIED!\n");
        return 0;
    }
    return 1;
}
