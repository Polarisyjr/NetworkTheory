#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <chrono>
#include <numeric>
#include <vector>

using Clock = std::chrono::steady_clock;

struct Graph {
    int n, m;
    const int* tail;
    const int* head;
    const double* cap;
    const double* anchor;
    const double* b;
    // CSR adjacency for fast sparse matvecs (undirected incidence)
    std::vector<int> row_ptr;
    std::vector<int> adj_nbr;
    std::vector<int> adj_edge;
    std::vector<int> adj_sign; // +1 if v == tail[e], -1 if v == head[e]

    Graph(int n_, int m_, const int* tail_, const int* head_,
          const double* cap_, const double* anchor_, const double* b_)
        : n(n_), m(m_), tail(tail_), head(head_), cap(cap_), anchor(anchor_), b(b_) {
        std::vector<int> deg(n, 0);
        for (int e = 0; e < m; ++e) {
            deg[tail[e]]++;
            deg[head[e]]++;
        }
        row_ptr.assign(n + 1, 0);
        for (int v = 0; v < n; ++v) row_ptr[v + 1] = row_ptr[v] + deg[v];
        adj_nbr.resize(2 * m);
        adj_edge.resize(2 * m);
        adj_sign.resize(2 * m);
        std::vector<int> cur = row_ptr;
        for (int e = 0; e < m; ++e) {
            int u = tail[e], v = head[e];
            int pu = cur[u]++;
            adj_nbr[pu] = v;
            adj_edge[pu] = e;
            adj_sign[pu] = 1;
            int pv = cur[v]++;
            adj_nbr[pv] = u;
            adj_edge[pv] = e;
            adj_sign[pv] = -1;
        }
    }
};

// Compute clipped flow y, deficit d = b - Dy, and dual objective Phi(p)
static double compute_state(const Graph& G, const std::vector<double>& p,
                            std::vector<double>& y, std::vector<double>& d) {
    d.assign(G.n, 0.0);
    for (int v = 0; v < G.n; ++v) d[v] = G.b[v];
    long double phi = 0.0L;
    for (int v = 0; v < G.n; ++v) phi += (long double)p[v] * (long double)G.b[v];
    for (int e = 0; e < G.m; ++e) {
        int u = G.tail[e], v = G.head[e];
        double dp = p[u] - p[v];
        double t = G.anchor[e] + dp;
        double ye = t < 0.0 ? 0.0 : (t > G.cap[e] ? G.cap[e] : t);
        y[e] = ye;
        d[u] -= ye;
        d[v] += ye;
        long double diff = (long double)ye - (long double)G.anchor[e];
        phi += 0.5L * diff * diff - (long double)dp * (long double)ye;
    }
    return (double)phi;
}

// Exact dual gain Phi(p + q) - Phi(p) without catastrophic cancellation
static double exact_dual_gain(const Graph& G, const std::vector<double>& p,
                              const std::vector<double>& y,
                              const std::vector<double>& d,
                              const std::vector<double>& q) {
    long double gain = 0.0L;
    for (int v = 0; v < G.n; ++v) gain += (long double)d[v] * (long double)q[v];
    for (int e = 0; e < G.m; ++e) {
        int u = G.tail[e], v = G.head[e];
        double dq = q[u] - q[v];
        if (dq == 0.0) continue;
        double t0 = G.anchor[e] + p[u] - p[v];
        double ye = y[e];
        double cap_rem, off, s;
        if (dq > 0.0) {
            cap_rem = G.cap[e] - ye;
            off = t0 < 0.0 ? -t0 : 0.0;
            s = dq;
        } else {
            cap_rem = ye;
            off = t0 > G.cap[e] ? (t0 - G.cap[e]) : 0.0;
            s = -dq;
        }
        if (cap_rem <= 0.0 || s <= off) continue;
        long double a = (long double)s - (long double)off;
        long double b_ = a - (long double)cap_rem;
        long double H = 0.5L * (a * a - (b_ > 0.0L ? b_ * b_ : 0.0L));
        gain -= H;
    }
    return (double)gain;
}

// Exact 1D line search: argmax_{t >= 0} [Phi(p + t * q0) - Phi(p)]
// Returns optimal t and gain. If unbounded (violated cut), returns t = -1.0.
static double exact_line_search_1d(const Graph& G, const std::vector<double>& p,
                                   const std::vector<double>& y,
                                   const std::vector<double>& d,
                                   const std::vector<double>& q0,
                                   double& out_gain) {
    long double lin = 0.0L;
    for (int v = 0; v < G.n; ++v) lin += (long double)d[v] * (long double)q0[v];
    if (lin <= 1e-18L) {
        out_gain = 0.0;
        return 0.0;
    }
    struct Edge1D {
        double adq, cap_rem, off;
    };
    std::vector<Edge1D> active;
    active.reserve(G.m);
    long double max_drain = 0.0L;
    for (int e = 0; e < G.m; ++e) {
        double dq = q0[G.tail[e]] - q0[G.head[e]];
        if (dq == 0.0) continue;
        double t0 = G.anchor[e] + p[G.tail[e]] - p[G.head[e]];
        double ye = y[e];
        double cap_rem, off, adq;
        if (dq > 0.0) {
            cap_rem = G.cap[e] - ye;
            off = t0 < 0.0 ? -t0 : 0.0;
            adq = dq;
        } else {
            cap_rem = ye;
            off = t0 > G.cap[e] ? (t0 - G.cap[e]) : 0.0;
            adq = -dq;
        }
        if (cap_rem <= 0.0) continue;
        active.push_back({adq, cap_rem, off});
        max_drain += (long double)adq * (long double)cap_rem;
    }
    if (max_drain < lin * (1.0L - 1e-12L)) {
        out_gain = 1e300;
        return -1.0; // Violated cut!
    }

    auto eval_deriv = [&](double t, long double& deriv, long double& neg_hess) {
        deriv = lin;
        neg_hess = 0.0L;
        for (const auto& ed : active) {
            double s = t * ed.adq;
            if (s <= ed.off) continue;
            double z = s - ed.off;
            if (z >= ed.cap_rem) {
                deriv -= (long double)ed.adq * (long double)ed.cap_rem;
            } else {
                deriv -= (long double)ed.adq * (long double)z;
                neg_hess += (long double)ed.adq * (long double)ed.adq;
            }
        }
    };

    double lo = 0.0, hi = 1.0;
    long double drv = 0.0L, nh = 0.0L;
    eval_deriv(hi, drv, nh);
    int expand = 0;
    while (drv > 0.0L && expand < 80) {
        lo = hi;
        hi *= 2.0;
        eval_deriv(hi, drv, nh);
        expand++;
    }
    if (drv > 0.0L) {
        out_gain = 1e300;
        return -1.0;
    }

    double t = 0.5 * (lo + hi);
    for (int it = 0; it < 40; ++it) {
        eval_deriv(t, drv, nh);
        if (fabsl(drv) <= 1e-12L * lin) break;
        if (drv > 0.0L) lo = t;
        else hi = t;
        if (hi - lo <= 1e-13 * (1.0 + t)) break;
        if (nh > 1e-30L) {
            double tn = t + (double)(drv / nh);
            if (tn > lo && tn < hi) {
                t = tn;
                continue;
            }
        }
        t = 0.5 * (lo + hi);
    }

    // Compute exact gain at t
    long double gain = lin * (long double)t;
    for (const auto& ed : active) {
        double s = t * ed.adq;
        if (s <= ed.off) continue;
        long double a = (long double)s - (long double)ed.off;
        long double b_ = a - (long double)ed.cap_rem;
        gain -= 0.5L * (a * a - (b_ > 0.0L ? b_ * b_ : 0.0L));
    }
    out_gain = (double)gain;
    return t;
}

// O((m+n) log(m+n)) Full-Order Non-Uniform Line Search (flow_order_share)
// Given q0 (with d^T q0 >= 0), independently re-optimizes all h-1 layer spacings.
// If uniform_g == true, sets g_j = 1 (pure ordering); else g_j = val[j] - val[j+1] (dominates 1D LS!).
// Returns true if feasible (sets out_q and out_gain); returns false if violated cut detected.
static bool order_share_step(const Graph& G, const std::vector<double>& p,
                             const std::vector<double>& y,
                             const std::vector<double>& d,
                             const std::vector<double>& q0,
                             bool uniform_g,
                             std::vector<double>& out_q,
                             double& out_gain) {
    int n = G.n, m = G.m;
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        return q0[a] > q0[b];
    });

    double qmax = q0[order[0]], qmin = q0[order[n - 1]];
    double span = qmax - qmin;
    if (span <= 1e-18) {
        out_q.assign(n, 0.0);
        out_gain = 0.0;
        return true;
    }
    double tol = 1e-13 * span;

    std::vector<int> rank(n);
    std::vector<double> level_val;
    level_val.reserve(n);
    int h = 0;
    for (int idx = 0; idx < n; ++idx) {
        int v = order[idx];
        if (h == 0 || level_val.back() - q0[v] > tol) {
            level_val.push_back(q0[v]);
            h++;
        }
        rank[v] = h - 1;
    }
    if (h <= 1) {
        out_q.assign(n, 0.0);
        out_gain = 0.0;
        return true;
    }

    // Prefix demands d_pref[0 .. h-2]
    std::vector<long double> d_pref(h, 0.0L);
    for (int v = 0; v < n; ++v) d_pref[rank[v]] += (long double)d[v];
    for (int j = 1; j < h; ++j) d_pref[j] += d_pref[j - 1];

    // Layer spacings g[0 .. h-2]
    std::vector<double> g(h - 1);
    for (int j = 0; j < h - 1; ++j) {
        g[j] = uniform_g ? 1.0 : (level_val[j] - level_val[j + 1]);
    }

    struct EdgeCol {
        int l, k;
        double cap_rem, off, K;
        int r1, r2;
    };
    struct KeyTag {
        double key;
        int tag; // (col_idx << 1) | (0 for r1, 1 for r2)
    };
    std::vector<EdgeCol> cols;
    cols.reserve(m);
    std::vector<KeyTag> ktags;
    ktags.reserve(2 * m);

    for (int e = 0; e < m; ++e) {
        int u = G.tail[e], v = G.head[e];
        int ru = rank[u], rv = rank[v];
        if (ru == rv) continue;
        double t0 = G.anchor[e] + p[u] - p[v];
        double ye = y[e];
        int l, k;
        double cap_rem, off;
        if (ru < rv) {
            l = ru; k = rv;
            cap_rem = G.cap[e] - ye;
            off = t0 < 0.0 ? -t0 : 0.0;
        } else {
            l = rv; k = ru;
            cap_rem = ye;
            off = t0 > G.cap[e] ? (t0 - G.cap[e]) : 0.0;
        }
        if (cap_rem <= 1e-15) continue;
        double K = uniform_g ? (double)(k - l) : (level_val[l] - level_val[k]);
        if (K <= 1e-18) continue;
        int cid = (int)cols.size();
        cols.push_back({l, k, cap_rem, off, K, 0, 0});
        ktags.push_back({off / K, (cid << 1)});
        ktags.push_back({(off + cap_rem) / K, (cid << 1) | 1});
    }

    if (ktags.empty()) {
        for (int j = 0; j < h - 1; ++j) {
            if (d_pref[j] > 1e-9L) return false;
        }
        out_q.assign(n, 0.0);
        out_gain = 0.0;
        return true;
    }

    std::sort(ktags.begin(), ktags.end(), [](const KeyTag& a, const KeyTag& b) {
        return a.key < b.key;
    });
    std::vector<double> all_keys;
    all_keys.reserve(ktags.size());
    int U = 0;
    for (size_t idx = 0; idx < ktags.size(); ++idx) {
        if (U == 0 || ktags[idx].key > all_keys.back()) {
            all_keys.push_back(ktags[idx].key);
            U++;
        }
        int tag = ktags[idx].tag;
        int cid = tag >> 1;
        if (tag & 1) cols[cid].r2 = U - 1;
        else cols[cid].r1 = U - 1;
    }

    // Bucket edges by start l and end k using CSR-like linked lists
    int C = (int)cols.size();
    std::vector<int> start_head(h, -1), start_next(C, -1);
    std::vector<int> end_head(h, -1), end_next(C, -1);
    for (int i = 0; i < C; ++i) {
        start_next[i] = start_head[cols[i].l];
        start_head[cols[i].l] = i;
        end_next[i] = end_head[cols[i].k];
        end_head[cols[i].k] = i;
    }

    int sz = 1;
    while (sz < U) sz <<= 1;
    struct SegNode { double s, a; };
    std::vector<SegNode> seg(2 * sz, {0.0, 0.0});

    auto tree_add = [&](int pos, double ds, double da) {
        int i = sz + pos;
        while (i >= 1) {
            seg[i].s += ds;
            seg[i].a += da;
            i >>= 1;
        }
    };

    std::vector<double> lam(h - 1, 0.0);
    for (int j = 0; j < h - 1; ++j) {
        // Remove edges ending at j
        for (int i = end_head[j]; i != -1; i = end_next[i]) {
            const auto& c = cols[i];
            tree_add(c.r1, -c.K, +c.off);
            tree_add(c.r2, +c.K, -(c.off + c.cap_rem));
        }
        // Add edges starting at j
        for (int i = start_head[j]; i != -1; i = start_next[i]) {
            const auto& c = cols[i];
            tree_add(c.r1, +c.K, -c.off);
            tree_add(c.r2, -c.K, +(c.off + c.cap_rem));
        }

        double need = (double)d_pref[j];
        if (need <= 1e-13) {
            lam[j] = 0.0;
            continue;
        }
        if (seg[1].a < need - 1e-8) {
            return false; // Violated cut!
        }

        // Descend segment tree to find first key where response >= need
        int idx = 1;
        double s = 0.0, a = 0.0;
        int lbound = 0, width = sz;
        while (idx < sz) {
            int lc = idx << 1;
            int half = width >> 1;
            int r_end = lbound + half - 1;
            double ns = s + seg[lc].s;
            double na = a + seg[lc].a;
            if (r_end < U && ns * all_keys[r_end] + na < need) {
                idx = lc + 1;
                s = ns;
                a = na;
                lbound += half;
            } else {
                idx = lc;
            }
            width = half;
        }
        double tj;
        if (s > 1e-15) {
            tj = (need - a) / s;
            if (tj < 0.0) tj = 0.0;
        } else {
            int leaf = std::min(idx - sz, U - 1);
            tj = all_keys[leaf];
        }
        lam[j] = tj * g[j];
    }

    // Reconstruct q via suffix sum
    std::vector<double> q_lvl(h, 0.0);
    for (int j = h - 2; j >= 0; --j) {
        q_lvl[j] = q_lvl[j + 1] + lam[j];
    }
    out_q.resize(n);
    for (int v = 0; v < n; ++v) out_q[v] = q_lvl[rank[v]];
    out_gain = exact_dual_gain(G, p, y, d, out_q);
    return true;
}

// Sparse Jacobi-Preconditioned Conjugate Gradient for (D diag(w) D^T) q = d
// Grounded at vertex 0 (or mean-centered). Pure O(m * max_cg_iters)!
static void solve_laplacian_pcg(const Graph& G, const std::vector<double>& w,
                                const std::vector<double>& rhs,
                                std::vector<double>& x, int max_cg_iters, double rtol) {
    int n = G.n;
    x.assign(n, 0.0);
    std::vector<double> diag(n, 0.0);
    for (int e = 0; e < G.m; ++e) {
        diag[G.tail[e]] += w[e];
        diag[G.head[e]] += w[e];
    }
    std::vector<double> inv_d(n, 0.0);
    for (int v = 0; v < n; ++v) inv_d[v] = (diag[v] > 1e-18) ? (1.0 / diag[v]) : 0.0;

    std::vector<double> r = rhs;
    r[0] = 0.0; // ground vertex 0
    double rhs_norm2 = 0.0;
    for (int v = 0; v < n; ++v) rhs_norm2 += r[v] * r[v];
    if (rhs_norm2 <= 1e-30) return;

    std::vector<double> z(n, 0.0), dir(n, 0.0), Ap(n, 0.0);
    double rz = 0.0;
    for (int v = 1; v < n; ++v) {
        z[v] = inv_d[v] * r[v];
        dir[v] = z[v];
        rz += r[v] * z[v];
    }

    double tol2 = rtol * rtol * rhs_norm2;
    for (int it = 0; it < max_cg_iters; ++it) {
        Ap.assign(n, 0.0);
        for (int e = 0; e < G.m; ++e) {
            int u = G.tail[e], v = G.head[e];
            double flow = w[e] * (dir[u] - dir[v]);
            Ap[u] += flow;
            Ap[v] -= flow;
        }
        Ap[0] = 0.0;

        double pAp = 0.0;
        for (int v = 1; v < n; ++v) pAp += dir[v] * Ap[v];
        if (pAp <= 1e-30) break;
        double alpha = rz / pAp;

        double r2 = 0.0;
        for (int v = 1; v < n; ++v) {
            x[v] += alpha * dir[v];
            r[v] -= alpha * Ap[v];
            r2 += r[v] * r[v];
        }
        if (r2 <= tol2) break;

        double rz_new = 0.0;
        for (int v = 1; v < n; ++v) {
            z[v] = inv_d[v] * r[v];
            rz_new += r[v] * z[v];
        }
        double beta = rz_new / rz;
        for (int v = 1; v < n; ++v) {
            dir[v] = z[v] + beta * dir[v];
        }
        rz = rz_new;
    }
}

struct BenchResult {
    int iters;
    int status; // 0 = converged, 1 = max_iters, 2 = cut_found
    double wall_ms;
    double final_phi;
    double final_def_l1;
    double final_def_l2;
    double avg_gain_ratio; // geometric/mean ratio of share_gain / 1d_gain (when audited)
    double min_gain_ratio;
    double total_scan_ms;
    double total_dir_ms;
};

extern "C" {

// method:
//   0 = Pure Dual Gradient + Exact 1D LS
//   1 = Pure Dual Gradient + Order-Share (g = diff)
//   2 = Active-Weighted Sparse PCG Laplacian + Exact 1D LS
//   3 = Active-Weighted Sparse PCG Laplacian + Order-Share (g = diff)
//   4 = Unweighted Sparse PCG Laplacian + Exact 1D LS
//   5 = Unweighted Sparse PCG Laplacian + Order-Share (g = diff)
//   6 = Active-Weighted Sparse PCG + Best(Order-Share(g=diff), Order-Share(g=1))
void run_dual_solver(
    int n, int m,
    const int* tail, const int* head,
    const double* cap, const double* anchor, const double* b,
    int method, int max_iters, int cg_iters, double cg_rtol,
    double active_eps, double stop_def_l1, double stop_phi_target,
    int audit_domination,
    double* out_p, double* out_y,
    BenchResult* res
) {
    Graph G(n, m, tail, head, cap, anchor, b);
    std::vector<double> p(n, 0.0), y(m, 0.0), d(n, 0.0), q0(n, 0.0), q_step(n, 0.0);
    std::vector<double> w(m, 1.0);

    auto t_start = Clock::now();
    double total_scan_ms = 0.0, total_dir_ms = 0.0;
    double phi = compute_state(G, p, y, d);

    double sum_log_ratio = 0.0;
    int ratio_cnt = 0;
    double min_ratio = 1e30;

    int status = 1;
    int it = 0;
    for (it = 0; it < max_iters; ++it) {
        double def_l1 = 0.0;
        for (int v = 0; v < n; ++v) def_l1 += std::fabs(d[v]);
        if (def_l1 <= stop_def_l1) {
            status = 0;
            break;
        }
        if (stop_phi_target > -1e290 && phi >= stop_phi_target) {
            status = 0;
            break;
        }

        // 1. Compute direction q0
        auto td0 = Clock::now();
        if (method == 0 || method == 1) {
            q0 = d;
        } else if (method == 4 || method == 5) {
            w.assign(m, 1.0);
            solve_laplacian_pcg(G, w, d, q0, cg_iters, cg_rtol);
        } else {
            // Active-edge weighted Laplacian
            for (int e = 0; e < m; ++e) {
                w[e] = (y[e] > 1e-12 && y[e] < cap[e] - 1e-12) ? 1.0 : active_eps;
            }
            solve_laplacian_pcg(G, w, d, q0, cg_iters, cg_rtol);
        }
        // Ensure ascent direction
        long double dot_dq = 0.0L;
        for (int v = 0; v < n; ++v) dot_dq += (long double)d[v] * (long double)q0[v];
        if (dot_dq < 0.0L) {
            for (int v = 0; v < n; ++v) q0[v] = -q0[v];
        } else if (dot_dq <= 1e-24L) {
            q0 = d;
        }
        auto td1 = Clock::now();
        total_dir_ms += std::chrono::duration<double, std::milli>(td1 - td0).count();

        // 2. Step size / Order-Share update
        auto ts0 = Clock::now();
        bool is_1d = (method == 0 || method == 2 || method == 4);
        if (is_1d) {
            double gain1d = 0.0;
            double t = exact_line_search_1d(G, p, y, d, q0, gain1d);
            if (t < 0.0) {
                status = 2;
                break;
            }
            for (int v = 0; v < n; ++v) p[v] += t * q0[v];
        } else {
            double gain_sh = 0.0;
            bool ok = order_share_step(G, p, y, d, q0, false, q_step, gain_sh);
            if (!ok) {
                status = 2;
                break;
            }
            if (method == 6) {
                std::vector<double> q_uni;
                double gain_uni = 0.0;
                bool ok2 = order_share_step(G, p, y, d, q0, true, q_uni, gain_uni);
                if (!ok2) {
                    status = 2;
                    break;
                }
                if (gain_uni > gain_sh) {
                    q_step.swap(q_uni);
                    gain_sh = gain_uni;
                }
            }
            if (audit_domination) {
                double gain1d = 0.0;
                double t1d = exact_line_search_1d(G, p, y, d, q0, gain1d);
                if (t1d >= 0.0 && gain1d > 1e-12) {
                    double rat = gain_sh / gain1d;
                    if (rat < min_ratio) min_ratio = rat;
                    if (rat > 0.0) {
                        sum_log_ratio += std::log(rat);
                        ratio_cnt++;
                    }
                }
            }
            // Safeguard: fallback to 1D if float drift ever caused negative gain
            if (gain_sh <= 0.0) {
                double gain1d = 0.0;
                double t = exact_line_search_1d(G, p, y, d, q0, gain1d);
                if (t < 0.0) { status = 2; break; }
                for (int v = 0; v < n; ++v) p[v] += t * q0[v];
            } else {
                for (int v = 0; v < n; ++v) p[v] += q_step[v];
            }
        }
        auto ts1 = Clock::now();
        total_scan_ms += std::chrono::duration<double, std::milli>(ts1 - ts0).count();

        // Re-center p to avoid float overflow over many iterations
        double p0 = p[0];
        for (int v = 0; v < n; ++v) p[v] -= p0;

        phi = compute_state(G, p, y, d);
    }

    auto t_end = Clock::now();
    double def_l1 = 0.0, def_l2 = 0.0;
    for (int v = 0; v < n; ++v) {
        def_l1 += std::fabs(d[v]);
        def_l2 += d[v] * d[v];
    }
    def_l2 = std::sqrt(def_l2);

    if (out_p) std::memcpy(out_p, p.data(), sizeof(double) * n);
    if (out_y) std::memcpy(out_y, y.data(), sizeof(double) * m);

    res->iters = it;
    res->status = status;
    res->wall_ms = std::chrono::duration<double, std::milli>(t_end - t_start).count();
    res->final_phi = phi;
    res->final_def_l1 = def_l1;
    res->final_def_l2 = def_l2;
    res->avg_gain_ratio = (ratio_cnt > 0) ? std::exp(sum_log_ratio / ratio_cnt) : 1.0;
    res->min_gain_ratio = (ratio_cnt > 0) ? min_ratio : 1.0;
    res->total_scan_ms = total_scan_ms;
    res->total_dir_ms = total_dir_ms;
}

} // extern "C"
