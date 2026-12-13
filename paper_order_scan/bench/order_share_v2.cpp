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

    Graph(int n_, int m_, const int* tail_, const int* head_,
          const double* cap_, const double* anchor_, const double* b_)
        : n(n_), m(m_), tail(tail_), head(head_), cap(cap_), anchor(anchor_), b(b_) {}
};

// Compute clipped flow y, deficit d = b - Dy, and dual objective Phi(p)
static double compute_state(const Graph& G, const std::vector<double>& p,
                            std::vector<double>& y, std::vector<double>& d) {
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

// Exact dual gain Phi(p + q) - Phi(p)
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
        gain -= 0.5L * (a * a - (b_ > 0.0L ? b_ * b_ : 0.0L));
    }
    return (double)gain;
}

struct Edge1D {
    double weight;  // Delta_{e,b} (for 1D-LS, equals K)
    double K;       // full edge span |q0[u] - q0[v]|
    double off;
    double cap_rem;
};

// Solve 1D monotone concave equation:
//   sum_i weight_i * clip(t * K_i - off_i, 0, cap_rem_i) = lin
// Returns t >= 0, or -1.0 if violated cut (max_drain < lin).
static double solve_1d_newton(const Edge1D* edges, int count, double lin,
                              double max_drain, double t_init) {
    if (lin <= 1e-15) return 0.0;
    if (max_drain < lin * (1.0 - 1e-11)) return -1.0;

    auto eval = [&](double t, double& deriv, double& nh) {
        deriv = lin;
        nh = 0.0;
        for (int i = 0; i < count; ++i) {
            const Edge1D& ed = edges[i];
            double s = t * ed.K;
            if (s <= ed.off) continue;
            double z = s - ed.off;
            if (z >= ed.cap_rem) {
                deriv -= ed.weight * ed.cap_rem;
            } else {
                deriv -= ed.weight * z;
                nh += ed.weight * ed.K;
            }
        }
    };

    double lo = 0.0, hi = (t_init > 1e-6 && t_init < 1e8) ? t_init : 1.0;
    double drv = 0.0, nh = 0.0;
    eval(hi, drv, nh);
    int expand = 0;
    if (drv > 0.0) {
        while (drv > 0.0 && expand < 70) {
            lo = hi;
            hi *= 2.0;
            eval(hi, drv, nh);
            expand++;
        }
        if (drv > 0.0) return -1.0;
    } else {
        // Bracket tighter if hi overshot hugely
        while (expand < 10 && hi > 1e-12) {
            double mid = 0.5 * hi;
            double md = 0.0, mnh = 0.0;
            eval(mid, md, mnh);
            if (md <= 0.0) {
                hi = mid;
                drv = md;
                nh = mnh;
                expand++;
            } else {
                lo = mid;
                break;
            }
        }
    }

    double t = 0.5 * (lo + hi);
    for (int it = 0; it < 30; ++it) {
        eval(t, drv, nh);
        if (std::fabs(drv) <= 1e-10 * lin) break;
        if (drv > 0.0) lo = t;
        else hi = t;
        if (hi - lo <= 1e-11 * (1.0 + t)) break;
        if (nh > 1e-30) {
            double tn = t + drv / nh;
            if (tn > lo && tn < hi) {
                t = tn;
                continue;
            }
        }
        t = 0.5 * (lo + hi);
    }
    return t;
}

// Fast exact 1D line search using reusable buffer
static double exact_line_search_1d(const Graph& G, const std::vector<double>& p,
                                   const std::vector<double>& y,
                                   const std::vector<double>& d,
                                   const std::vector<double>& q0,
                                   std::vector<Edge1D>& buf,
                                   double t_hint,
                                   double& out_gain) {
    long double lin = 0.0L;
    for (int v = 0; v < G.n; ++v) lin += (long double)d[v] * (long double)q0[v];
    if (lin <= 1e-16L) {
        out_gain = 0.0;
        return 0.0;
    }
    buf.clear();
    double max_drain = 0.0;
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
        if (cap_rem <= 1e-15) continue;
        buf.push_back({adq, adq, off, cap_rem});
        max_drain += adq * cap_rem;
    }
    double t = solve_1d_newton(buf.data(), (int)buf.size(), (double)lin, max_drain, t_hint);
    if (t < 0.0) {
        out_gain = 1e300;
        return -1.0;
    }
    long double gain = lin * (long double)t;
    for (const auto& ed : buf) {
        double s = t * ed.K;
        if (s <= ed.off) continue;
        long double a = (long double)s - (long double)ed.off;
        long double b_ = a - (long double)ed.cap_rem;
        gain -= 0.5L * (a * a - (b_ > 0.0L ? b_ * b_ : 0.0L));
    }
    out_gain = (double)gain;
    return t;
}

// ============================================================================
// Block-OrderShare(H): Exact H-Block Non-Uniform Order Line Search
// - Partitions sorted q0 gaps into H contiguous quantile blocks.
// - Ties gap multipliers within each block to a common scalar t_b >= 0.
// - ZERO 2m breakpoint sort, ZERO segment tree! Every bucket fits in L1/L2 cache!
// - MATHEMATICAL GUARANTEE: Exact domination over 1D-LS (Phi_BlockOS >= Phi_1D)
//   for EVERY H >= 1, via exact Jensen splitting across the H blocks!
// ============================================================================
struct BlockOSScratch {
    std::vector<std::pair<double, int>> qv;
    std::vector<int> pos_of;
    std::vector<int> blk_of_gap;
    std::vector<int> bnd_idx;
    std::vector<double> bnd_val;
    std::vector<double> L_blk;
    std::vector<double> max_drain_blk;
    std::vector<int> blk_cnt;
    std::vector<int> blk_off;
    std::vector<int> blk_cur;
    std::vector<Edge1D> flat_edges;
    std::vector<double> t_blk;
    // Per-edge pre-decoded active info
    struct ActEdge {
        int b1, b2;
        double q_hi, q_lo, K, off, cap_rem;
    };
    std::vector<ActEdge> act_edges;
};

static bool block_order_share_step(
    const Graph& G, const std::vector<double>& p,
    const std::vector<double>& y, const std::vector<double>& d,
    const std::vector<double>& q0,
    int H_req,
    BlockOSScratch& sc,
    double& t_hint,
    std::vector<double>& out_q,
    double& out_gain
) {
    int n = G.n, m = G.m;
    sc.qv.resize(n);
    for (int v = 0; v < n; ++v) sc.qv[v] = {q0[v], v};
    std::sort(sc.qv.begin(), sc.qv.end(), [](const auto& a, const auto& b) {
        return a.first > b.first;
    });

    double qmax = sc.qv[0].first, qmin = sc.qv[n - 1].first;
    double span = qmax - qmin;
    if (span <= 1e-18) {
        out_q.assign(n, 0.0);
        out_gain = 0.0;
        return true;
    }

    int H = std::max(1, std::min(H_req, n - 1));
    sc.pos_of.resize(n);
    for (int idx = 0; idx < n; ++idx) sc.pos_of[sc.qv[idx].second] = idx;

    // Hybrid quantile + value-gap split:
    // Equal-count quantile boundaries J_0=0, ..., J_H = n-1
    sc.bnd_idx.resize(H + 1);
    sc.bnd_val.resize(H + 1);
    for (int b = 0; b <= H; ++b) {
        int j = (int)((long long)b * (n - 1) / H);
        sc.bnd_idx[b] = j;
        sc.bnd_val[b] = sc.qv[j].first;
    }

    sc.blk_of_gap.resize(n - 1);
    sc.L_blk.assign(H, 0.0);
    long double pref = 0.0L;
    int cur_b = 0;
    for (int j = 0; j < n - 1; ++j) {
        while (cur_b + 1 < H && j >= sc.bnd_idx[cur_b + 1]) cur_b++;
        sc.blk_of_gap[j] = cur_b;
        pref += (long double)d[sc.qv[j].second];
        double gj = sc.qv[j].first - sc.qv[j + 1].first;
        sc.L_blk[cur_b] += (double)pref * gj;
    }

    // Pass 1: filter active edges & count per-bucket entries
    sc.blk_cnt.assign(H, 0);
    sc.max_drain_blk.assign(H, 0.0);
    sc.act_edges.clear();
    sc.act_edges.reserve(m);

    for (int e = 0; e < m; ++e) {
        int u = G.tail[e], v = G.head[e];
        double qu = q0[u], qv_ = q0[v];
        if (qu == qv_) continue;
        int pu = sc.pos_of[u], pv = sc.pos_of[v];
        double t0 = G.anchor[e] + p[u] - p[v];
        double ye = y[e];
        int l, k;
        double q_hi, q_lo, cap_rem, off;
        if (pu < pv) {
            l = pu; k = pv;
            q_hi = qu; q_lo = qv_;
            cap_rem = G.cap[e] - ye;
            off = t0 < 0.0 ? -t0 : 0.0;
        } else {
            l = pv; k = pu;
            q_hi = qv_; q_lo = qu;
            cap_rem = ye;
            off = t0 > G.cap[e] ? (t0 - G.cap[e]) : 0.0;
        }
        if (cap_rem <= 1e-15) continue;
        double K = q_hi - q_lo;
        if (K <= 1e-18) continue;

        int b1 = sc.blk_of_gap[l];
        int b2 = sc.blk_of_gap[k - 1];
        sc.act_edges.push_back({b1, b2, q_hi, q_lo, K, off, cap_rem});

        if (b1 == b2) {
            sc.blk_cnt[b1]++;
            sc.max_drain_blk[b1] += K * cap_rem;
        } else {
            double d1 = q_hi - sc.bnd_val[b1 + 1];
            if (d1 > 0.0) { sc.blk_cnt[b1]++; sc.max_drain_blk[b1] += d1 * cap_rem; }
            for (int b = b1 + 1; b < b2; ++b) {
                double db = sc.bnd_val[b] - sc.bnd_val[b + 1];
                if (db > 0.0) { sc.blk_cnt[b]++; sc.max_drain_blk[b] += db * cap_rem; }
            }
            double d2 = sc.bnd_val[b2] - q_lo;
            if (d2 > 0.0) { sc.blk_cnt[b2]++; sc.max_drain_blk[b2] += d2 * cap_rem; }
        }
    }

    // Build flat CSR for all H buckets
    sc.blk_off.resize(H + 1);
    sc.blk_off[0] = 0;
    for (int b = 0; b < H; ++b) sc.blk_off[b + 1] = sc.blk_off[b] + sc.blk_cnt[b];
    sc.flat_edges.resize(sc.blk_off[H]);
    sc.blk_cur.assign(sc.blk_off.begin(), sc.blk_off.begin() + H);

    for (const auto& ae : sc.act_edges) {
        if (ae.b1 == ae.b2) {
            sc.flat_edges[sc.blk_cur[ae.b1]++] = {ae.K, ae.K, ae.off, ae.cap_rem};
        } else {
            double d1 = ae.q_hi - sc.bnd_val[ae.b1 + 1];
            if (d1 > 0.0) sc.flat_edges[sc.blk_cur[ae.b1]++] = {d1, ae.K, ae.off, ae.cap_rem};
            for (int b = ae.b1 + 1; b < ae.b2; ++b) {
                double db = sc.bnd_val[b] - sc.bnd_val[b + 1];
                if (db > 0.0) sc.flat_edges[sc.blk_cur[b]++] = {db, ae.K, ae.off, ae.cap_rem};
            }
            double d2 = sc.bnd_val[ae.b2] - ae.q_lo;
            if (d2 > 0.0) sc.flat_edges[sc.blk_cur[ae.b2]++] = {d2, ae.K, ae.off, ae.cap_rem};
        }
    }

    // Solve H completely independent L1/L2-cache-resident 1D concave equations
    sc.t_blk.assign(H, 0.0);
    double running_hint = (t_hint > 1e-6) ? t_hint : 1.0;
    double sum_t = 0.0;
    int pos_t = 0;
    for (int b = 0; b < H; ++b) {
        if (sc.L_blk[b] <= 1e-15) {
            sc.t_blk[b] = 0.0;
            continue;
        }
        int start = sc.blk_off[b];
        int cnt = sc.blk_cnt[b];
        double tb = solve_1d_newton(
            sc.flat_edges.data() + start, cnt,
            sc.L_blk[b], sc.max_drain_blk[b], running_hint
        );
        if (tb < 0.0) return false; // Exact violated cut!
        sc.t_blk[b] = tb;
        if (tb > 1e-9) {
            running_hint = tb;
            sum_t += tb;
            pos_t++;
        }
    }
    if (pos_t > 0) t_hint = sum_t / pos_t;

    // Reconstruct out_q via suffix sum
    out_q.resize(n);
    double acc = 0.0;
    out_q[sc.qv[n - 1].second] = 0.0;
    for (int j = n - 2; j >= 0; --j) {
        double gj = sc.qv[j].first - sc.qv[j + 1].first;
        acc += sc.t_blk[sc.blk_of_gap[j]] * gj;
        out_q[sc.qv[j].second] = acc;
    }
    out_gain = exact_dual_gain(G, p, y, d, out_q);
    return true;
}

// Sparse Jacobi-PCG for (D diag(w) D^T) x = rhs (grounded at v=0)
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
    r[0] = 0.0;
    double rhs_norm2 = 0.0;
    for (int v = 1; v < n; ++v) rhs_norm2 += r[v] * r[v];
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
        std::fill(Ap.begin(), Ap.end(), 0.0);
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
        for (int v = 1; v < n; ++v) dir[v] = z[v] + beta * dir[v];
        rz = rz_new;
    }
}

// Limited-Memory BFGS (for MAXIMIZING Phi(p) with gradient g = d(p), i.e., minimizing -Phi)
struct LBFGSState {
    int n, mem;
    std::vector<std::vector<double>> S, Y;
    std::vector<double> rho;
    int count = 0;
    int head = 0;

    LBFGSState(int n_, int mem_) : n(n_), mem(mem_), S(mem_), Y(mem_), rho(mem_, 0.0) {}

    void reset() { count = 0; head = 0; }

    void push(const std::vector<double>& s, const std::vector<double>& y) {
        double sy = 0.0, s2 = 0.0, y2 = 0.0;
        for (int i = 0; i < n; ++i) {
            sy += s[i] * y[i];
            s2 += s[i] * s[i];
            y2 += y[i] * y[i];
        }
        if (sy <= 1e-12 * std::sqrt(s2 * y2) || sy <= 1e-24) return;
        S[head] = s;
        Y[head] = y;
        rho[head] = 1.0 / sy;
        head = (head + 1) % mem;
        if (count < mem) count++;
    }

    // Compute ascent direction q0 = H_k * d (with optional H0 = scalar gamma or PCG)
    void compute_dir(const std::vector<double>& d, std::vector<double>& q0,
                     const Graph* G_pre, const std::vector<double>* w_pre,
                     int pre_cg_iters) {
        // Minimize f = -Phi => grad f = -d, descent dir = -H_k (-d) = +H_k d
        std::vector<double> q = d;
        std::vector<double> alpha(count, 0.0);
        for (int k = 0; k < count; ++k) {
            int idx = (head - 1 - k + mem) % mem;
            double sq = 0.0;
            for (int i = 0; i < n; ++i) sq += S[idx][i] * q[i];
            alpha[k] = rho[idx] * sq;
            for (int i = 0; i < n; ++i) q[i] -= alpha[k] * Y[idx][i];
        }

        std::vector<double> r(n, 0.0);
        if (G_pre && w_pre && pre_cg_iters > 0) {
            solve_laplacian_pcg(*G_pre, *w_pre, q, r, pre_cg_iters, 1e-2);
        } else if (count > 0) {
            int last = (head - 1 + mem) % mem;
            double yy = 0.0;
            for (int i = 0; i < n; ++i) yy += Y[last][i] * Y[last][i];
            double gamma = (yy > 1e-24) ? (1.0 / (rho[last] * yy)) : 1.0;
            for (int i = 0; i < n; ++i) r[i] = gamma * q[i];
        } else {
            r = q;
        }

        for (int k = count - 1; k >= 0; --k) {
            int idx = (head - 1 - k + mem) % mem;
            double yr = 0.0;
            for (int i = 0; i < n; ++i) yr += Y[idx][i] * r[i];
            double beta = rho[idx] * yr;
            double diff = alpha[k] - beta;
            for (int i = 0; i < n; ++i) r[i] += S[idx][i] * diff;
        }
        q0.swap(r);
    }
};

struct BenchResult {
    int iters;
    int status;
    double wall_ms;
    double final_phi;
    double final_def_l1;
    double final_def_l2;
    double avg_gain_ratio;
    double min_gain_ratio;
    double total_scan_ms;
    double total_dir_ms;
};

extern "C" {

// outer_mode:
//   0 = ActLap-PCG (pure active-weighted Laplacian PCG)
//   1 = Plain L-BFGS (O(m_mem * n), zero Laplacian!)
//   2 = Preconditioned L-BFGS (L-BFGS with fast ActLap-PCG as H0!)
// search_mode:
//   0 = Exact 1D Line Search
//   1 = Block-OrderShare(H_blocks)
//   2 = Hybrid: Block-OrderShare every hybrid_k iters, else Exact 1D-LS
void run_dual_solver_v2(
    int n, int m,
    const int* tail, const int* head,
    const double* cap, const double* anchor, const double* b,
    int outer_mode, int search_mode, int H_blocks, int hybrid_k,
    int lbfgs_mem, int max_iters, int cg_iters, double cg_rtol,
    double active_eps, double stop_def_l1,
    int audit_domination,
    double* out_p, double* out_y,
    BenchResult* res
) {
    Graph G(n, m, tail, head, cap, anchor, b);
    std::vector<double> p(n, 0.0), p_prev(n, 0.0), y(m, 0.0), d(n, 0.0), d_prev(n, 0.0);
    std::vector<double> q0(n, 0.0), q_step(n, 0.0), w(m, 1.0);
    std::vector<double> s_vec(n, 0.0), y_vec(n, 0.0);
    std::vector<Edge1D> buf1d;
    buf1d.reserve(m);
    BlockOSScratch sc;
    LBFGSState lbfgs(n, std::max(1, lbfgs_mem));

    auto t_start = Clock::now();
    double total_scan_ms = 0.0, total_dir_ms = 0.0;
    double phi = compute_state(G, p, y, d);
    double t_hint = 1.0;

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

        // 1. Direction computation
        auto td0 = Clock::now();
        if (outer_mode == 0) {
            for (int e = 0; e < m; ++e)
                w[e] = (y[e] > 1e-12 && y[e] < cap[e] - 1e-12) ? 1.0 : active_eps;
            solve_laplacian_pcg(G, w, d, q0, cg_iters, cg_rtol);
        } else if (outer_mode == 1) {
            lbfgs.compute_dir(d, q0, nullptr, nullptr, 0);
        } else {
            for (int e = 0; e < m; ++e)
                w[e] = (y[e] > 1e-12 && y[e] < cap[e] - 1e-12) ? 1.0 : active_eps;
            lbfgs.compute_dir(d, q0, &G, &w, cg_iters);
        }

        long double dot_dq = 0.0L;
        for (int v = 0; v < n; ++v) dot_dq += (long double)d[v] * (long double)q0[v];
        if (dot_dq <= 1e-24L) {
            if (outer_mode != 0) lbfgs.reset();
            if (outer_mode == 2) {
                solve_laplacian_pcg(G, w, d, q0, cg_iters, cg_rtol);
            } else {
                q0 = d;
            }
        }
        auto td1 = Clock::now();
        total_dir_ms += std::chrono::duration<double, std::milli>(td1 - td0).count();

        // Save previous state for L-BFGS update
        if (outer_mode != 0) {
            p_prev = p;
            d_prev = d;
        }

        // 2. Line search / Block-OrderShare
        auto ts0 = Clock::now();
        bool use_bos = (search_mode == 1) || (search_mode == 2 && (it % std::max(1, hybrid_k) == 0));
        if (!use_bos) {
            double gain1d = 0.0;
            double t = exact_line_search_1d(G, p, y, d, q0, buf1d, t_hint, gain1d);
            if (t < 0.0) { status = 2; break; }
            if (t > 1e-9) t_hint = t;
            for (int v = 0; v < n; ++v) p[v] += t * q0[v];
        } else {
            double gain_sh = 0.0;
            bool ok = block_order_share_step(G, p, y, d, q0, H_blocks, sc, t_hint, q_step, gain_sh);
            if (!ok) { status = 2; break; }

            if (audit_domination) {
                double gain1d = 0.0;
                double t1d = exact_line_search_1d(G, p, y, d, q0, buf1d, t_hint, gain1d);
                if (t1d >= 0.0 && gain1d > 1e-12) {
                    double rat = gain_sh / gain1d;
                    if (rat < min_ratio) min_ratio = rat;
                    if (rat > 0.0) {
                        sum_log_ratio += std::log(rat);
                        ratio_cnt++;
                    }
                }
            }
            if (gain_sh <= 0.0) {
                double gain1d = 0.0;
                double t = exact_line_search_1d(G, p, y, d, q0, buf1d, t_hint, gain1d);
                if (t < 0.0) { status = 2; break; }
                for (int v = 0; v < n; ++v) p[v] += t * q0[v];
            } else {
                for (int v = 0; v < n; ++v) p[v] += q_step[v];
            }
        }
        auto ts1 = Clock::now();
        total_scan_ms += std::chrono::duration<double, std::milli>(ts1 - ts0).count();

        // Update L-BFGS pairs BEFORE re-centering p (or shift both consistently)
        phi = compute_state(G, p, y, d);
        if (outer_mode != 0) {
            double s_mean = 0.0;
            for (int v = 0; v < n; ++v) {
                s_vec[v] = p[v] - p_prev[v];
                s_mean += s_vec[v];
                y_vec[v] = d_prev[v] - d[v]; // -(grad_new - grad_old) for min(-Phi)
            }
            s_mean /= (double)n;
            for (int v = 0; v < n; ++v) s_vec[v] -= s_mean;
            lbfgs.push(s_vec, y_vec);
        }

        double p0 = p[0];
        for (int v = 0; v < n; ++v) p[v] -= p0;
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
