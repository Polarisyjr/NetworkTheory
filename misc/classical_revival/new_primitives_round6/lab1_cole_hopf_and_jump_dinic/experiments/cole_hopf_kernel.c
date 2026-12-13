/*
 * cole_hopf_kernel.c — Exact O(m) log-space Cole-Hopf forward/backward DP
 * and O(m) tropical shortest-path dual certificate on any DAG.
 */
#include <math.h>
#include <float.h>

static const double NEG_INF = -1e300;
static const double POS_INF =  1e300;

/*
 * Exact log-space forward/backward Cole-Hopf pass on DAG.
 *   edge e = (u -> v) has log-weight: prior_logq[e] - w[e] / tau.
 * Computes:
 *   alpha[v] = log psi^fwd_v  (alpha[s] = 0)
 *   beta[u]  = log psi^bwd_u  (beta[t]  = 0)
 *   prob[e]  = exp(alpha[u] + prior_logq[e] - w[e]/tau + beta[v] - logZ)
 * Returns logZ = alpha[t].
 */
double ch_eval_dag(
    int n, int m, int s, int t,
    const int *topo,
    const int *in_ptr, const int *in_u, const int *in_eid,
    const int *out_ptr, const int *out_v, const int *out_eid,
    const int *edge_u, const int *edge_v,
    const double *w, const double *prior_logq, double tau,
    double *alpha, double *beta, double *prob
) {
    const double inv_tau = 1.0 / tau;
    for (int i = 0; i < n; ++i) {
        alpha[i] = NEG_INF;
        beta[i] = NEG_INF;
    }
    alpha[s] = 0.0;
    beta[t] = 0.0;

    /* Forward pass in topological order */
    for (int idx = 0; idx < n; ++idx) {
        int v = topo[idx];
        if (v == s) continue;
        int start = in_ptr[v], end = in_ptr[v + 1];
        if (start == end) continue;
        double mx = NEG_INF;
        for (int p = start; p < end; ++p) {
            int u = in_u[p];
            if (alpha[u] <= NEG_INF * 0.5) continue;
            int e = in_eid[p];
            double val = alpha[u] + prior_logq[e] - w[e] * inv_tau;
            if (val > mx) mx = val;
        }
        if (mx <= NEG_INF * 0.5) continue;
        double sum_exp = 0.0;
        for (int p = start; p < end; ++p) {
            int u = in_u[p];
            if (alpha[u] <= NEG_INF * 0.5) continue;
            int e = in_eid[p];
            double val = alpha[u] + prior_logq[e] - w[e] * inv_tau;
            sum_exp += exp(val - mx);
        }
        alpha[v] = mx + log(sum_exp);
    }

    double logZ = alpha[t];
    if (logZ <= NEG_INF * 0.5) {
        for (int e = 0; e < m; ++e) prob[e] = 0.0;
        return NEG_INF;
    }

    /* Backward pass in reverse topological order */
    for (int idx = n - 1; idx >= 0; --idx) {
        int u = topo[idx];
        if (u == t) continue;
        int start = out_ptr[u], end = out_ptr[u + 1];
        if (start == end) continue;
        double mx = NEG_INF;
        for (int p = start; p < end; ++p) {
            int v = out_v[p];
            if (beta[v] <= NEG_INF * 0.5) continue;
            int e = out_eid[p];
            double val = beta[v] + prior_logq[e] - w[e] * inv_tau;
            if (val > mx) mx = val;
        }
        if (mx <= NEG_INF * 0.5) continue;
        double sum_exp = 0.0;
        for (int p = start; p < end; ++p) {
            int v = out_v[p];
            if (beta[v] <= NEG_INF * 0.5) continue;
            int e = out_eid[p];
            double val = beta[v] + prior_logq[e] - w[e] * inv_tau;
            sum_exp += exp(val - mx);
        }
        beta[u] = mx + log(sum_exp);
    }

    /* Edge marginal path probabilities */
    for (int e = 0; e < m; ++e) {
        int u = edge_u[e], v = edge_v[e];
        if (alpha[u] <= NEG_INF * 0.5 || beta[v] <= NEG_INF * 0.5) {
            prob[e] = 0.0;
        } else {
            double lp = alpha[u] + prior_logq[e] - w[e] * inv_tau + beta[v] - logZ;
            prob[e] = (lp < -700.0) ? 0.0 : exp(lp);
        }
    }
    return logZ;
}

/*
 * Exact O(m) tropical shortest s-t path length under non-negative weights w.
 */
double ch_shortest_path_dag(
    int n, int s, int t,
    const int *topo,
    const int *in_ptr, const int *in_u, const int *in_eid,
    const double *w,
    double *dist
) {
    for (int i = 0; i < n; ++i) dist[i] = POS_INF;
    dist[s] = 0.0;
    for (int idx = 0; idx < n; ++idx) {
        int v = topo[idx];
        if (v == s) continue;
        int start = in_ptr[v], end = in_ptr[v + 1];
        double best = POS_INF;
        for (int p = start; p < end; ++p) {
            int u = in_u[p];
            if (dist[u] >= POS_INF * 0.5) continue;
            double cand = dist[u] + w[in_eid[p]];
            if (cand < best) best = cand;
        }
        dist[v] = best;
    }
    return dist[t];
}
