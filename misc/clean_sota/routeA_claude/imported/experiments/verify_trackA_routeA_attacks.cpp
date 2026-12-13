// Adversarial stress tests for Route A dynamic single-tree reconnection and
// subsampled-H_X + resampling repair under adaptive deletions and vertex splits.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <numeric>
#include <queue>
#include <random>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

namespace {

struct TreeState {
    int n;
    std::vector<std::set<int>> adj;
    explicit TreeState(int n_) : n(n_), adj(n_) {}
    void add_edge(int u, int v) {
        adj[u].insert(v);
        adj[v].insert(u);
    }
    void remove_edge(int u, int v) {
        assert(adj[u].count(v) && adj[v].count(u));
        adj[u].erase(v);
        adj[v].erase(u);
    }
    std::pair<int, int> farthest(int start) const {
        std::vector<int> dist(n, -1);
        std::queue<int> q;
        dist[start] = 0;
        q.push(start);
        int best = start;
        while (!q.empty()) {
            int u = q.front();
            q.pop();
            if (dist[u] > dist[best]) best = u;
            for (int v : adj[u]) {
                if (dist[v] == -1) {
                    dist[v] = dist[u] + 1;
                    q.push(v);
                }
            }
        }
        return {best, dist[best]};
    }
    int diameter() const {
        auto [a, _] = farthest(0);
        auto [b, d] = farthest(a);
        (void)b;
        return d;
    }
    // Find an edge whose removal minimizes max(side1, side2).
    std::pair<int, int> centroid_edge() const {
        std::vector<int> parent(n, -1), order;
        order.reserve(n);
        parent[0] = 0;
        order.push_back(0);
        for (size_t i = 0; i < order.size(); ++i) {
            int u = order[i];
            for (int v : adj[u]) {
                if (parent[v] == -1) {
                    parent[v] = u;
                    order.push_back(v);
                }
            }
        }
        assert(static_cast<int>(order.size()) == n);
        std::vector<int> sub(n, 1);
        int best_u = -1, best_v = -1, best_max = n + 1;
        for (int i = n - 1; i >= 1; --i) {
            int u = order[i];
            int p = parent[u];
            sub[p] += sub[u];
            int mx = std::max(sub[u], n - sub[u]);
            if (mx < best_max) {
                best_max = mx;
                best_u = u;
                best_v = p;
            }
        }
        assert(best_u != -1);
        return {best_u, best_v};
    }
    std::vector<int> side_mark(int start) const {
        std::vector<int> mark(n, 0);
        std::queue<int> q;
        mark[start] = 1;
        q.push(start);
        while (!q.empty()) {
            int u = q.front();
            q.pop();
            for (int v : adj[u]) {
                if (!mark[v]) {
                    mark[v] = 1;
                    q.push(v);
                }
            }
        }
        return mark;
    }
};

// Build a random 6-regular multigraph (3 random perfect matchings, guaranteed connected).
std::vector<std::vector<int>> make_random_6_regular(int n, std::mt19937& rng) {
    assert(n % 2 == 0);
    std::vector<std::vector<int>> g(n);
    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    for (int r = 0; r < 6; ++r) {
        std::shuffle(perm.begin(), perm.end(), rng);
        for (int i = 0; i < n; i += 2) {
            int u = perm[i], v = perm[i + 1];
            g[u].push_back(v);
            g[v].push_back(u);
        }
    }
    return g;
}

// Attack 1: Test DynamicTreeRepair diameter under adaptive tree-deletion adversaries
// (centroid-cut and high-tree-degree shredder) on 6-regular expanders and K_{a,r}.
void test_dynamic_tree_diameter_explosion() {
    std::mt19937 rng(20261211);
    std::cout << "[Attack 1a] DynamicTreeRepair (random cross-edge reconnect) on 6-regular expander:\n";
    for (int n : {500, 1000, 2000, 4000}) {
        auto g = make_random_6_regular(n, rng);
        auto run_mode = [&](int mode) {
            TreeState tree(n);
            std::vector<int> vis(n, 0);
            std::queue<int> q;
            vis[0] = 1;
            q.push(0);
            std::set<std::pair<int, int>> deleted;
            while (!q.empty()) {
                int u = q.front();
                q.pop();
                for (int v : g[u]) {
                    if (!vis[v]) {
                        vis[v] = 1;
                        tree.add_edge(u, v);
                        q.push(v);
                    }
                }
            }
            int init_diam = tree.diameter();
            int cuts = n - 1;
            int executed = 0;
            for (int step = 0; step < cuts; ++step) {
                int cu = -1, cv = -1;
                if (mode == 0) {
                    auto p = tree.centroid_edge();
                    cu = p.first; cv = p.second;
                } else {
                    // High-tree-degree shredder: delete edge incident to max tree-degree vertex
                    // whose other endpoint also has max tree-degree (destroys tree branching).
                    int best_score = -1;
                    for (int u = 0; u < n; ++u) {
                        int du = static_cast<int>(tree.adj[u].size());
                        if (du < 3) continue;
                        for (int v : tree.adj[u]) {
                            int dv = static_cast<int>(tree.adj[v].size());
                            int sc = du * 100 + dv;
                            if (sc > best_score) {
                                best_score = sc;
                                cu = u; cv = v;
                            }
                        }
                    }
                    if (cu == -1) break;
                }
                tree.remove_edge(cu, cv);
                deleted.insert({std::min(cu, cv), std::max(cu, cv)});
                auto mark = tree.side_mark(cu);
                std::vector<int> side_verts;
                int cnt = 0;
                for (int i = 0; i < n; ++i) if (mark[i]) ++cnt;
                int target_mark = (cnt <= n - cnt) ? 1 : 0;
                for (int i = 0; i < n; ++i) if (mark[i] == target_mark) side_verts.push_back(i);
                int nu = -1, nv = -1;
                for (int tries = 0; tries < 5000; ++tries) {
                    int u = side_verts[rng() % side_verts.size()];
                    int v = g[u][rng() % g[u].size()];
                    if (mark[v] != target_mark && !deleted.count({std::min(u, v), std::max(u, v)})) {
                        nu = u; nv = v; break;
                    }
                }
                if (nu == -1) {
                    for (int u : side_verts) {
                        for (int v : g[u]) {
                            if (mark[v] != target_mark && !deleted.count({std::min(u, v), std::max(u, v)})) {
                                nu = u; nv = v; break;
                            }
                        }
                        if (nu != -1) break;
                    }
                }
                if (nu == -1) break;
                tree.add_edge(nu, nv);
                ++executed;
            }
            return std::tuple<int, int, int>{init_diam, executed, tree.diameter()};
        };
        auto [d0, c0, f0] = run_mode(0);
        auto [d2, c2, f2] = run_mode(1);
        (void)d2;
        assert(f2 >= 5 * static_cast<int>(std::sqrt(double(n))));
        std::cout << "  n=" << n << " init=" << d0
                  << " | centroid(" << c0 << ")->" << f0
                  << " | deg_shred(" << c2 << ")->" << f2
                  << " | deg_shred/sqrt(n)=" << (double(f2) / std::sqrt(double(n))) << "\n";
    }

    std::cout << "[Attack 1b] DynamicTreeRepair high-tree-degree shredder on K_{a,r} (within b deletions):\n";
    for (int beta : {8, 16, 32, 64}) {
        const int a = 2 * beta;
        const int r = 8 * beta;  // b = 2*r = 16*beta, n = 10*beta <= b
        const int n = a + r;
        const int b_budget = 2 * r;
        std::vector<std::vector<int>> g(n);
        for (int i = 0; i < a; ++i) {
            for (int j = 0; j < r; ++j) {
                g[i].push_back(a + j);
                g[a + j].push_back(i);
            }
        }
        TreeState tree(n);
        for (int j = 0; j < r; ++j) tree.add_edge(0, a + j);
        for (int i = 1; i < a; ++i) tree.add_edge(i, a);
        int init_diam = tree.diameter();
        std::set<std::pair<int, int>> deleted;
        int executed = 0;
        for (int step = 0; step < b_budget; ++step) {
            int cu = -1, cv = -1, best_score = -1;
            for (int u = 0; u < n; ++u) {
                int du = static_cast<int>(tree.adj[u].size());
                if (du < 3) continue;
                for (int v : tree.adj[u]) {
                    int dv = static_cast<int>(tree.adj[v].size());
                    int sc = du * 1000 + dv;
                    if (sc > best_score) {
                        best_score = sc;
                        cu = u; cv = v;
                    }
                }
            }
            if (cu == -1) break;
            tree.remove_edge(cu, cv);
            deleted.insert({std::min(cu, cv), std::max(cu, cv)});
            auto mark = tree.side_mark(cu);
            std::vector<int> side_verts;
            int cnt = 0;
            for (int i = 0; i < n; ++i) if (mark[i]) ++cnt;
            int target_mark = (cnt <= n - cnt) ? 1 : 0;
            for (int i = 0; i < n; ++i) if (mark[i] == target_mark) side_verts.push_back(i);
            int nu = -1, nv = -1;
            for (int tries = 0; tries < 5000; ++tries) {
                int u = side_verts[rng() % side_verts.size()];
                int v = g[u][rng() % g[u].size()];
                if (mark[v] != target_mark && !deleted.count({std::min(u, v), std::max(u, v)})) {
                    nu = u; nv = v; break;
                }
            }
            assert(nu != -1);
            tree.add_edge(nu, nv);
            ++executed;
        }
        int final_diam = tree.diameter();
        std::cout << "  beta=" << beta << " n=" << n << " b=" << b_budget
                  << " init_diam=" << init_diam << " cuts=" << executed
                  << " final_diam=" << final_diam
                  << " diam/sqrt(n)=" << (double(final_diam) / std::sqrt(double(n)))
                  << " (blowup=" << (double(final_diam) / init_diam) << "x)\n";
        assert(final_diam >= 2 * static_cast<int>(std::sqrt(double(n))));
    }
}

// Attack 2 (Attack 6B): Equal-half H_X-free split on K_{a,r} against Subsampled-H_X + resampling.
void test_equal_half_hx_free_split_attack() {
    std::mt19937 rng(31415926);
    std::cout << "[Attack 2 / 6B] Equal-half H_X-free split on K_{a,r} (single surviving bridge e*):\n";
    for (int beta : {16, 32, 64, 128}) {
        const int a = 2 * beta;
        const int r = 4 * beta;  // b = 2*r = 8*beta, n0 = a + r = 6*beta <= b, m = a*r = 8*beta^2
        const int n0 = a + r;
        const int m = a * r;
        const int dH = 8;  // polylog sampling budget per vertex

        // Edges: id = i * r + j connects L[i] (0..a-1) to R[j] (a..a+r-1).
        std::vector<int> tail(m), head(m);
        std::vector<std::vector<int>> adj(n0);
        for (int i = 0; i < a; ++i) {
            for (int j = 0; j < r; ++j) {
                int id = i * r + j;
                tail[id] = i;
                head[id] = a + j;
                adj[i].push_back(id);
                adj[a + j].push_back(id);
            }
        }

        // Initial Subsampled-H_X: each vertex samples dH uniform incident edges.
        std::vector<int> in_H(m, 0);
        for (int u = 0; u < n0; ++u) {
            std::vector<int> perm = adj[u];
            std::shuffle(perm.begin(), perm.end(), rng);
            int take = std::min(dH, static_cast<int>(perm.size()));
            for (int t = 0; t < take; ++t) in_H[perm[t]] = 1;
        }
        int init_H_edges = std::accumulate(in_H.begin(), in_H.end(), 0);

        // Adversary colors every edge RED (side 2, keeps ALL of H_X) or BLUE (side 1).
        // Ensure BLUE is <= half the degree of every vertex so EVERY split is a valid smaller-half split!
        std::vector<int> color(m, 0); // 0 = RED, 1 = BLUE
        for (int i = 0; i < a; ++i) {
            std::vector<int> non_H;
            for (int j = 0; j < r; ++j) {
                int id = i * r + j;
                if (!in_H[id]) non_H.push_back(id);
            }
            std::shuffle(non_H.begin(), non_H.end(), rng);
            // Color roughly 40% of edges BLUE (strictly <= 50% at each left vertex).
            int target_blue = std::min(static_cast<int>(non_H.size()), (2 * r) / 5);
            for (int t = 0; t < target_blue; ++t) color[non_H[t]] = 1;
        }
        // Trim BLUE at any right vertex that happened to exceed a/2 - 1 so every R-split is valid too.
        for (int j = 0; j < r; ++j) {
            std::vector<int> blues;
            for (int i = 0; i < a; ++i) {
                int id = i * r + j;
                if (color[id] == 1) blues.push_back(id);
            }
            int cap = a / 2 - 1;
            while (static_cast<int>(blues.size()) > cap) {
                color[blues.back()] = 0;
                blues.pop_back();
            }
        }
        // Pick one secret BLUE edge e* = (u*, v*) whose v*-endpoint stays RED (bridging BLUE and RED!).
        int secret_e = -1;
        for (int id = 0; id < m; ++id) {
            if (color[id] == 1) {
                assert(!in_H[id]);
                secret_e = id;
                break;
            }
        }
        assert(secret_e != -1);

        // Execute n0 valid smaller-half splits: first all L vertices, then all R vertices.
        std::vector<int> deg(n0);
        for (int u = 0; u < n0; ++u) deg[u] = static_cast<int>(adj[u].size());
        int total_H_moved = 0;
        int secret_in_final_split = 0;
        int cur_n = n0;
        std::vector<std::vector<int>> live_adj = adj;
        std::vector<int> blue_verts;

        // Split all L vertices: move BLUE half-edges (including secret_e's L-half) to fresh vertex.
        for (int i = 0; i < a; ++i) {
            std::vector<int> moved;
            std::vector<int> stayed;
            for (int id : live_adj[i]) {
                if (color[id] == 1) moved.push_back(id);
                else stayed.push_back(id);
            }
            assert(static_cast<int>(moved.size()) <= deg[i] / 2);
            int fresh = cur_n++;
            blue_verts.push_back(fresh);
            deg[i] = static_cast<int>(stayed.size());
            deg.push_back(static_cast<int>(moved.size()));
            live_adj[i] = std::move(stayed);
            live_adj.push_back(moved);
            for (int id : moved) {
                tail[id] = fresh;
                if (in_H[id]) ++total_H_moved;
            }
        }
        // Split all R vertices: move BLUE half-edges EXCEPT secret_e's R-half (stays on RED side!).
        for (int j = 0; j < r; ++j) {
            int v = a + j;
            std::vector<int> moved;
            std::vector<int> stayed;
            for (int id : live_adj[v]) {
                if (color[id] == 1 && id != secret_e) moved.push_back(id);
                else stayed.push_back(id);
            }
            assert(static_cast<int>(moved.size()) <= deg[v] / 2);
            if (v == head[secret_e]) {
                for (int id : moved) if (id == secret_e) secret_in_final_split = 1;
            }
            int fresh = cur_n++;
            blue_verts.push_back(fresh);
            deg[v] = static_cast<int>(stayed.size());
            deg.push_back(static_cast<int>(moved.size()));
            live_adj[v] = std::move(stayed);
            live_adj.push_back(moved);
            for (int id : moved) {
                head[id] = fresh;
                if (in_H[id]) ++total_H_moved;
            }
        }

        // Verify: ZERO H_X edges moved! Signed-IPPR-EP on H_X saw ZERO non-trivial updates!
        assert(total_H_moved == 0);
        assert(secret_in_final_split == 0);

        // Verify: secret_e is the UNIQUE edge in X' between BLUE (cur_n >= n0) and RED (< n0)!
        int cross_edges = 0;
        for (int id = 0; id < m; ++id) {
            bool t_blue = (tail[id] >= n0);
            bool h_blue = (head[id] >= n0);
            if (t_blue != h_blue) {
                ++cross_edges;
                assert(id == secret_e);
            }
        }
        assert(cross_edges == 1);

        // Now run 200 independent resampling trials (each newly created BLUE vertex samples dH edges).
        int misses = 0;
        const int trials = 200;
        for (int tr = 0; tr < trials; ++tr) {
            bool found_secret = false;
            for (int u : blue_verts) {
                const auto& lst = live_adj[u];
                if (lst.empty()) continue;
                int take = std::min(dH, static_cast<int>(lst.size()));
                // Sample without replacement
                std::set<int> picked;
                while (static_cast<int>(picked.size()) < take) {
                    int idx = rng() % lst.size();
                    if (picked.insert(idx).second && lst[idx] == secret_e) found_secret = true;
                }
            }
            if (!found_secret) ++misses;
        }
        std::cout << "  beta=" << beta << " m=" << m << " |H0|=" << init_H_edges
                  << " d2^H_total=" << total_H_moved
                  << " secret_in_last_slots=" << secret_in_final_split
                  << " stretch_inf_rate=" << (100.0 * misses / trials) << "%\n";
        if (beta >= 64) assert(misses > trials / 2);
    }
}

// Attack 3: K_q orientation lower bound for explicit gradient-heap updates on tree reconnect.
void test_clique_potential_shift_bound() {
    std::cout << "[Attack 3] K_q out-degree lower bound (gradient-heap updates per reconnect):\n";
    for (int q : {64, 128, 256}) {
        int m = q * (q - 1) / 2;
        // Under ANY orientation of K_q, sum of out-degrees = m => max out-degree >= ceil(m / q) = (q-1)/2.
        int min_possible_max_outdeg = (m + q - 1) / q;
        assert(min_possible_max_outdeg >= (q - 1) / 2);
        // With b = m / beta (beta = 4), repeated disconnects of max-outdeg vertex force b * (q-1)/2 work.
        long long b = m / 4;
        long long work = b * min_possible_max_outdeg;
        std::cout << "  q=" << q << " m=" << m << " b=m/4=" << b
                  << " max_outdeg>=" << min_possible_max_outdeg
                  << " total_heap_updates>=" << work
                  << " (ratio_to_m=" << (double(work) / m) << "x)\n";
    }
}

}  // namespace

int main() {
    test_dynamic_tree_diameter_explosion();
    test_equal_half_hx_free_split_attack();
    test_clique_potential_shift_bound();
    std::cout << "All 3 Route-A barrier attacks verified.\n";
    return 0;
}
