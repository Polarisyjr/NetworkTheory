// One length bucket. The input keeps immutable edge IDs and tail/head slots.
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <utility>
#include <vector>

using Pair = std::pair<int, int>;
using IDs = std::set<int>;

struct Edge {
    Pair ends;
    int gradient;
    int length;
    bool live = true;
};

struct Delta {
    IDs add, drop, change;  // stable IDs in change have new endpoints or attributes
};

class BundleIndex {
    std::map<Pair, std::set<Pair>> groups; // ordered by (gradient, edge ID)
    std::vector<Edge> edges;
    std::vector<int> degrees;

    void insert(int id) {
        const Edge& e = edges.at(id);
        groups[e.ends].emplace(e.gradient, id);
    }
    void erase(int id) {
        const Edge& e = edges.at(id);
        auto it = groups.find(e.ends);
        it->second.erase({e.gradient, id});
        if (it->second.empty()) groups.erase(it);
    }
    IDs extrema(const std::set<Pair>& keys) const {
        IDs result;
        for (auto key : keys) {
            auto it = groups.find(key);
            if (it == groups.end()) continue;
            result.insert(it->second.begin()->second);
            result.insert(it->second.rbegin()->second);
        }
        return result;
    }
    Delta changes(const IDs& before, const IDs& after, const IDs& edited) const {
        Delta d;
        for (int id : before) if (!after.count(id)) d.drop.insert(id);
        for (int id : after) {
            if (!before.count(id)) d.add.insert(id);
            else if (edited.count(id)) d.change.insert(id);
        }
        return d;
    }

public:
    BundleIndex(int n, std::vector<Edge> initial) : edges(std::move(initial)), degrees(n) {
        for (int id = 0; id < static_cast<int>(edges.size()); ++id) {
            const auto& e = edges[id];
            ++degrees.at(e.ends.first);
            ++degrees.at(e.ends.second);
            insert(id);
        }
    }
    const Edge& edge(int id) const { return edges.at(id); }
    int vertices() const { return static_cast<int>(degrees.size()); }
    int bundles() const { return static_cast<int>(groups.size()); }
    int witness(int id, bool positive) const {
        const auto& e = edges.at(id);
        assert(e.live);
        const auto& group = groups.at(e.ends);
        return positive ? group.rbegin()->second : group.begin()->second;
    }
    IDs initial_output() const {
        IDs out;
        for (const auto& item : groups) {
            out.insert(item.second.begin()->second);
            out.insert(item.second.rbegin()->second);
        }
        return out;
    }
    Delta remove(int id) {
        auto& e = edges.at(id);
        assert(e.live);
        std::set<Pair> keys{e.ends};
        IDs before = extrema(keys);
        erase(id);
        --degrees[e.ends.first];
        --degrees[e.ends.second];
        e.live = false;
        return changes(before, extrema(keys), {});
    }
    Delta set_gradient(int id, int gradient) {
        auto& e = edges.at(id);
        assert(e.live);
        if (gradient == e.gradient) return {};
        std::set<Pair> keys{e.ends};
        IDs before = extrema(keys);
        erase(id);
        e.gradient = gradient;
        insert(id);
        return changes(before, extrema(keys), {id});
    }
    // slots contain the smaller side's half-edges, (edge ID, 0=tail or 1=head).
    Delta split(int u, const std::vector<Pair>& slots) {
        const int fresh = vertices();
        const int moved = static_cast<int>(slots.size());
        assert(moved <= degrees.at(u) / 2);
        std::map<int, Pair> new_ends;
        std::set<Pair> keys;
        IDs edited;
        for (auto [id, slot] : slots) {
            const auto& e = edges.at(id);
            assert(e.live && (slot == 0 || slot == 1));
            Pair& next = new_ends.emplace(id, e.ends).first->second;
            int& endpoint = slot == 0 ? next.first : next.second;
            assert(endpoint == u);
            endpoint = fresh;
            keys.insert(e.ends);
            edited.insert(id);
        }
        for (const auto& item : new_ends) keys.insert(item.second);
        IDs before = extrema(keys);
        for (auto [id, next] : new_ends) {
            erase(id);
            edges[id].ends = next;
            insert(id);
        }
        degrees[u] -= moved;
        degrees.push_back(moved);
        return changes(before, extrema(keys), edited);
    }
};

// Independent checks. The receiver only learns about IDs listed in the delta.
using View = std::map<int, Edge>;

template<class Index>
void replay(View& view, const Index& index, const Delta& d) {
    for (int id : d.drop) { assert(view.count(id)); view.erase(id); }
    for (int id : d.add) { assert(!view.count(id)); view[id] = index.edge(id); }
    for (int id : d.change) { assert(view.count(id)); view[id] = index.edge(id); }
}

Pair optimum(const std::vector<Edge>& edges, int vertices) {
    // Every nonzero circulation decomposes into sign-compatible simple cycles.
    // {-1,0,1} assignments include all of these, also loops and two-edge cycles.
    std::vector<int> balance(vertices);
    Pair best{0, 1};
    auto enumerate = [&](auto&& self, size_t i, int gain, int length) -> void {
        if (i == edges.size()) {
            if (length && std::all_of(balance.begin(), balance.end(), [](int x){ return x == 0; })
                && std::abs(gain) * best.second > best.first * length)
                best = {std::abs(gain), length};
            return;
        }
        const auto& e = edges[i];
        for (int f : {-1, 0, 1}) {
            balance[e.ends.first] -= f;
            balance[e.ends.second] += f;
            self(self, i+1, gain + f*e.gradient, length + std::abs(f)*e.length);
            balance[e.ends.first] += f;
            balance[e.ends.second] -= f;
        }
    };
    enumerate(enumerate, 0, 0, 0);
    return best;
}

void check(const std::vector<Edge>& original, const BundleIndex& index, const View& view) {
    std::map<Pair, std::vector<Pair>> grouped;
    std::vector<Edge> full, reduced;
    for (int i = 0; i < static_cast<int>(original.size()); ++i) {
        const Edge& e = original[i];
        if (!e.live) continue;
        grouped[e.ends].emplace_back(e.gradient, i);
        full.push_back(e);
        for (bool positive : {false, true}) {
            int w = index.witness(i, positive);
            assert(view.count(w) && view.at(w).ends == e.ends);
            assert(view.at(w).length <= 2*e.length);
            assert(positive ? view.at(w).gradient >= e.gradient : view.at(w).gradient <= e.gradient);
        }
    }
    IDs expected, received;
    for (auto& item : grouped) {
        auto mm = std::minmax_element(item.second.begin(), item.second.end());
        expected.insert(mm.first->second);
        expected.insert(mm.second->second);
    }
    for (auto [id, e] : view) {
        received.insert(id);
        const auto& ref = original.at(id);
        assert(ref.live && e.ends == ref.ends && e.gradient == ref.gradient && e.length == ref.length);
        reduced.push_back(e);
    }
    assert(received == expected);
    auto [gx, lx] = optimum(full, index.vertices());
    auto [gh, lh] = optimum(reduced, index.vertices());
    assert(gh*lx <= gx*lh && gx*lh <= 2*gh*lx);
}

void mixed_trials() {
    std::mt19937 rng(81457);
    for (int trial = 0; trial < 160; ++trial) {
        std::vector<Edge> x;
        for (int i = 0; i < 8; ++i)
            x.push_back({{int(rng()%3), int(rng()%3)}, int(rng()%9)-4, 1+int(rng()%2)});
        BundleIndex index(3, x);
        View view;
        replay(view, index, {index.initial_output(), {}, {}});
        check(x, index, view);
        for (int t = 0; t < 12; ++t) {
            std::vector<int> live;
            for (int i=0; i<8; ++i) if (x[i].live) live.push_back(i);
            if (live.empty()) break;
            int id = live[rng()%live.size()];
            Delta delta;
            switch (rng()%3) {
            case 0:
                id = view.begin()->first; // adversary deletes a published representative
                x[id].live = false;
                delta = index.remove(id);
                break;
            case 1:
                x[id].gradient = int(rng()%13)-6;
                delta = index.set_gradient(id, x[id].gradient);
                break;
            default: {
                int u = x[id].ends.first;
                std::vector<Pair> slots;
                for (int j : live) {
                    if (x[j].ends.first == u) slots.emplace_back(j,0);
                    if (x[j].ends.second == u) slots.emplace_back(j,1);
                }
                std::shuffle(slots.begin(), slots.end(), rng);
                slots.resize(slots.size()/2);
                for (auto [j, s] : slots)
                    (s == 0 ? x[j].ends.first : x[j].ends.second) = index.vertices();
                delta = index.split(u, slots);
            }}
            replay(view, index, delta);
            check(x, index, view);
        }
    }
    std::cout << "160 mixed traces passed exact ratio, witness, and receiver checks\n";
}

void bridge_attack(int k) {
    std::vector<Edge> x;
    for (int i=0; i<k; ++i) {
        x.push_back({{0, 2+i}, 0, 1});
        x.push_back({{1, 2+k+i}, 0, 1});
        x.push_back({{0, 1}, i, 1+i%2});
    }
    BundleIndex index(2*k+2, x);
    int changes = 0;
    for (int left=k; left>0; --left) {
        // Remove the actual maximum-gradient bridge. The first bridge survives to the last step.
        int target = index.witness(2, true);
        auto d = index.remove(target);
        assert(d.drop == IDs{target} && d.change.empty() && d.add.size() <= 1);
        changes += d.drop.size() + d.add.size();
        if (left > 1) assert(index.edge(index.witness(2, true)).live);
    }
    assert(index.bundles() == 2*k && changes == 2*k-2);
    std::cout << k << " adaptive bridge deletions, " << changes << " emitted edits\n";
}

// Online tree-component repair. The quotient uses the same two-extrema index.
class TreeRepair {
    std::vector<Edge> x;
    std::vector<IDs> adj; // half-edge 2*id is the tail
    std::vector<int> ancestor, component, parent, up_step, depth, potential;
    std::vector<bool> in_tree;
    BundleIndex quotient;
    IDs representatives, published;
    int forest_damage = 0;

    int endpoint(int slot) const {
        const auto& ends = x[slot/2].ends;
        return slot%2 ? ends.second : ends.first;
    }
    std::vector<Edge> quotient_edges() const {
        std::vector<Edge> q = x;
        for (auto& e : q) {
            e.gradient -= potential[e.ends.second] - potential[e.ends.first];
            e.ends = {0,0};
        }
        return q;
    }

    // One successful advance scans exactly one live physical half-edge.
    // The two queues visit disjoint parts of the cut forest.
    struct Walk {
        const TreeRepair& graph;
        std::vector<int> vertices;
        IDs seen;
        std::vector<Pair> slots;
        size_t pos = 0;
        IDs::const_iterator next;

        Walk(const TreeRepair& g, int start) : graph(g), vertices{start}, seen{start},
                                               next(g.adj[start].begin()) {}
        bool advance() {
            while (pos < vertices.size()) {
                if (next == graph.adj[vertices[pos]].end()) {
                    ++pos;
                    if (pos < vertices.size()) next = graph.adj[vertices[pos]].begin();
                    continue;
                }
                int s = *next++;
                slots.emplace_back(s/2, s%2);
                if (graph.in_tree[s/2]) {
                    int v = graph.endpoint(s^1);
                    if (seen.insert(v).second) vertices.push_back(v);
                }
                return true;
            }
            return false;
        }
    };

    Delta refine(int u, int v) {
        assert(component[u] == component[v]);
        Walk left(*this,u), right(*this,v);
        Walk* small = &left;
        while (left.advance()) {
            if (!right.advance()) { small = &right; break; }
        }
        int old = component[u], fresh = quotient.vertices();
        for (int w : small->vertices) component[w] = fresh;
        ++forest_damage;
        return quotient.split(old, small->slots);
    }
    void append_walk(int start, int end, std::vector<int>& walk) const {
        int a = ancestor[start], b = ancestor[end];
        std::vector<int> down;
        while (a != b) {
            if (depth[a] >= depth[b]) {
                walk.push_back(up_step[a]);
                a = parent[a];
            } else {
                down.push_back(-up_step[b]);
                b = parent[b];
            }
        }
        walk.insert(walk.end(),down.rbegin(),down.rend());
    }
    Delta publish(const std::vector<Delta>& internal, const IDs& physical) {
        IDs touched=physical;
        for (const auto& d : internal) {
            for (int i : d.drop) { representatives.erase(i); touched.insert(i); }
            for (int i : d.add) { representatives.insert(i); touched.insert(i); }
            // Quotient component IDs are private. Only physical endpoint edits leave this level.
        }
        Delta result;
        for (int i : touched) {
            bool keep=x[i].live && (in_tree[i] || representatives.count(i));
            if (keep && published.insert(i).second) result.add.insert(i);
            else if (keep && physical.count(i)) result.change.insert(i);
            else if (!keep && published.erase(i)) result.drop.insert(i);
        }
        return result;
    }

public:
    TreeRepair(int n, std::vector<Edge> initial) :
        x(std::move(initial)), adj(n), ancestor(n), component(n,0), parent(n,-1),
        up_step(n), depth(n), potential(n), in_tree(x.size(),false), quotient(1,{}) {
        assert(n > 0);
        for (int i=0; i<static_cast<int>(x.size()); ++i) {
            adj[x[i].ends.first].insert(2*i);
            adj[x[i].ends.second].insert(2*i+1);
        }
        for (int v=0; v<n; ++v) ancestor[v]=v;
        std::vector<int> bfs{0};
        parent[0]=0;
        for (size_t j=0; j<bfs.size(); ++j) {
            int u=bfs[j];
            for (int s : adj[u]) {
                int v=endpoint(s^1);
                if (parent[v]>=0) continue;
                int id=s/2, sign=s%2 ? -1 : 1;
                parent[v]=u;
                up_step[v]=-sign*(id+1);
                depth[v]=depth[u]+1;
                potential[v]=potential[u]+sign*x[id].gradient;
                in_tree[id]=true;
                bfs.push_back(v);
            }
        }
        assert(static_cast<int>(bfs.size())==n);
        quotient=BundleIndex(1,quotient_edges());
        representatives=quotient.initial_output();
        published=representatives;
        for (int i=0; i<static_cast<int>(x.size()); ++i)
            if (in_tree[i]) published.insert(i);
    }
    int vertices() const { return static_cast<int>(adj.size()); }
    int height() const { return *std::max_element(depth.begin(),depth.end()); }
    int parts() const { return forest_damage+1; }
    const IDs& snapshot() const { return published; }
    const Edge& edge(int id) const { return x.at(id); }
    Delta remove(int id) {
        const auto [u,v]=x.at(id).ends;
        assert(x[id].live);
        auto d=quotient.remove(id);
        x[id].live=false;
        adj[u].erase(2*id);
        adj[v].erase(2*id+1);
        if (in_tree[id]) return publish({d,refine(u,v)},{id});
        return publish({d},{id});
    }
    Delta split(int u,const std::vector<Pair>& slots) {
        assert(slots.size() <= adj[u].size()/2);
        int fresh=vertices();
        adj.emplace_back();
        component.push_back(component.at(u));
        ancestor.push_back(ancestor.at(u));
        IDs physical;
        for (auto [id,end] : slots) {
            int s=2*id+end;
            assert(endpoint(s)==u && adj[u].count(s));
            (end ? x[id].ends.second : x[id].ends.first)=fresh;
            adj[u].erase(s);
            adj[fresh].insert(s);
            physical.insert(id);
        }
        return publish({refine(u,fresh)},physical);
    }
    std::vector<int> witness(int id,bool positive) const {
        assert(x.at(id).live);
        if (in_tree[id]) return {id+1};
        int w=quotient.witness(id,positive);
        auto [u,v]=x[id].ends;
        auto [a,b]=x[w].ends;
        assert(component[u]==component[a] && component[v]==component[b]);
        std::vector<int> walk;
        append_walk(u,a,walk);
        walk.push_back(w+1);
        append_walk(b,v,walk);
        return walk;
    }
};

void tree_trials() {
    std::mt19937 rng(19527);
    for (int trial=0; trial<90; ++trial) {
        int n = trial < 75 ? 4 : 18;
        std::vector<Edge> x;
        for(int v=1; v<n; ++v) x.push_back({{v-1,v},int(rng()%7)-3,1+int(rng()%2)});
        for(int i=0; i<(n==4 ? 4 : 180); ++i)
            x.push_back({{int(rng()%n),int(rng()%n)},int(rng()%9)-4,1+int(rng()%2)});
        TreeRepair ds(n,x);
        View receiver;
        replay(receiver,ds,{ds.snapshot(),{},{}});
        for(int t=0; t<18; ++t) {
            auto out=ds.snapshot();
            assert(out.size() <= static_cast<size_t>(n-1+2*ds.parts()*ds.parts()));
            std::vector<Edge> full, reduced;
            assert(receiver.size()==out.size());
            for (int id : out) {
                assert(x[id].live && receiver.at(id).ends==x[id].ends);
                reduced.push_back(receiver.at(id));
            }
            int sigma=2*(4*ds.height()+1);
            for(int i=0; i<static_cast<int>(x.size()); ++i) {
                const auto& e=x[i];
                if (!e.live) continue;
                full.push_back(e);
                for (bool positive : {false,true}) {
                    int u=e.ends.first,gain=0,length=0;
                    for (int s : ds.witness(i,positive)) {
                        int id=std::abs(s)-1;
                        assert(out.count(id));
                        const auto& h=x[id];
                        auto [a,b]=h.ends;
                        if(s<0) std::swap(a,b);
                        assert(u==a);
                        u=b;
                        gain+=(s>0 ? 1 : -1)*h.gradient;
                        length+=h.length;
                    }
                    assert(u==e.ends.second && length<=sigma*e.length);
                    assert(positive ? gain>=e.gradient : gain<=e.gradient);
                }
            }
            if(full.empty()) break;
            if(n==4) {
                auto [g,l]=optimum(full,ds.vertices());
                auto [gh,lh]=optimum(reduced,ds.vertices());
                assert(g*lh<=sigma*gh*l && gh*l<=g*lh);
            }
            if(t%3==2) {
                auto it=out.begin();
                std::advance(it,rng()%out.size());
                x[*it].live=false;
                replay(receiver,ds,ds.remove(*it));
            } else {
                int u=int(rng()%ds.vertices());
                std::vector<Pair> slots;
                for (int j=0; j<static_cast<int>(x.size()); ++j) {
                    if (!x[j].live) continue;
                    if (x[j].ends.first==u) slots.emplace_back(j,0);
                    if (x[j].ends.second==u) slots.emplace_back(j,1);
                }
                std::shuffle(slots.begin(),slots.end(),rng);
                slots.resize(slots.size()/2);
                for(auto [j,s] : slots)
                    (s ? x[j].ends.second : x[j].ends.first)=ds.vertices();
                replay(receiver,ds,ds.split(u,slots));
            }
        }
    }
    std::cout << "90 online tree-component traces passed signed witness and size checks\n";
}

void tree_fragmentation_attack() {
    constexpr int a=32, r=128;
    std::vector<Edge> x;
    for (int i=0; i<a; ++i)
        for (int j=0; j<r; ++j) x.push_back({{i,a+j},i-j,1});
    TreeRepair ds(a+r,x);
    View receiver;
    replay(receiver,ds,{ds.snapshot(),{},{}});
    // BFS root 0 discovers all right vertices, and right vertex a discovers
    // the remaining left vertices. These IDs are the entire initial tree.
    for (int j=0; j<r; ++j) replay(receiver,ds,ds.remove(j));
    for (int i=1; i<a; ++i) replay(receiver,ds,ds.remove(i*r));
    assert(ds.parts()==a+r);
    assert(receiver.size()==(a-1)*(r-1) && ds.snapshot().size()==receiver.size());
    std::cout << a+r-1 << " tree deletions, " << receiver.size()
              << " surviving simple edges published\n";
}

int main() {
    // ID tie-breaking selects the two long extremes. The short parallel cycle
    // has exactly twice their ratio, so the factor two can be attained.
    std::vector<Edge> tight{
        {{0,1},0,2}, {{0,1},0,1}, {{0,1},2,1}, {{0,1},2,2}
    };
    auto full = optimum(tight, 2);
    BundleIndex index(2, tight);
    assert(index.initial_output() == (IDs{0,3}));
    auto reduced = optimum({tight[0], tight[3]}, 2);
    assert(full.first * reduced.second == 2 * reduced.first * full.second);
    tree_trials();
    tree_fragmentation_attack();
    mixed_trials();
    bridge_attack(4096);
}
