// =====================================================================
//  ④ グラフ・探索特化テンプレート（前半）  [C++20 / 単一ファイル]
//  ---------------------------------------------------------------------
//  部品:
//    BitGraph            : N ≤ 128 のビットセット隣接行列。辺の反転・次数・共通近傍が popcount で速い
//    degree_seq / canon  : 不変量（ソート済み次数列）、小さいグラフ（N ≤ 8）の正準形
//    RollbackUF          : 巻き戻し可能な Union-Find（経路圧縮なし・サイズ併合で O(log n)）
//                          snapshot() → 何度か unite → rollback(snap) で元に戻る。差分評価の試行に使う
//    zero_one_bfs        : 辺の重みが 0/1 のグラフの最短路 O(V+E)
//    dijkstra            : 一般の非負重み。到達したら止める版。親配列も返せる
//    grid_astar          : グリッド上の A*（マンハッタン距離 × 最小コストを下界にする）
//    restore_path        : dijkstra の親配列から経路を復元
//    Dinic               : 最大流（二部マッチング・容量付き割り当て・最小カット）
//    MinCostFlow         : 最小費用流（ポテンシャル付きダイクストラ）。容量や複数割り当てのある重み付き割り当て
//    dijkstra_decrease   : 辺を足した・重みを下げたときの距離の差分更新（変わった所だけ広げる）
//    kruskal             : 最小全域木（森）。辺の番号を返す
//    Lowlink             : 関節点と橋を O(V + E) で一度に求める（非再帰 DFS、多重辺に対応）
//  ※ TSP 近傍は tsp/tsp_local_search.cpp（近傍リスト + don't-look bits）と焼きなましのデモ（sa/1〜5）にある
//  デモ: 入力が空なら、各部品を乱数インスタンスで動かして自己検査（A* = ダイクストラ、
//        巻き戻し後の一致、並べ替えで正準形が不変）し、所要時間を cerr に出す
// =====================================================================
#include <bits/stdc++.h>
using namespace std;

// ------------------------------- Timer -------------------------------
struct Timer {
    chrono::steady_clock::time_point st = chrono::steady_clock::now();
    double ms() const { return chrono::duration<double, milli>(chrono::steady_clock::now() - st).count(); }
};
// ----------------------------- XorShift64 ----------------------------
struct XorShift64 {
    uint64_t x;
    // 種は splitmix64 で攪拌してから使う（小さい種のままだと最初の出力が極端に小さく偏る）
    explicit XorShift64(uint64_t seed = 88172645463325252ULL) {
        uint64_t z = seed + 0x9E3779B97F4A7C15ULL;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        x = (z ^ (z >> 31)) | 1;
    }
    inline uint64_t next() { x ^= x << 7; x ^= x >> 9; return x; }
    inline uint32_t next_int(uint32_t n) { return (uint32_t)(((next() >> 32) * (uint64_t)n) >> 32); }
    inline double next_double() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};

// ------------------------------ BitGraph -----------------------------
template <int MAXN = 128>
struct BitGraph {
    static constexpr int W = (MAXN + 63) / 64;
    int n = 0;
    array<array<uint64_t, W>, MAXN> row{};
    void clear(int n_) { n = n_; for (int i = 0; i < n; i++) row[i].fill(0); }
    inline void toggle(int i, int j) { row[i][j >> 6] ^= 1ull << (j & 63); row[j][i >> 6] ^= 1ull << (i & 63); }
    inline bool has(int i, int j) const { return row[i][j >> 6] >> (j & 63) & 1; }
    inline int deg(int i) const { int d = 0; for (int w = 0; w < W; w++) d += __builtin_popcountll(row[i][w]); return d; }
    inline int common(int i, int j) const { int d = 0; for (int w = 0; w < W; w++) d += __builtin_popcountll(row[i][w] & row[j][w]); return d; }
    long long edges() const { long long s = 0; for (int i = 0; i < n; i++) s += deg(i); return s / 2; }
    // 三角形の数 = Σ_{i<j, 辺あり} 共通近傍 / 3
    long long triangles() const { long long s = 0; for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) if (has(i, j)) s += common(i, j); return s / 3; }
};
template <class G> vector<int> degree_seq(const G& g) {
    vector<int> d(g.n); for (int i = 0; i < g.n; i++) d[i] = g.deg(i); sort(d.begin(), d.end()); return d;
}
// 小さいグラフの正準形: 全順列で辺ビット列を作り最小値をとる（N ≤ 8、N! × N^2/2）
template <class G> uint64_t canon_small(const G& g) {
    int n = g.n; vector<int> p(n); iota(p.begin(), p.end(), 0);
    uint64_t best = UINT64_MAX;
    do {
        uint64_t m = 0; int k = 0;
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++, k++) if (g.has(p[i], p[j])) m |= 1ull << k;
        best = min(best, m);
    } while (next_permutation(p.begin(), p.end()));
    return best;
}

// ------------------------------ RollbackUF ---------------------------
struct RollbackUF {
    vector<int> par, sz;
    vector<pair<int, int>> hist;   // (子にした根, 併合前の親側サイズ)
    int comps;
    explicit RollbackUF(int n = 0) { init(n); }
    void init(int n) { par.resize(n); iota(par.begin(), par.end(), 0); sz.assign(n, 1); hist.clear(); comps = n; }
    int find(int x) const { while (par[x] != x) x = par[x]; return x; }   // 経路圧縮しない（巻き戻せるように）
    bool unite(int a, int b) {
        a = find(a); b = find(b);
        if (a == b) { hist.push_back({-1, -1}); return false; }
        if (sz[a] < sz[b]) swap(a, b);
        hist.push_back({b, sz[a]}); par[b] = a; sz[a] += sz[b]; comps--;
        return true;
    }
    size_t snapshot() const { return hist.size(); }
    void rollback(size_t snap) {
        while (hist.size() > snap) {
            auto [b, s] = hist.back(); hist.pop_back();
            if (b < 0) continue;
            int a = par[b]; par[b] = b; sz[a] = s; comps++;
        }
    }
};

// ------------------------------ 最短路 --------------------------------
struct Edge { int to; long long w; };
vector<long long> zero_one_bfs(const vector<vector<Edge>>& g, int s) {
    vector<long long> d(g.size(), LLONG_MAX); deque<int> dq; d[s] = 0; dq.push_back(s);
    while (!dq.empty()) {
        int u = dq.front(); dq.pop_front();
        for (auto [v, w] : g[u]) if (d[u] + w < d[v]) { d[v] = d[u] + w; if (w == 0) dq.push_front(v); else dq.push_back(v); }
    }
    return d;
}
// target >= 0 なら到達時点で止める。par を渡すと最短路木の親（始点と未到達は -1）を書く
vector<long long> dijkstra(const vector<vector<Edge>>& g, int s, int target = -1, vector<int>* par = nullptr) {
    vector<long long> d(g.size(), LLONG_MAX);
    if (par) par->assign(g.size(), -1);
    priority_queue<pair<long long, int>, vector<pair<long long, int>>, greater<>> pq;
    d[s] = 0; pq.push({0, s});
    while (!pq.empty()) {
        auto [du, u] = pq.top(); pq.pop();
        if (du > d[u]) continue;
        if (u == target) break;
        for (auto [v, w] : g[u]) if (du + w < d[v]) { d[v] = du + w; if (par) (*par)[v] = u; pq.push({d[v], v}); }
    }
    return d;
}
// par から s → t の頂点列を復元（到達不能なら空）
vector<int> restore_path(const vector<int>& par, int s, int t) {
    vector<int> p;
    for (int v = t; v != -1; v = par[v]) p.push_back(v);
    if (p.back() != s) return {};
    reverse(p.begin(), p.end());
    return p;
}
// グリッド A*: cost[v] はマス v に入るコスト（負なら壁）。min_cost × マンハッタン距離が許容的な下界
//   戻り値: 最短コスト（到達不能なら -1）と展開数
pair<long long, long long> grid_astar(int H, int W, const vector<int>& cost, int s, int t) {
    int mc = INT_MAX; for (int c : cost) if (c >= 0) mc = min(mc, c);
    auto h = [&](int v) { return (long long)mc * (abs(v / W - t / W) + abs(v % W - t % W)); };
    vector<long long> g(H * W, LLONG_MAX);
    priority_queue<pair<long long, int>, vector<pair<long long, int>>, greater<>> pq;
    g[s] = 0; pq.push({h(s), s});
    long long expanded = 0;
    const int DI[4] = {-1, 1, 0, 0}, DJ[4] = {0, 0, -1, 1};
    while (!pq.empty()) {
        auto [f, u] = pq.top(); pq.pop();
        if (f - h(u) > g[u]) continue;
        expanded++;
        if (u == t) return {g[u], expanded};
        int i = u / W, j = u % W;
        for (int d = 0; d < 4; d++) {
            int ni = i + DI[d], nj = j + DJ[d];
            if (ni < 0 || ni >= H || nj < 0 || nj >= W) continue;
            int v = ni * W + nj;
            if (cost[v] < 0) continue;
            long long ng = g[u] + cost[v];
            if (ng < g[v]) { g[v] = ng; pq.push({ng + h(v), v}); }
        }
    }
    return {-1, expanded};
}

// ------------------------- 最短路の差分更新 ----------------------------
//  辺 (u, v, w) を足した・重みを下げたとき、距離 d と親 par を作り直さずに直す（下がる方向だけ。上がる場合は全計算）
//  d[u] + w < d[v] なら v から先だけをダイクストラで広げる。変わる頂点が少なければ全計算よりずっと速い
//  戻り値: 距離が変わった頂点の数
int dijkstra_decrease(const vector<vector<Edge>>& g, vector<long long>& d, vector<int>& par, int u, int v, long long w) {
    if (d[u] == LLONG_MAX || d[u] + w >= d[v]) return 0;
    priority_queue<pair<long long, int>, vector<pair<long long, int>>, greater<>> pq;
    d[v] = d[u] + w; par[v] = u; pq.push({d[v], v});
    int changed = 0;
    while (!pq.empty()) {
        auto [dx, x] = pq.top(); pq.pop();
        if (dx > d[x]) continue;
        changed++;
        for (auto [y, wy] : g[x]) if (dx + wy < d[y]) { d[y] = dx + wy; par[y] = x; pq.push({d[y], y}); }
    }
    return changed;
}
// ------------------------------ 最小全域木 -------------------------------
//  クラスカル法。戻り値: (重みの和, 使った辺の番号)。連結でなければ最小全域森
struct WEdge { int a, b; long long w; };
pair<long long, vector<int>> kruskal(int n, const vector<WEdge>& es) {
    vector<int> ord(es.size()); iota(ord.begin(), ord.end(), 0);
    sort(ord.begin(), ord.end(), [&](int x, int y) { return es[x].w < es[y].w; });
    vector<int> p(n); iota(p.begin(), p.end(), 0);
    auto find = [&](int x) { while (p[x] != x) x = p[x] = p[p[x]]; return x; };
    long long sum = 0; vector<int> used;
    for (int k : ord) { int a = find(es[k].a), b = find(es[k].b); if (a == b) continue; p[a] = b; sum += es[k].w; used.push_back(k); }
    return {sum, used};
}
// ------------------------------ 関節点・橋 -------------------------------
//  lowlink（非再帰 DFS）。is_art[v] = v を消すと連結成分が増えるか、bridges = 消すと連結成分が増える辺の番号
//  グリッドで「このマスを取り除いても他がつながったままか」を一度に全部判定するのに使う（O(V + E)）
//  g[v] = {(隣の頂点, 辺の番号)}。多重辺は辺の番号で区別する
struct Lowlink {
    vector<int> ord, low; vector<char> is_art; vector<int> bridges;
    explicit Lowlink(const vector<vector<pair<int, int>>>& g) {
        const int n = (int)g.size();
        ord.assign(n, -1); low.assign(n, 0); is_art.assign(n, 0);
        int k = 0;
        vector<tuple<int, int, size_t>> st;   // (頂点, 親から来た辺の番号, 次に見る隣の位置)
        for (int r = 0; r < n; r++) {
            if (ord[r] >= 0) continue;
            int root_children = 0;
            ord[r] = low[r] = k++; st.push_back({r, -1, 0});
            while (!st.empty()) {
                auto& [v, pe, it] = st.back();
                if (it < g[v].size()) {
                    auto [to, id] = g[v][it++];
                    if (id == pe) continue;
                    if (ord[to] >= 0) { low[v] = min(low[v], ord[to]); continue; }
                    ord[to] = low[to] = k++;
                    if (v == r) root_children++;
                    st.push_back({to, id, 0});
                } else {
                    const int c = v, cpe = pe; st.pop_back();
                    if (st.empty()) break;
                    const int par = get<0>(st.back());
                    low[par] = min(low[par], low[c]);
                    if (par != r && low[c] >= ord[par]) is_art[par] = 1;
                    if (low[c] > ord[par]) bridges.push_back(cpe);
                }
            }
            if (root_children >= 2) is_art[r] = 1;
        }
    }
};

// ------------------------------- Dinic --------------------------------
//  最大流 O(V²E)（実用上はずっと速い）。容量付きの割り当て・二部マッチング・最小カットに
struct Dinic {
    struct E { int to, rev; long long cap; };
    vector<vector<E>> g; vector<int> level, it;
    explicit Dinic(int n) : g(n), level(n), it(n) {}
    int add_edge(int a, int b, long long c) { g[a].push_back({b, (int)g[b].size(), c}); g[b].push_back({a, (int)g[a].size() - 1, 0}); return (int)g[a].size() - 1; }
    bool bfs(int s, int t) {
        fill(level.begin(), level.end(), -1); level[s] = 0;
        queue<int> q; q.push(s);
        while (!q.empty()) { int v = q.front(); q.pop(); for (auto& e : g[v]) if (e.cap > 0 && level[e.to] < 0) { level[e.to] = level[v] + 1; q.push(e.to); } }
        return level[t] >= 0;
    }
    long long dfs(int v, int t, long long f) {
        if (v == t) return f;
        for (int& i = it[v]; i < (int)g[v].size(); i++) {
            E& e = g[v][i];
            if (e.cap > 0 && level[e.to] == level[v] + 1) { long long d = dfs(e.to, t, min(f, e.cap)); if (d > 0) { e.cap -= d; g[e.to][e.rev].cap += d; return d; } }
        }
        return 0;
    }
    long long max_flow(int s, int t) {
        long long fl = 0;
        while (bfs(s, t)) { fill(it.begin(), it.end(), 0); long long f; while ((f = dfs(s, t, LLONG_MAX)) > 0) fl += f; }
        return fl;
    }
};
// ---------------------------- MinCostFlow -----------------------------
//  最小費用流（ポテンシャル付きダイクストラ, 主双対法）。費用は非負を想定。flow(s, t, f) は流量 f を流した
//  ときの (流せた量, 費用)。重み付きの割り当て（ハンガリアンより一般: 容量・複数割り当て・下限なし）に
struct MinCostFlow {
    struct E { int to, rev; long long cap, cost; };
    vector<vector<E>> g;
    explicit MinCostFlow(int n) : g(n) {}
    void add_edge(int a, int b, long long cap, long long cost) { g[a].push_back({b, (int)g[b].size(), cap, cost}); g[b].push_back({a, (int)g[a].size() - 1, 0, -cost}); }
    pair<long long, long long> flow(int s, int t, long long f) {
        const int n = (int)g.size();
        vector<long long> h(n, 0), d(n);
        vector<int> pv(n), pe(n);
        long long fl = 0, cost = 0;
        while (fl < f) {
            fill(d.begin(), d.end(), LLONG_MAX); d[s] = 0;
            priority_queue<pair<long long, int>, vector<pair<long long, int>>, greater<>> pq; pq.push({0, s});
            while (!pq.empty()) {
                auto [dv, v] = pq.top(); pq.pop();
                if (dv > d[v]) continue;
                for (int i = 0; i < (int)g[v].size(); i++) {
                    E& e = g[v][i];
                    if (e.cap <= 0) continue;
                    long long nd = d[v] + e.cost + h[v] - h[e.to];
                    if (nd < d[e.to]) { d[e.to] = nd; pv[e.to] = v; pe[e.to] = i; pq.push({nd, e.to}); }
                }
            }
            if (d[t] == LLONG_MAX) break;
            for (int v = 0; v < n; v++) if (d[v] < LLONG_MAX) h[v] += d[v];
            long long add = f - fl;
            for (int v = t; v != s; v = pv[v]) add = min(add, g[pv[v]][pe[v]].cap);
            for (int v = t; v != s; v = pv[v]) { E& e = g[pv[v]][pe[v]]; e.cap -= add; g[v][e.rev].cap += add; }
            fl += add; cost += add * h[t];
        }
        return {fl, cost};
    }
};

// =====================================================================
//  デモ（自己検査）
// =====================================================================
int main() {
    Timer timer; XorShift64 rng(42);
    bool ok = true;
    // 1) BitGraph と不変量: 並べ替えても次数列・三角形数・正準形が変わらない
    {
        BitGraph<> g; g.clear(100);
        for (int i = 0; i < 100; i++) for (int j = i + 1; j < 100; j++) if (rng.next_double() < 0.3) g.toggle(i, j);
        vector<int> p(100); iota(p.begin(), p.end(), 0);
        for (int i = 99; i > 0; i--) swap(p[i], p[rng.next_int(i + 1)]);
        BitGraph<> h; h.clear(100);
        for (int i = 0; i < 100; i++) for (int j = i + 1; j < 100; j++) if (g.has(i, j)) h.toggle(p[i], p[j]);
        double t0 = timer.ms();
        bool same = degree_seq(g) == degree_seq(h) && g.triangles() == h.triangles();
        cerr << "[bitgraph] N=100 edges=" << g.edges() << " triangles=" << g.triangles() << " invariant=" << same
             << " time=" << fixed << setprecision(2) << timer.ms() - t0 << "ms\n";
        ok &= same;
        BitGraph<8> a; a.clear(6);
        for (int i = 0; i < 6; i++) for (int j = i + 1; j < 6; j++) if (rng.next_int(2)) a.toggle(i, j);
        BitGraph<8> b; b.clear(6);
        vector<int> q{3, 0, 5, 1, 4, 2};
        for (int i = 0; i < 6; i++) for (int j = i + 1; j < 6; j++) if (a.has(i, j)) b.toggle(q[i], q[j]);
        bool cs = canon_small(a) == canon_small(b);
        cerr << "[canon] N=6 canonical equal under permutation=" << cs << "\n";
        ok &= cs;
    }
    // 2) RollbackUF: 試しに併合して巻き戻すと元の状態に戻る
    {
        RollbackUF uf(1000);
        for (int k = 0; k < 500; k++) uf.unite(rng.next_int(1000), rng.next_int(1000));
        vector<int> before(1000); for (int i = 0; i < 1000; i++) before[i] = uf.find(i);
        int comps = uf.comps; size_t snap = uf.snapshot();
        for (int k = 0; k < 300; k++) uf.unite(rng.next_int(1000), rng.next_int(1000));
        int mid = uf.comps;
        uf.rollback(snap);
        bool same = uf.comps == comps;
        for (int i = 0; i < 1000; i++) same &= uf.find(i) == before[i];
        cerr << "[rollback_uf] comps " << comps << " -> " << mid << " -> rollback " << uf.comps << " restored=" << same << "\n";
        ok &= same;
    }
    // 3) 最短路: 0-1 BFS = ダイクストラ、グリッド A* = ダイクストラ
    {
        int V = 20000; vector<vector<Edge>> g(V);
        for (int k = 0; k < 80000; k++) { int a = rng.next_int(V), b = rng.next_int(V); long long w = rng.next_int(2); g[a].push_back({b, w}); g[b].push_back({a, w}); }
        double t0 = timer.ms(); auto d1 = zero_one_bfs(g, 0); double t1 = timer.ms(); auto d2 = dijkstra(g, 0); double t2 = timer.ms();
        bool same = d1 == d2;
        cerr << "[01bfs] V=" << V << " equal_to_dijkstra=" << same << " 01bfs=" << t1 - t0 << "ms dijkstra=" << t2 - t1 << "ms\n";
        ok &= same;

        int H = 200, W = 200; vector<int> cost(H * W);
        for (auto& c : cost) c = rng.next_double() < 0.2 ? -1 : 1 + (int)rng.next_int(9);
        int s = 0, t = H * W - 1; cost[s] = cost[t] = 1;
        vector<vector<Edge>> gg(H * W);
        for (int v = 0; v < H * W; v++) {
            if (cost[v] < 0) continue;
            int i = v / W, j = v % W;
            const int DI[4] = {-1, 1, 0, 0}, DJ[4] = {0, 0, -1, 1};
            for (int d = 0; d < 4; d++) { int ni = i + DI[d], nj = j + DJ[d]; if (ni < 0 || ni >= H || nj < 0 || nj >= W) continue; int u = ni * W + nj; if (cost[u] >= 0) gg[v].push_back({u, cost[u]}); }
        }
        t0 = timer.ms(); auto [da, ex] = grid_astar(H, W, cost, s, t); t1 = timer.ms(); vector<int> par; auto dd = dijkstra(gg, s, t, &par); t2 = timer.ms();
        long long ref = dd[t] == LLONG_MAX ? -1 : dd[t];
        {   // 経路復元: 復元した経路のコストが距離と一致するか
            auto p = restore_path(par, s, t);
            long long pc = 0; for (size_t k = 1; k < p.size(); k++) pc += cost[p[k]];
            bool pok = ref < 0 ? p.empty() : (pc == ref);
            cerr << "[path] restored " << p.size() << " vertices, cost=" << pc << " ok=" << pok << "\n";
            ok &= pok;
        }
        cerr << "[astar] 200x200 dist=" << da << " dijkstra=" << ref << " equal=" << (da == ref) << " expanded=" << ex << "/" << H * W
             << " astar=" << t1 - t0 << "ms dijkstra=" << t2 - t1 << "ms\n";
        ok &= da == ref;
    }
    {   // フロー: 二部グラフの最大マッチング（Dinic）と最小費用の完全割当（MinCostFlow）を総当たりと照合
        int bad = 0;
        for (int t = 0; t < 200; t++) {
            const int n = 1 + rng.next_int(6);
            vector<vector<int>> c(n, vector<int>(n)); vector<vector<char>> ok_e(n, vector<char>(n));
            for (auto& r : c) for (auto& x : r) x = rng.next_int(50);
            for (auto& r : ok_e) for (auto& x : r) x = rng.next_int(3) > 0;
            Dinic din(2 * n + 2); MinCostFlow mcf(2 * n + 2);
            for (int i = 0; i < n; i++) { din.add_edge(2 * n, i, 1); din.add_edge(n + i, 2 * n + 1, 1); mcf.add_edge(2 * n, i, 1, 0); mcf.add_edge(n + i, 2 * n + 1, 1, 0); }
            for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { if (ok_e[i][j]) din.add_edge(i, n + j, 1); mcf.add_edge(i, n + j, 1, c[i][j]); }
            const long long mf = din.max_flow(2 * n, 2 * n + 1);
            auto [fl, cost] = mcf.flow(2 * n, 2 * n + 1, n);
            vector<int> pm(n); iota(pm.begin(), pm.end(), 0);
            int best_match = 0; long long best_cost = LLONG_MAX;
            do {
                long long sc = 0; for (int i = 0; i < n; i++) sc += c[i][pm[i]];
                best_cost = min(best_cost, sc);
            } while (next_permutation(pm.begin(), pm.end()));
            // 最大マッチングの総当たり（部分集合 DP）
            vector<int> dp(1 << n, -1); dp[0] = 0;
            for (int i = 0; i < n; i++) { vector<int> nd = dp; for (int m = 0; m < (1 << n); m++) if (dp[m] >= 0) for (int j = 0; j < n; j++) if (ok_e[i][j] && !(m >> j & 1)) nd[m | 1 << j] = max(nd[m | 1 << j], dp[m] + 1); dp = nd; }
            best_match = *max_element(dp.begin(), dp.end());
            bad += (mf != best_match) || (fl != n) || (cost != best_cost);
        }
        cerr << "[flow] 200 random bipartite cases (Dinic matching / MinCostFlow assignment) vs brute force: mismatches=" << bad << "\n";
        ok &= bad == 0;
    }
    {   // 差分ダイクストラ: 辺を足すたびに差分で直した距離が全計算と一致するか
        int V = 3000; vector<vector<Edge>> g(V);
        for (int k = 0; k < 9000; k++) { int a = rng.next_int(V), b = rng.next_int(V); long long w = 1 + rng.next_int(100); g[a].push_back({b, w}); g[b].push_back({a, w}); }
        vector<int> par; auto d = dijkstra(g, 0, -1, &par);
        int bad = 0; long long changed = 0; double t_inc = 0, t_full = 0;
        for (int k = 0; k < 200; k++) {
            int a = rng.next_int(V), b = rng.next_int(V); long long w = 1 + rng.next_int(20);
            g[a].push_back({b, w}); g[b].push_back({a, w});
            double t0 = timer.ms();
            changed += dijkstra_decrease(g, d, par, a, b, w) + dijkstra_decrease(g, d, par, b, a, w);
            double t1 = timer.ms(); auto ref = dijkstra(g, 0); double t2 = timer.ms();
            t_inc += t1 - t0; t_full += t2 - t1;
            bad += d != ref;
        }
        cerr << "[dijkstra_decrease] 200 edge additions: mismatches=" << bad << " avg_changed=" << changed / 200 << " incremental=" << t_inc << "ms full=" << t_full << "ms\n";
        ok &= bad == 0;
    }
    {   // クラスカル: 小さいグラフで全域木の総当たり（辺の部分集合）と比べる
        int bad = 0;
        for (int t = 0; t < 200; t++) {
            int n = 1 + rng.next_int(6), m = rng.next_int(10);
            vector<WEdge> es(m); for (auto& e : es) e = {(int)rng.next_int(n), (int)rng.next_int(n), (long long)rng.next_int(30)};
            auto [s, used] = kruskal(n, es);
            // 総当たり: 連結成分数が最小になる辺集合のうち重み最小（= 最小全域森）
            int best_comp = INT_MAX; long long best = LLONG_MAX;
            for (int mask = 0; mask < (1 << m); mask++) {
                vector<int> p(n); iota(p.begin(), p.end(), 0);
                function<int(int)> f = [&](int x) { return p[x] == x ? x : p[x] = f(p[x]); };
                long long w = 0; int comp = n; bool cyc = false;
                for (int k = 0; k < m; k++) if (mask >> k & 1) { int a = f(es[k].a), b = f(es[k].b); if (a == b) { cyc = true; break; } p[a] = b; comp--; w += es[k].w; }
                if (cyc) continue;
                if (comp < best_comp || (comp == best_comp && w < best)) { best_comp = comp; best = w; }
            }
            bad += s != best;
        }
        cerr << "[kruskal] 200 random graphs vs brute force: mismatches=" << bad << "\n";
        ok &= bad == 0;
    }
    {   // 関節点・橋: 頂点・辺を 1 つずつ消して連結成分数を数える総当たりと比べる
        int bad = 0;
        for (int t = 0; t < 300; t++) {
            int n = 1 + rng.next_int(9), m = rng.next_int(14);
            vector<pair<int, int>> es; vector<vector<pair<int, int>>> g(n);
            for (int k = 0; k < m; k++) { int a = rng.next_int(n), b = rng.next_int(n); if (a == b) continue; g[a].push_back({b, (int)es.size()}); g[b].push_back({a, (int)es.size()}); es.push_back({a, b}); }
            Lowlink ll(g);
            auto comps = [&](int skip_v, int skip_e) {
                vector<int> p(n); iota(p.begin(), p.end(), 0);
                function<int(int)> f = [&](int x) { return p[x] == x ? x : p[x] = f(p[x]); };
                int c = n - (skip_v >= 0);
                for (int k = 0; k < (int)es.size(); k++) {
                    if (k == skip_e || es[k].first == skip_v || es[k].second == skip_v) continue;
                    int a = f(es[k].first), b = f(es[k].second); if (a != b) { p[a] = b; c--; }
                }
                return c;
            };
            const int base = comps(-1, -1);
            for (int v = 0; v < n; v++) {
                // 関節点 = 消した後の成分数が増える頂点（孤立点を消すと成分は減るので対象外）
                const bool art = !g[v].empty() && comps(v, -1) >= base + 1;
                bad += art != (bool)ll.is_art[v];
            }
            vector<char> isb(es.size(), 0); for (int e : ll.bridges) isb[e] = 1;
            for (int k = 0; k < (int)es.size(); k++) bad += (comps(-1, k) > base) != (bool)isb[k];
        }
        cerr << "[lowlink] 300 random multigraphs (articulation points, bridges) vs brute force: mismatches=" << bad << "\n";
        ok &= bad == 0;
    }
    cerr << "[result] all_checks_passed=" << ok << " time=" << (int)timer.ms() << "ms\n";
    cout << (ok ? "OK" : "NG") << "\n";
}
