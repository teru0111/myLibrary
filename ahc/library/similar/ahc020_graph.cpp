// =====================================================================
//  類題検証: AHC020 "Broadcasting"  [C++20 / 単一ファイル]
//  ④ グラフテンプレート（graph_template.cpp）の汎用部（Edge / dijkstra / RollbackUF など）を
//     「無改変で」貼り付け、問題固有の部分だけを書いたもの。入力が空なら問題文の生成手順で作ったケースで動く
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
// target >= 0 なら到達時点で止める
vector<long long> dijkstra(const vector<vector<Edge>>& g, int s, int target = -1) {
    vector<long long> d(g.size(), LLONG_MAX);
    priority_queue<pair<long long, int>, vector<pair<long long, int>>, greater<>> pq;
    d[s] = 0; pq.push({0, s});
    while (!pq.empty()) {
        auto [du, u] = pq.top(); pq.pop();
        if (du > d[u]) continue;
        if (u == target) break;
        for (auto [v, w] : g[u]) if (du + w < d[v]) { d[v] = du + w; pq.push({d[v], v}); }
    }
    return d;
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


#ifdef TUNE
inline double P(const char* k, double d) { const char* v = getenv(k); return v ? atof(v) : d; }
#else
inline double P(const char*, double d) { return d; }
#endif
const double P_TL = P("TL", 1850), P_T0 = P("T0", 1e7), P_T1 = P("T1", 3e4), P_PTRANS = P("PTRANS", 0.8);

// =====================================================================
//  問題固有部: AHC020 "Broadcasting"
//  木    : 使う局（出力 > 0）と局 1 を結ぶシュタイナー木の近似
//          = ④ の dijkstra で全点対最短路 → 端点集合の完全グラフで RollbackUF を使った Kruskal
//            → 最短路を辺に展開して重複を除く（2 近似）。葉で出力 0 の局は自然に含まれない
//  出力  : 局 i は「近い順に並べた住民の k_i 人目までの距離」を出力にする（k_i = 0 なら 0）
//  焼きなまし: 局 i の k_i を 1 段伸ばす / 縮める。縮めるのは外れる住民が他の局でも覆われているときだけ
//          使う局の集合が変わったときだけ木を作り直す（それ以外は木のコスト不変）
//  評価  : S = Σ P_i² + 木の辺の重み（全住民を覆う状態だけを扱う）
// =====================================================================
constexpr int NS = 100;
int M_, K_;
int SX[NS], SY[NS];
vector<array<int, 3>> EDG;          // u, v, w
vector<int> RX, RY;
vector<vector<int>> near_res;       // 局 i: 距離 5000 以内の住民を近い順に
vector<vector<int>> near_dist;      // その距離（切り上げ）
vector<vector<Edge>> G;             // ④ の Edge
vector<vector<long long>> APSP;     // 全点対最短路
vector<vector<int>> PARENT_EDGE;    // APSP[s] の最短路木で v に入る辺の番号

// 端点集合（局 1 + 出力 > 0 の局）を結ぶ木。戻り値: 辺集合のコスト。used に辺の使用を書く
long long build_tree(const vector<char>& term, vector<char>& used) {
    vector<int> T; for (int i = 0; i < NS; i++) if (term[i] || i == 0) T.push_back(i);
    vector<tuple<long long, int, int>> es;
    for (size_t a = 0; a < T.size(); a++) for (size_t b = a + 1; b < T.size(); b++) es.push_back({APSP[T[a]][T[b]], T[a], T[b]});
    sort(es.begin(), es.end());
    static RollbackUF uf; uf.init(NS);
    used.assign(EDG.size(), 0);
    for (auto& [d, a, b] : es) {
        if (!uf.unite(a, b)) continue;
        for (int v = b; v != a;) { int e = PARENT_EDGE[a][v]; used[e] = 1; v = EDG[e][0] == v ? EDG[e][1] : EDG[e][0]; }
    }
    long long c = 0; for (size_t e = 0; e < EDG.size(); e++) if (used[e]) c += EDG[e][2];
    return c;
}

// ドロネー三角形分割（N=100 なので外接円判定を素直に O(N^4)）: 生成器用
vector<pair<int, int>> delaunay(const vector<double>& x, const vector<double>& y) {
    int n = (int)x.size(); set<pair<int, int>> es;
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) for (int c = b + 1; c < n; c++) {
        double ax = x[a], ay = y[a], bx = x[b], by = y[b], cx = x[c], cy = y[c];
        double d = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by));
        if (fabs(d) < 1e-9) continue;
        double ux = ((ax * ax + ay * ay) * (by - cy) + (bx * bx + by * by) * (cy - ay) + (cx * cx + cy * cy) * (ay - by)) / d;
        double uy = ((ax * ax + ay * ay) * (cx - bx) + (bx * bx + by * by) * (ax - cx) + (cx * cx + cy * cy) * (bx - ax)) / d;
        double r2 = (ax - ux) * (ax - ux) + (ay - uy) * (ay - uy);
        bool empty = true;
        for (int q = 0; q < n && empty; q++) if (q != a && q != b && q != c && (x[q] - ux) * (x[q] - ux) + (y[q] - uy) * (y[q] - uy) < r2 - 1e-6) empty = false;
        if (empty) { es.insert({a, b}); es.insert({a, c}); es.insert({b, c}); }
    }
    return vector<pair<int, int>>(es.begin(), es.end());
}
void generate(uint64_t seed) {
    mt19937_64 mt(seed);
    auto ur = [&](double a, double b) { return uniform_real_distribution<double>(a, b)(mt); };
    while (true) {
        vector<double> x{0}, y{0};
        while ((int)x.size() < NS) {
            double px = (double)(int)ur(-10000, 10001), py = (double)(int)ur(-10000, 10001); bool ok = true;
            for (size_t k = 0; k < x.size(); k++) if (hypot(px - x[k], py - y[k]) <= 1000) { ok = false; break; }
            if (ok) { x.push_back(px); y.push_back(py); }
        }
        auto es = delaunay(x, y);
        EDG.clear();
        for (auto [a, b] : es) { double D = llround(hypot(x[a] - x[b], y[a] - y[b])); double f = ur(10, 50); EDG.push_back({a, b, (int)llround(f * f * D)}); }
        int R = 20 + (int)(mt() % 21);
        vector<pair<double, double>> cen;
        while ((int)cen.size() < R) {
            double cx = ur(-8000, 8000), cy = ur(-8000, 8000); bool ok = true;
            for (auto& [a, b] : cen) if (hypot(a - cx, b - cy) < 2000) ok = false;
            if (ok) cen.push_back({cx, cy});
        }
        vector<double> sg(R); for (auto& s : sg) s = ur(200, 1000);
        K_ = 2000 + (int)(mt() % 3001);
        set<pair<int, int>> seen; for (int i = 0; i < NS; i++) seen.insert({(int)x[i], (int)y[i]});
        RX.clear(); RY.clear();
        while ((int)RX.size() < K_) {
            int c = (int)(mt() % R);
            int a = (int)llround(normal_distribution<double>(cen[c].first, sg[c])(mt)), b = (int)llround(normal_distribution<double>(cen[c].second, sg[c])(mt));
            if (abs(a) > 10000 || abs(b) > 10000 || !seen.insert({a, b}).second) continue;
            RX.push_back(a); RY.push_back(b);
        }
        bool ok = true;
        for (int r = 0; r < K_ && ok; r++) { bool any = false; for (int i = 0; i < NS; i++) if (hypot(RX[r] - x[i], RY[r] - y[i]) <= 5000) { any = true; break; } ok = any; }
        if (!ok) continue;
        for (int i = 0; i < NS; i++) { SX[i] = (int)x[i]; SY[i] = (int)y[i]; }
        M_ = (int)EDG.size();
        return;
    }
}

int main(int argc, char** argv) {
    Timer timer;
    int n_;
    if (!(cin >> n_ >> M_ >> K_)) {
        generate(argc >= 2 ? strtoull(argv[1], nullptr, 10) : 0);
        cerr << "[info] no input: generated M=" << M_ << " K=" << K_ << " time=" << (int)timer.ms() << "ms\n";
        timer = Timer();   // 生成時間は数えない
    } else {
        for (int i = 0; i < NS; i++) cin >> SX[i] >> SY[i];
        EDG.resize(M_); for (auto& e : EDG) { cin >> e[0] >> e[1] >> e[2]; e[0]--; e[1]--; }
        RX.resize(K_); RY.resize(K_); for (int r = 0; r < K_; r++) cin >> RX[r] >> RY[r];
    }
    // ④ の Edge でグラフを作り、全点対最短路と最短路木（辺番号）を求める
    G.assign(NS, {});
    for (size_t e = 0; e < EDG.size(); e++) { G[EDG[e][0]].push_back({EDG[e][1], EDG[e][2]}); G[EDG[e][1]].push_back({EDG[e][0], EDG[e][2]}); }
    APSP.assign(NS, {}); PARENT_EDGE.assign(NS, vector<int>(NS, -1));
    for (int s = 0; s < NS; s++) {
        APSP[s] = dijkstra(G, s);
        for (size_t e = 0; e < EDG.size(); e++) {   // d[u] + w = d[v] となる辺を親にする
            int u = EDG[e][0], v = EDG[e][1], w = EDG[e][2];
            if (APSP[s][u] + w == APSP[s][v] && PARENT_EDGE[s][v] < 0) PARENT_EDGE[s][v] = (int)e;
            if (APSP[s][v] + w == APSP[s][u] && PARENT_EDGE[s][u] < 0) PARENT_EDGE[s][u] = (int)e;
        }
    }
    near_res.assign(NS, {}); near_dist.assign(NS, {});
    for (int i = 0; i < NS; i++) {
        vector<pair<int, int>> v;
        for (int r = 0; r < K_; r++) { double d = hypot(RX[r] - SX[i], RY[r] - SY[i]); if (d <= 5000) v.push_back({(int)ceil(d - 1e-9), r}); }
        sort(v.begin(), v.end());
        for (auto [d, r] : v) { near_res[i].push_back(r); near_dist[i].push_back(d); }
    }
    // 初期解: 各住民を最寄りの局に割り当て
    vector<int> k(NS, 0), cover(K_, 0);
    for (int r = 0; r < K_; r++) {
        int bi = -1; double bd = 1e18;
        for (int i = 0; i < NS; i++) { double d = hypot(RX[r] - SX[i], RY[r] - SY[i]); if (d < bd) { bd = d; bi = i; } }
        int idx = (int)(find(near_res[bi].begin(), near_res[bi].end(), r) - near_res[bi].begin());
        k[bi] = max(k[bi], idx + 1);
    }
    for (int i = 0; i < NS; i++) for (int t = 0; t < k[i]; t++) cover[near_res[i][t]]++;
    auto power = [&](int i) { return k[i] ? near_dist[i][k[i] - 1] : 0; };
    vector<char> term(NS); for (int i = 0; i < NS; i++) term[i] = k[i] > 0;
    vector<char> used;
    long long tree = build_tree(term, used);
    long long psum = 0; for (int i = 0; i < NS; i++) psum += (long long)power(i) * power(i);
    long long cur = psum + tree, best = cur;
    vector<int> best_k = k;
    cerr << "[init] S=" << cur << " (power=" << psum << " tree=" << tree << ")\n";

    // 焼きなまし: 局 i の k を ±1 段（縮めるのは外れる住民が他でも覆われているとき）
    XorShift64 rng(20261205);
    const double TL = P_TL, T0 = P_T0, T1 = P_T1;
    long long it = 0, acc = 0, rebuilt = 0;
    double temp = T0;
    while (true) {
        if ((it & 255) == 0) { double pr = timer.ms() / TL; if (pr >= 1) break; temp = T0 * pow(T1 / T0, pr); }
        it++;
        int i = rng.next_int(NS);
        if (rng.next_double() < P_PTRANS && k[i] > 0) {
            // 付け替え: 局 i の最も遠い住民 r を外し、r を最も安く覆える別の局 j を伸ばす
            int r = near_res[i][k[i] - 1];
            int bj = -1, bnk = 0; long long bcost = LLONG_MAX;
            for (int j = 0; j < NS; j++) {
                if (j == i) continue;
                auto it2 = find(near_res[j].begin(), near_res[j].end(), r);
                if (it2 == near_res[j].end()) continue;
                int need = (int)(it2 - near_res[j].begin()) + 1;
                if (need <= k[j]) { bj = j; bnk = k[j]; bcost = 0; break; }   // すでに覆っている
                long long c = (long long)near_dist[j][need - 1] * near_dist[j][need - 1] - (long long)power(j) * power(j);
                if (c < bcost) { bcost = c; bj = j; bnk = need; }
            }
            if (bj < 0) continue;
            // i を 1 段縮め、j を bnk まで伸ばす（i で外れる住民は r だけ。j が r を覆うので安全）
            int ni = k[i] - 1;
            long long oi = power(i), oj = power(bj);
            long long npi = ni ? near_dist[i][ni - 1] : 0, npj = bnk ? near_dist[bj][bnk - 1] : 0;
            bool set_change = (ni == 0) || (k[bj] == 0 && bnk > 0);
            long long ntree = tree; vector<char> nused;
            if (set_change) { term[i] = ni > 0; term[bj] = bnk > 0; ntree = build_tree(term, nused); term[i] = k[i] > 0; term[bj] = k[bj] > 0; rebuilt++; }
            long long delta = npi * npi - oi * oi + npj * npj - oj * oj + ntree - tree;
            if (delta <= 0 || rng.next_double() < exp(-delta / temp)) {
                for (int t = k[bj]; t < bnk; t++) cover[near_res[bj][t]]++;
                cover[near_res[i][ni]]--;
                k[i] = ni; k[bj] = bnk; cur += delta; acc++;
                if (set_change) { term[i] = ni > 0; term[bj] = bnk > 0; tree = ntree; used = nused; }
                if (cur < best) { best = cur; best_k = k; }
            }
            continue;
        }
        int step = rng.next_double() < 0.5 ? -1 : +1;
        int nk = k[i] + step;
        if (nk < 0 || nk > (int)near_res[i].size()) continue;
        if (step < 0 && cover[near_res[i][nk]] < 2) continue;   // 外れる住民が無防備になる
        long long op = power(i), np = nk ? near_dist[i][nk - 1] : 0;
        long long ntree = tree;
        bool set_change = (k[i] == 0) != (nk == 0);
        vector<char> nused;
        if (set_change) { term[i] = nk > 0; ntree = build_tree(term, nused); term[i] = k[i] > 0; rebuilt++; }
        long long delta = np * np - op * op + ntree - tree;
        if (delta <= 0 || rng.next_double() < exp(-delta / temp)) {
            if (step < 0) cover[near_res[i][nk]]--; else cover[near_res[i][k[i]]]++;
            k[i] = nk; cur += delta; acc++;
            if (set_change) { term[i] = nk > 0; tree = ntree; used = nused; }
            if (cur < best) { best = cur; best_k = k; }
        }
    }
    // 最良解を復元して検証・出力
    k = best_k;
    for (int i = 0; i < NS; i++) term[i] = k[i] > 0;
    tree = build_tree(term, used);
    // 検証: 局 1 から ON 辺でつながる局の円で全住民を覆えているか、S を全再計算
    RollbackUF uf(NS);
    for (size_t e = 0; e < EDG.size(); e++) if (used[e]) uf.unite(EDG[e][0], EDG[e][1]);
    long long S = 0; int covered = 0;
    for (int i = 0; i < NS; i++) S += (long long)power(i) * power(i);
    for (size_t e = 0; e < EDG.size(); e++) if (used[e]) S += EDG[e][2];
    for (int r = 0; r < K_; r++) {
        bool ok = false;
        for (int i = 0; i < NS && !ok; i++) if (uf.find(i) == uf.find(0)) { long long dx = RX[r] - SX[i], dy = RY[r] - SY[i]; ok = dx * dx + dy * dy <= (long long)power(i) * power(i); }
        covered += ok;
    }
    for (int i = 0; i < NS; i++) cout << power(i) << (i + 1 < NS ? ' ' : '\n');
    for (size_t e = 0; e < EDG.size(); e++) cout << (int)used[e] << (e + 1 < EDG.size() ? ' ' : '\n');
    long long sc = covered < K_ ? llround(1e6 * (covered + 1) / K_) : llround(1e6 * (1 + 1e8 / (S + 1e7)));
    cerr << "[result] M=" << M_ << " K=" << K_ << " covered=" << covered << " S=" << S << " score=" << sc << " iters=" << it
         << " acc=" << acc << " tree_rebuilds=" << rebuilt << " time=" << (int)timer.ms() << "ms\n";
}
