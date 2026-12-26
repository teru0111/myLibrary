// =====================================================================
//  局所探索: 多点スタート / タブーサーチ / 破壊と再構築（LNS）  [C++20 / 単一ファイル]
//  焼きなまし（sa/）が「1 手ずつ小さく動く」のに対し、こちらは
//    ・初期解を作り直す（多点）・禁止リストで同じ所を回らない（タブー）・一部を壊して作り直す（LNS）
//  で大きく動く。再構築の部分には greedy/2_insertion_greedy の挿入貪欲がそのまま使える
//  ---------------------------------------------------------------------
//  部品:
//    Timer / XorShift64
//    ArrayTabu      : キー（例: 頂点×色、マス）ごとの「この反復まで禁止」配列。O(1)
//    HashTabu       : 直近 L 個の状態ハッシュを覚えて再訪を禁止（リングバッファ + 集合）
//    multi_start()  : 初期解生成 → 改善 を時間で区切って繰り返し、最良を残す
//    ruin_recreate(): 最良解（または現在解）の一部を壊して作り直し、受理条件を満たせば採用
//  使い方: 問題ごとに State と 4 つのラムダ（生成 / 改善 / 破壊 / 再構築）と評価を書く。
//          評価は「小さいほど良い」に統一（最大化は符号を反転）
//  デモ: ランダムグラフの K 彩色（衝突辺の数を最小化）。
//        改善 = タブーサーチ（TabuCol: 衝突頂点の色を最良の非タブー色へ、元の色をタブー化）
//        破壊 = 衝突頂点とその近傍の色を消す、再構築 = 貪欲に最も衝突の少ない色を塗る
//        入力が空ならデモとして動く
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

// ------------------------------ ArrayTabu ----------------------------
struct ArrayTabu {
    vector<long long> until;
    explicit ArrayTabu(size_t keys = 0) : until(keys, -1) {}
    void reset(size_t keys) { until.assign(keys, -1); }
    inline bool is_tabu(size_t key, long long iter) const { return iter < until[key]; }
    inline void add(size_t key, long long iter, int tenure) { until[key] = iter + tenure; }
};
// ------------------------------ HashTabu -----------------------------
struct HashTabu {
    vector<uint64_t> ring; size_t head = 0; unordered_set<uint64_t> set;
    explicit HashTabu(size_t len = 1024) : ring(len, 0) { set.reserve(len * 2); }
    bool contains(uint64_t h) const { return set.count(h) > 0; }
    void push(uint64_t h) {
        if (ring[head]) set.erase(ring[head]);
        ring[head] = h; set.insert(h); head = (head + 1) % ring.size();
    }
};

// ------------------------------ multi_start --------------------------
//  gen(rng) -> State, improve(State&, rng, end_ms), cost(const State&) -> double
template <class State, class Gen, class Improve, class Cost>
State multi_start(Gen&& gen, Improve&& improve, Cost&& cost, XorShift64& rng, const Timer& timer,
                  double end_ms, double slice_ms, int& starts, double target = -1e300) {
    State best; double bc = 1e300; starts = 0;
    while (timer.ms() + slice_ms * 0.2 < end_ms) {
        State s = gen(rng);
        improve(s, rng, min(end_ms, timer.ms() + slice_ms));
        double c = cost(s);
        starts++;
        if (c < bc) {
            cerr << "[multi] start=" << starts << " cost=" << c << " *best time=" << (int)timer.ms() << "ms\n";
            bc = c; best = std::move(s);
        }
        if (bc <= target) break;   // これ以上良くならない（例: 衝突 0）
    }
    return best;
}

// ----------------------------- ruin_recreate -------------------------
//  ruin(State&, rng) で一部を壊し、recreate(State&, rng) で作り直す（必要なら improve も中で呼ぶ）。
//  受理: 新コスト ≤ 現在コスト + slack（slack > 0 で少し悪い解も受理し、局所解を抜ける）
template <class State, class Ruin, class Recreate, class Cost>
State ruin_recreate(State cur, Ruin&& ruin, Recreate&& recreate, Cost&& cost, XorShift64& rng,
                    const Timer& timer, double end_ms, double slack, long long& iters, long long& accepted,
                    double target = -1e300) {
    State best = cur; double cc = cost(cur), bc = cc, last_log = -1e18;
    iters = accepted = 0;
    while (timer.ms() < end_ms) {
        State s = cur;
        ruin(s, rng); recreate(s, rng);
        double c = cost(s); iters++;
        if (bc <= target) break;
        if (c <= cc + slack) {
            cur = std::move(s); cc = c; accepted++;
            if (c < bc) {
                bc = c; best = cur;
                if (timer.ms() - last_log >= 100) {   // 更新が多い問題でログが溢れないよう 100ms に 1 行まで
                    last_log = timer.ms();
                    cerr << "[lns] iter=" << iters << " best=" << bc << " time=" << (int)last_log << "ms\n";
                }
            }
        }
    }
    return best;
}

// =====================================================================
//  デモ: グラフ K 彩色
// =====================================================================
int V, E, KC;
vector<vector<int>> adj;

struct Coloring {
    vector<int> col;          // -1 = 未彩色
    vector<int> gamma;        // gamma[v*KC + c] = v の隣で色 c の頂点数（差分評価用）
    int conflicts = 0;
    void build() {
        gamma.assign((size_t)V * KC, 0); conflicts = 0;
        for (int v = 0; v < V; v++) for (int u : adj[v]) if (col[u] >= 0) gamma[(size_t)v * KC + col[u]]++;
        for (int v = 0; v < V; v++) if (col[v] >= 0) conflicts += gamma[(size_t)v * KC + col[v]];
        conflicts /= 2;
    }
    void set_color(int v, int c) {   // O(deg)
        int old = col[v];
        if (old >= 0) { conflicts -= gamma[(size_t)v * KC + old]; for (int u : adj[v]) gamma[(size_t)u * KC + old]--; }
        col[v] = c;
        if (c >= 0) { conflicts += gamma[(size_t)v * KC + c]; for (int u : adj[v]) gamma[(size_t)u * KC + c]++; }
    }
};

int main() {
    Timer timer;
    XorShift64 rng(2026);
    if (!(cin >> V >> E >> KC)) {          // 入力なし: G(500, 0.1) を 12 色で（13 色なら一瞬で塗れる。12 色はぎりぎり）
        V = 500; KC = 12; adj.assign(V, {});
        E = 0;
        for (int a = 0; a < V; a++) for (int b = a + 1; b < V; b++)
            if (rng.next_double() < 0.1) { adj[a].push_back(b); adj[b].push_back(a); E++; }
        cerr << "[demo] V=" << V << " E=" << E << " K=" << KC << "\n";
    } else {
        adj.assign(V, {});
        for (int i = 0; i < E; i++) { int a, b; cin >> a >> b; adj[a].push_back(b); adj[b].push_back(a); }
    }
    auto cost = [](const Coloring& s) { return (double)s.conflicts; };
    // 生成: ランダム彩色
    auto gen = [](XorShift64& r) {
        Coloring s; s.col.resize(V);
        for (int v = 0; v < V; v++) s.col[v] = r.next_int(KC);
        s.build(); return s;
    };
    // 改善: TabuCol。衝突頂点 v の色を「衝突が最も減る非タブー色」へ（最良解を更新するならタブーでも可 = 希求基準）
    ArrayTabu tabu;
    auto improve = [&](Coloring& s, XorShift64& r, double end_ms) {
        tabu.reset((size_t)V * KC);
        long long it = 0; int best = s.conflicts; vector<int> best_col = s.col;
        vector<int> confl;
        while (s.conflicts > 0) {
            if ((it & 255) == 0 && timer.ms() > end_ms) break;
            confl.clear();
            for (int v = 0; v < V; v++) if (s.gamma[(size_t)v * KC + s.col[v]] > 0) confl.push_back(v);
            int bv = -1, bc = -1, bd = INT_MAX, ties = 0;
            for (int v : confl) {
                int cur = s.gamma[(size_t)v * KC + s.col[v]];
                for (int c = 0; c < KC; c++) {
                    if (c == s.col[v]) continue;
                    int d = s.gamma[(size_t)v * KC + c] - cur;
                    bool aspire = s.conflicts + d < best;
                    if (tabu.is_tabu((size_t)v * KC + c, it) && !aspire) continue;
                    if (d < bd) { bd = d; bv = v; bc = c; ties = 1; }
                    else if (d == bd && r.next_int(++ties) == 0) { bv = v; bc = c; }
                }
            }
            if (bv < 0) { it++; continue; }
            int old = s.col[bv];
            s.set_color(bv, bc);
            tabu.add((size_t)bv * KC + old, it, (int)(0.6 * confl.size()) + (int)r.next_int(10));   // 元の色へ戻るのを禁止
            if (s.conflicts < best) { best = s.conflicts; best_col = s.col; }
            it++;
        }
        if (s.conflicts > best) { s.col = best_col; s.build(); }
    };
    // 破壊: 衝突頂点とその隣を最大 30 頂点だけ未彩色に。再構築: 衝突最小の色を貪欲に → 短いタブーで仕上げ
    auto ruin = [&](Coloring& s, XorShift64& r) {
        vector<int> pick;
        for (int v = 0; v < V; v++) if (s.col[v] >= 0 && s.gamma[(size_t)v * KC + s.col[v]] > 0) pick.push_back(v);
        if (pick.empty()) pick.push_back(r.next_int(V));
        int seed = pick[r.next_int((uint32_t)pick.size())];
        vector<int> rm{seed};
        for (int u : adj[seed]) if (rm.size() < 30 && r.next_int(2)) rm.push_back(u);
        for (int v : rm) s.set_color(v, -1);
    };
    auto recreate = [&](Coloring& s, XorShift64& r) {
        for (int v = 0; v < V; v++) if (s.col[v] < 0) {
            int bc = 0, bd = INT_MAX;
            for (int c = 0; c < KC; c++) { int d = s.gamma[(size_t)v * KC + c] * 16 + (int)r.next_int(16); if (d < bd) { bd = d; bc = c; } }
            s.set_color(v, bc);
        }
        improve(s, r, timer.ms() + 10);
    };

    int starts = 0;
    Coloring best = multi_start<Coloring>(gen, improve, cost, rng, timer, 1200, 300, starts, 0);
    cerr << "[multi] done: starts=" << starts << " best_conflicts=" << best.conflicts << "\n";
    if (best.conflicts > 0) {
        long long it = 0, acc = 0;
        best = ruin_recreate(best, ruin, recreate, cost, rng, timer, 2500, 1.0, it, acc, 0);
        cerr << "[lns] done: iters=" << it << " accepted=" << acc << " best_conflicts=" << best.conflicts << "\n";
    }
    // 検証（差分更新の結果を全再計算と突き合わせ）
    int check = 0;
    for (int v = 0; v < V; v++) for (int u : adj[v]) if (u > v && best.col[u] == best.col[v]) check++;
    cerr << "[result] conflicts=" << best.conflicts << " recomputed=" << check << " time=" << (int)timer.ms() << "ms\n";
    for (int v = 0; v < V; v++) cout << best.col[v] << (v + 1 < V ? ' ' : '\n');
}
