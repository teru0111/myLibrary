// =====================================================================
//  類題検証（新テンプレート版）: AHC020 "Broadcasting"  [C++20 / 単一ファイル]
//  sa/3_annealing.cpp と graph の部品 の汎用部を無改変で貼り付け、問題固有部だけを書いたもの。
//  入力が空なら問題文の生成手順で作ったケースで動く（引数 1 = seed）
// =====================================================================
#include <bits/stdc++.h>
using namespace std;

// =====================================================================
//  基盤: タイマー / 乱数
// =====================================================================
// プログラム開始（静的初期化）からの経過ミリ秒。入力の読み込み時間も含めて測る
struct Timer {
    chrono::steady_clock::time_point t0 = chrono::steady_clock::now();
    inline double ms() const { return chrono::duration<double, milli>(chrono::steady_clock::now() - t0).count(); }
} timer;

struct XorShift64 {
    uint64_t x;
    // 種は splitmix64 で攪拌する（小さい種のままだと最初の出力が偏る）
    explicit XorShift64(uint64_t seed = 88172645463325252ULL) {
        uint64_t z = seed + 0x9E3779B97F4A7C15ULL;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        x = (z ^ (z >> 31)) | 1;
    }
    inline uint64_t next() { x ^= x << 7; x ^= x >> 9; return x; }
    inline uint32_t next_int(uint32_t n) { return (uint32_t)(((next() >> 32) * (uint64_t)n) >> 32); }  // [0, n)
    inline int range(int l, int r) { return l + (int)next_int((uint32_t)(r - l + 1)); }                // [l, r]
    inline double next_double() { return (next() >> 11) * (1.0 / 9007199254740992.0); }               // [0, 1)
    inline bool coin(double p) { return next_double() < p; }
};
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


// =====================================================================
//  焼きなまし部（新テンプレート 3_annealing の約束で書き直したもの）
//  手 type0 = 付け替え: 局 i の最も遠い住民 r を外し、r を最も安く覆える別の局 j を伸ばす
//     type1 = 局 i の k を ±1（縮めるのは外れる住民が他でも覆われているとき）
//  delta は使う局の集合が変わるときだけ木を作り直す（結果は scratch に控えて apply で使い回す）
// =====================================================================
constexpr bool MAXIMIZE = false;
constexpr double P_TL = 1850, P_T0 = 1e7, P_T1 = 3e4, P_PTRANS = 0.8;
struct Move { uint8_t type = 0; bool set_change = false; int i = 0, j = 0, ni = 0, nj = 0; };
const char* MOVE_NAME[] = {"transfer", "pm1"};

struct State {
    static constexpr bool APPLY_THEN_UNDO = false;
    double score = 0;
    vector<int> k, cover;
    vector<char> term;
    long long tree = 0;
    long long scratch_tree = 0;   // delta で作った木のコスト（直後の apply で使う）
    inline long long power(int i, int kk) const { return kk ? near_dist[i][kk - 1] : 0; }

    void init(XorShift64&) {
        k.assign(NS, 0); cover.assign(K_, 0);
        for (int r = 0; r < K_; r++) {
            int bi = -1; double bd = 1e18;
            for (int i = 0; i < NS; i++) { double d = hypot(RX[r] - SX[i], RY[r] - SY[i]); if (d < bd) { bd = d; bi = i; } }
            int idx = (int)(find(near_res[bi].begin(), near_res[bi].end(), r) - near_res[bi].begin());
            k[bi] = max(k[bi], idx + 1);
        }
        for (int i = 0; i < NS; i++) for (int t = 0; t < k[i]; t++) cover[near_res[i][t]]++;
        term.assign(NS, 0); for (int i = 0; i < NS; i++) term[i] = k[i] > 0;
        vector<char> used; tree = build_tree(term, used);
    }
    double full_score() const {
        long long ps = 0; for (int i = 0; i < NS; i++) ps += power(i, k[i]) * power(i, k[i]);
        vector<char> t(NS), used; for (int i = 0; i < NS; i++) t[i] = k[i] > 0;
        return (double)(ps + build_tree(t, used));
    }
    bool propose(XorShift64& rng, Move& m, double) const {
        const int i = rng.next_int(NS);
        m.i = i;
        if (rng.next_double() < P_PTRANS && k[i] > 0) {
            m.type = 0;
            const int r = near_res[i][k[i] - 1];
            int bj = -1, bnk = 0; long long bcost = LLONG_MAX;
            for (int j = 0; j < NS; j++) {
                if (j == i) continue;
                auto it2 = find(near_res[j].begin(), near_res[j].end(), r);
                if (it2 == near_res[j].end()) continue;
                int need = (int)(it2 - near_res[j].begin()) + 1;
                if (need <= k[j]) { bj = j; bnk = k[j]; bcost = 0; break; }
                long long c = power(j, need) * power(j, need) - power(j, k[j]) * power(j, k[j]);
                if (c < bcost) { bcost = c; bj = j; bnk = need; }
            }
            if (bj < 0) return false;
            m.j = bj; m.ni = k[i] - 1; m.nj = bnk;
            m.set_change = (m.ni == 0) || (k[bj] == 0 && bnk > 0);
            return true;
        }
        m.type = 1;
        const int step = rng.next_double() < 0.5 ? -1 : +1, nk = k[i] + step;
        if (nk < 0 || nk > (int)near_res[i].size()) return false;
        if (step < 0 && cover[near_res[i][nk]] < 2) return false;
        m.ni = nk; m.j = -1;
        m.set_change = (k[i] == 0) != (nk == 0);
        return true;
    }
    double delta(const Move& m) {
        long long d = power(m.i, m.ni) * power(m.i, m.ni) - power(m.i, k[m.i]) * power(m.i, k[m.i]);
        if (m.type == 0) d += power(m.j, m.nj) * power(m.j, m.nj) - power(m.j, k[m.j]) * power(m.j, k[m.j]);
        scratch_tree = tree;
        if (m.set_change) {
            vector<char> used;
            term[m.i] = m.ni > 0; if (m.type == 0) term[m.j] = m.nj > 0;
            scratch_tree = build_tree(term, used);
            term[m.i] = k[m.i] > 0; if (m.type == 0) term[m.j] = k[m.j] > 0;
        }
        return (double)(d + scratch_tree - tree);
    }
    void apply(const Move& m) {
        if (m.type == 0) {
            for (int t = k[m.j]; t < m.nj; t++) cover[near_res[m.j][t]]++;
            cover[near_res[m.i][m.ni]]--;
            k[m.j] = m.nj; term[m.j] = m.nj > 0;
        } else {
            if (m.ni < k[m.i]) cover[near_res[m.i][m.ni]]--; else cover[near_res[m.i][k[m.i]]]++;
        }
        k[m.i] = m.ni; term[m.i] = m.ni > 0;
        tree = scratch_tree;
    }
};

// =====================================================================
//  フレームワーク共通部（通常は書き換えない）
// =====================================================================
inline double gain_of(double d) { return MAXIMIZE ? d : -d; }            // 改善量（正なら良くなる）
constexpr double GAIN_EPS = 1e-9;   // |gain| がこれ以下なら同点（浮動小数の丸めを改善と数えない）
inline bool better(double a, double b) { return MAXIMIZE ? a > b : a < b; }

// 採用判定 gain > T·log(u) 用の log(u) 表。4096 個（float 16KB）なので L1 に載る
constexpr int LOG_BITS = 12, LOG_SIZE = 1 << LOG_BITS;
const array<float, LOG_SIZE> LOG_U = [] {
    array<float, LOG_SIZE> t{};
    for (int i = 0; i < LOG_SIZE; i++) t[i] = (float)log((i + 0.5) / LOG_SIZE);
    return t;
}();

struct Stats {
    static constexpr int MT = 8;
    long long iter = 0, invalid = 0;
    array<long long, MT> tried{}, acc{}, imp{};
    void report() const {
        cerr << "[stat] iter=" << iter << " invalid=" << invalid << "\n";
        for (int t = 0; t < MT; t++) if (tried[t])
            cerr << "[stat]   " << setw(8) << (t < (int)size(MOVE_NAME) ? MOVE_NAME[t] : "?") << ": tried=" << tried[t]
                 << " acc=" << fixed << setprecision(2) << 100.0 * acc[t] / tried[t] << "%"
                 << " improve=" << 100.0 * imp[t] / tried[t] << "%\n";
    }
};

// 1 手試す。temp = 0 なら「悪化しない手だけ採用」（山登り）。採用したら true
template <class S>
inline bool step(S& s, XorShift64& rng, double temp, double progress, Stats& st) {
    Move m;
    if (!s.propose(rng, m, progress)) { st.invalid++; return false; }
    st.tried[m.type]++;
    if constexpr (S::APPLY_THEN_UNDO) {
        const double d = s.try_apply(m), g = gain_of(d);
        if (g >= 0 || g > temp * LOG_U[rng.next() & (LOG_SIZE - 1)]) {
            s.score += d; st.acc[m.type]++; st.imp[m.type] += g > GAIN_EPS; return true;
        }
        s.undo(m); return false;
    } else {
        const double d = s.delta(m), g = gain_of(d);
        if (g >= 0 || g > temp * LOG_U[rng.next() & (LOG_SIZE - 1)]) {
            s.apply(m); s.score += d; st.acc[m.type]++; st.imp[m.type] += g > GAIN_EPS; return true;
        }
        return false;
    }
}

// ★差分計算の自動検証（main の最初に呼ぶ。数 ms）
//   採用・却下に関係なく 1 手ずつ「delta の返り値」と「適用して全計算し直した変化量」を突き合わせる。
//   APPLY_THEN_UNDO の問題では undo で完全に戻るかも調べる。乱数の状態は前後で戻すので結果は変わらない
constexpr int VERIFY_MOVES = 300;
template <class S>
void verify_diff(XorShift64& rng) {
    if (VERIFY_MOVES <= 0) return;
    const XorShift64 saved = rng;
    static S w;
    w = S{}; w.init(rng); w.score = w.full_score();
    int bad = 0, tested = 0, undo_bad = 0;
    for (int k = 0; k < VERIFY_MOVES * 5 && tested < VERIFY_MOVES; k++) {
        Move m;
        if (!w.propose(rng, m, 0.0)) continue;
        const double before = w.full_score();
        double d;
        if constexpr (S::APPLY_THEN_UNDO) {
            if (tested % 2) {   // 半分は undo の検査
                d = w.try_apply(m); w.undo(m); tested++;
                if (fabs(w.full_score() - before) > 1e-6 * max(1.0, fabs(before)) && ++undo_bad <= 3)
                    cerr << "[verify] NG undo: type=" << (int)m.type << " before=" << before << " after_undo=" << w.full_score() << "\n";
                continue;
            }
            d = w.try_apply(m);
        } else {
            d = w.delta(m); w.apply(m);
        }
        w.score += d; tested++;
        const double act = w.full_score() - before;
        const double tol = 1e-7 * max(1.0, fabs(before)) + 1e-6 * max(fabs(d), fabs(act));
        if (fabs(act - d) > tol && ++bad <= 5)
            cerr << "[verify] NG type=" << (int)m.type << " delta=" << d << " actual=" << act << "\n";
    }
    if (bad || undo_bad) cerr << "[verify] ★差分がずれた手 " << bad << " / undo 不一致 " << undo_bad << " (検査 " << tested << " 手)\n";
    else cerr << "[verify] OK (" << tested << " 手を全計算と照合)\n";
    rng = saved;
}

// 温度の当たりを付ける: 現在解の周りで悪化幅 |gain| を集め、
//   T0 = 中央値の悪化が確率 p0 で、T1 = 下位 10% の悪化が確率 p1 で通る温度
template <class S>
pair<double, double> auto_temperature(S& s, XorShift64& rng, int samples = 2000, double p0 = 0.5, double p1 = 0.01) {
    const XorShift64 saved = rng;
    vector<double> worse;
    for (int k = 0; k < samples * 5 && (int)worse.size() < samples; k++) {
        Move m;
        if (!s.propose(rng, m, 0.0)) continue;
        double d;
        if constexpr (S::APPLY_THEN_UNDO) { d = s.try_apply(m); s.undo(m); }
        else d = s.delta(m);
        if (gain_of(d) < 0) worse.push_back(-gain_of(d));
    }
    rng = saved;
    if (worse.empty()) return {1.0, 1e-3};
    sort(worse.begin(), worse.end());
    double med = worse[worse.size() / 2], low = worse[worse.size() / 10];
    double T0 = med / -log(p0), T1 = max(low / -log(p1), T0 * 1e-4);
    return {T0, min(T1, T0)};
}

// 時間計測の間隔を 1 ブロック ≈ 0.2〜0.8ms に保つ（手が重い問題でも軽い問題でも時間超過しない）
inline void tune_block(int& block, double dt_ms) {
    if (dt_ms < 0.2 && block < (1 << 20)) block <<= 1;
    else if (dt_ms > 0.8 && block > 1) block >>= 1;
}

template <class S>
void final_check(const S& s, const Stats& st) {
    const double full = s.full_score();
    cerr << fixed << setprecision(4) << "[check] tracked=" << s.score << " full=" << full
         << (fabs(full - s.score) > 1e-6 * max(1.0, fabs(full)) ? "  ★ずれ: delta/apply にバグ" : "") << "\n";
    st.report();
    cerr << "[result] score=" << setprecision(4) << full << " iter=" << st.iter << " time=" << (int)timer.ms() << "ms\n";
}

// ------------------------------ 焼きなまし本体 ------------------------------
//  s を初期解として end_ms まで焼きなまし、見つけた最良解を s に残す
constexpr bool   EXP_COOLING    = true;   // false なら線形冷却
constexpr double KEEP_BEST_FROM = 0.5;    // 進捗がこれ以降だけ最良解をコピーして残す（前半のコピーを省く）

template <class S>
void anneal(S& s, XorShift64& rng, double end_ms, double T0, double T1, Stats& st, int log_lines = 10) {
    static S best;
    best = s;
    const double begin = timer.ms(), span = end_ms - begin;
    if (span <= 0) return;
    T0 = max(T0, 1e-12); T1 = min(max(T1, 1e-12), T0);
    double temp = T0, progress = 0, prev = begin, next_log = begin, last_log = begin;
    bool keeping = KEEP_BEST_FROM <= 0;
    int block = 64;
    long long win_iter = 0, win_acc = 0, last_iter = st.iter;
    if (log_lines > 0)
        cerr << fixed << "[SA] T0=" << setprecision(4) << T0 << " T1=" << T1 << " start=" << s.score << "\n"
             << "[SA]   time(ms)        iter    iter/s         temp          cur         best   acc%\n";
    while (true) {
        // 内側: 時間計測も温度更新もしない
        for (int k = 0; k < block; k++) {
            if (step(s, rng, temp, progress, st)) {
                win_acc++;
                if (keeping && better(s.score, best.score)) best = s;
            }
        }
        st.iter += block; win_iter += block;
        const double now = timer.ms();
        if (now >= end_ms) break;
        progress = (now - begin) / span;
        temp = EXP_COOLING ? T0 * pow(T1 / T0, progress) : T0 + (T1 - T0) * progress;
        if (!keeping && progress >= KEEP_BEST_FROM) { keeping = true; if (better(s.score, best.score)) best = s; }
        tune_block(block, now - prev);
        if (log_lines > 0 && now >= next_log) {
            const double ips = (st.iter - last_iter) / max(1e-9, (now - last_log) / 1000.0);
            cerr << "[SA] " << setw(10) << setprecision(0) << now << setw(12) << st.iter << setw(10) << (long long)ips
                 << setw(13) << setprecision(6) << temp << setprecision(4) << setw(13) << s.score << setw(13)
                 << (better(s.score, best.score) ? s.score : best.score) << setw(7) << setprecision(2)
                 << 100.0 * win_acc / max(1LL, win_iter) << "\n";
            next_log += span / log_lines; win_iter = win_acc = 0; last_iter = st.iter; last_log = now;
        }
        prev = now;
    }
    if (better(best.score, s.score)) s = best;
}

int main(int argc, char** argv) {
    int n_;
    if (!(cin >> n_ >> M_ >> K_)) {
        generate(argc >= 2 ? strtoull(argv[1], nullptr, 10) : 0);
        timer = Timer();   // 生成時間は数えない
    } else {
        for (int i = 0; i < NS; i++) cin >> SX[i] >> SY[i];
        EDG.resize(M_); for (auto& e : EDG) { cin >> e[0] >> e[1] >> e[2]; e[0]--; e[1]--; }
        RX.resize(K_); RY.resize(K_); for (int r = 0; r < K_; r++) cin >> RX[r] >> RY[r];
    }
    G.assign(NS, {});
    for (size_t e = 0; e < EDG.size(); e++) { G[EDG[e][0]].push_back({EDG[e][1], EDG[e][2]}); G[EDG[e][1]].push_back({EDG[e][0], EDG[e][2]}); }
    APSP.assign(NS, {}); PARENT_EDGE.assign(NS, vector<int>(NS, -1));
    for (int s = 0; s < NS; s++) {
        APSP[s] = dijkstra(G, s);
        for (size_t e = 0; e < EDG.size(); e++) {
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
    XorShift64 rng(20261205);
    verify_diff<State>(rng);
    static State s;
    s.init(rng); s.score = s.full_score();
    Stats st;
    anneal(s, rng, P_TL, P_T0, P_T1, st, 0);

    vector<char> term(NS), used;
    for (int i = 0; i < NS; i++) term[i] = s.k[i] > 0;
    build_tree(term, used);
    auto power = [&](int i) { return s.power(i, s.k[i]); };
    RollbackUF uf(NS);
    for (size_t e = 0; e < EDG.size(); e++) if (used[e]) uf.unite(EDG[e][0], EDG[e][1]);
    long long S = 0; int covered = 0;
    for (int i = 0; i < NS; i++) S += power(i) * power(i);
    for (size_t e = 0; e < EDG.size(); e++) if (used[e]) S += EDG[e][2];
    for (int r = 0; r < K_; r++) {
        bool ok = false;
        for (int i = 0; i < NS && !ok; i++) if (uf.find(i) == uf.find(0)) { long long dx = RX[r] - SX[i], dy = RY[r] - SY[i]; ok = dx * dx + dy * dy <= power(i) * power(i); }
        covered += ok;
    }
    for (int i = 0; i < NS; i++) cout << power(i) << (i + 1 < NS ? ' ' : '\n');
    for (size_t e = 0; e < EDG.size(); e++) cout << (int)used[e] << (e + 1 < EDG.size() ? ' ' : '\n');
    long long sc = covered < K_ ? llround(1e6 * (covered + 1) / K_) : llround(1e6 * (1 + 1e8 / (S + 1e7)));
    cerr << "[result] M=" << M_ << " K=" << K_ << " covered=" << covered << " S=" << S << " tracked=" << (long long)s.score
         << " score=" << sc << " iters=" << st.iter << " time=" << (int)timer.ms() << "ms\n";
}
