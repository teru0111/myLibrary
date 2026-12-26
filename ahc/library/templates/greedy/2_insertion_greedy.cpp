// =====================================================================
//  貪欲 2: 挿入貪欲（最安挿入 × 効率順）の多回実行      [C++20 / 単一ファイル]
// ---------------------------------------------------------------------
//  貪欲の段階:
//    1 ノイズ付き貪欲 → 2 挿入貪欲(これ) → 3 ローリングホライズン
//  ルート・並び・スケジュールを「1 個ずつ、一番安く入る場所に挿し込んで」作る。
//  毎回「得 ÷ 挿入コスト」が最大の要素を選び（ノイズ付き）、入らなくなったら improve（2-opt など）で
//  ルートを縮めて、また挿入を試す。これを時間いっぱい繰り返して最良を残す。
//  使いどころ: 訪問先を選ぶ TSP / VRP 系（AHC006 など）、ジョブを列に並べる問題、
//              焼きなまし・破壊と再構築（LNS）の「再構築」部分としてもそのまま使える
//
//  書き換えるのは「問題ごとに書き換える部分」:
//    Sol / gain(i) / best_insert(sol, i, pos) / fits(sol, cost) / insert_at(sol, i, pos, cost) /
//    improve(sol) / score(sol) / read_input / output
//
//  cerr の見方:
//    [ins]     ノイズなし 1 本目と更新の推移、1 秒あたりの本数。本数が少ない（数十本）なら
//              best_insert の差分化（挿入コストのキャッシュ）を考える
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

// #####################################################################
// #  ■ 問題ごとに書き換える部分（ここから）
// #  デモ: 賞金付き巡回（オリエンテーリング）。M 個の地点に賞金があり、拠点から出て拠点に戻る
// #        長さ LEN_MAX 以下のルートで集める賞金を最大化する
// #        入力（任意）: M LEN_MAX / x y prize ... 。空ならランダム生成
// #####################################################################
constexpr bool   MAXIMIZE      = true;
constexpr double TIME_LIMIT_MS = 1900;

constexpr int MAXM = 2000;
int M; double LEN_MAX;
double X[MAXM + 1], Y[MAXM + 1], PRIZE[MAXM];
constexpr int DEPOT = MAXM;
inline double dist(int a, int b) { return hypot(X[a] - X[b], Y[a] - Y[b]); }

void read_input(XorShift64& rng) {
    if (!(cin >> M >> LEN_MAX)) {
        M = 400; LEN_MAX = 4000;
        for (int i = 0; i < M; i++) X[i] = rng.range(0, 1000), Y[i] = rng.range(0, 1000), PRIZE[i] = rng.range(1, 100);
        cerr << "[info] no input: generated M=" << M << " LEN_MAX=" << LEN_MAX << "\n";
    } else {
        for (int i = 0; i < M; i++) cin >> X[i] >> Y[i] >> PRIZE[i];
    }
    X[DEPOT] = 500; Y[DEPOT] = 500;
}

struct Sol {
    vector<int> seq;            // 拠点を除いた訪問順
    vector<char> used;
    double len = 0, prize = 0;
    // 挿入コストのキャッシュ: 未訪問 i を「節点 after の直後」に入れるのが最安で、そのコストが cost[i]
    vector<double> cost; vector<int> after;
    vector<int> nxt;            // 節点 → 次の節点（拠点 DEPOT を含む環）
    void init() { seq.clear(); used.assign(M, 0); len = 0; prize = 0; nxt.assign(MAXM + 1, -1); nxt[DEPOT] = DEPOT; }
};
inline double gain(int i) { return PRIZE[i]; }
inline double edge_ins(int a, int b, int i) { return dist(a, i) + dist(i, b) - dist(a, b); }
// キャッシュを全部作り直す（2-opt の後など）。O(M × ルート長)
void build_cache(Sol& s) {
    s.cost.assign(M, 1e300); s.after.assign(M, DEPOT);
    int a = DEPOT;
    do {
        const int b = s.nxt[a];
        for (int i = 0; i < M; i++) if (!s.used[i]) { double c = edge_ins(a, b, i); if (c < s.cost[i]) { s.cost[i] = c; s.after[i] = a; } }
        a = b;
    } while (a != DEPOT);
}
inline double ins_cost(const Sol& s, int i) { return s.cost[i]; }
inline bool fits(const Sol& s, double cost) { return s.len + cost <= LEN_MAX + 1e-9; }
// i をキャッシュの最安位置に入れ、キャッシュを差分更新する（壊れた辺 a→b を使っていた要素だけ全探索し直す）
void insert(Sol& s, int v) {
    const int a = s.after[v], b = s.nxt[a];
    s.len += s.cost[v]; s.prize += gain(v); s.used[v] = 1;
    s.nxt[a] = v; s.nxt[v] = b;
    for (int i = 0; i < M; i++) {
        if (s.used[i]) continue;
        if (s.after[i] == a) {   // 最安だった辺が消えた → 全辺で取り直す
            s.cost[i] = 1e300;
            int x = DEPOT;
            do { const int y = s.nxt[x]; double c = edge_ins(x, y, i); if (c < s.cost[i]) { s.cost[i] = c; s.after[i] = x; } x = y; } while (x != DEPOT);
        } else {
            double c1 = edge_ins(a, v, i), c2 = edge_ins(v, b, i);
            if (c1 < s.cost[i]) { s.cost[i] = c1; s.after[i] = a; }
            if (c2 < s.cost[i]) { s.cost[i] = c2; s.after[i] = v; }
        }
    }
}
// nxt の環から seq を作る / seq から nxt を作る
void to_seq(Sol& s) { s.seq.clear(); for (int x = s.nxt[DEPOT]; x != DEPOT; x = s.nxt[x]) s.seq.push_back(x); }
void from_seq(Sol& s) { int a = DEPOT; for (int x : s.seq) { s.nxt[a] = x; a = x; } s.nxt[a] = DEPOT; }
inline int at(const Sol& s, int k) { return (k < 0 || k >= (int)s.seq.size()) ? DEPOT : s.seq[k]; }
// ルートを縮める改善（2-opt の山登り）。挿入が止まったら呼ばれる
void improve(Sol& s) {
    to_seq(s);
    const int n = (int)s.seq.size();
    bool upd = true;
    while (upd) {
        upd = false;
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {
            int a = at(s, i - 1), b = at(s, i), c = at(s, j), d = at(s, j + 1);
            double dl = dist(a, c) + dist(b, d) - dist(a, b) - dist(c, d);
            if (dl < -1e-9) { reverse(s.seq.begin() + i, s.seq.begin() + j + 1); s.len += dl; upd = true; }
        }
    }
    from_seq(s);
}
inline double score(const Sol& s) { return s.prize; }
void output(Sol& s) {
    to_seq(s);
    cout << s.seq.size() << "\n";
    for (size_t k = 0; k < s.seq.size(); k++) cout << s.seq[k] << (k + 1 < s.seq.size() ? ' ' : '\n');
}
// 検証: 長さを全計算
double full_len(Sol& s) {
    to_seq(s); double l = 0; for (int k = 0; k <= (int)s.seq.size(); k++) l += dist(at(s, k - 1), at(s, k)); return l; }
// #####################################################################
// #  ■ 問題ごとに書き換える部分（ここまで）
// #####################################################################

// =====================================================================
//  フレームワーク（通常は書き換えない）
// =====================================================================
inline bool better(double a, double b) { return MAXIMIZE ? a > b : a < b; }
constexpr double NOISE_MAX = 0.3;   // 効率 (gain / cost) に掛ける (1 + ε), ε ~ U(-noise, noise)
constexpr double COST_EPS  = 1.0;   // コスト 0 の挿入で効率が無限大にならないよう分母に足す

// 1 本作る: 入るものを効率順に挿入 → 入らなくなったら improve → また挿入 …（縮まなくなるまで）
//   時間切れなら false（作りかけは捨てる）
bool insertion_run(Sol& s, double noise, XorShift64& rng, double deadline) {
    s.init();
    build_cache(s);
    while (true) {
        while (true) {
            int bi = -1; double bk = -1e300;
            for (int i = 0; i < M; i++) {
                if (s.used[i]) continue;
                const double c = ins_cost(s, i);
                if (!fits(s, c)) continue;
                double key = gain(i) / (max(c, 0.0) + COST_EPS);
                if (noise > 0) key *= 1 + noise * (2 * rng.next_double() - 1);
                if (key > bk) { bk = key; bi = i; }
            }
            if (bi < 0) break;
            insert(s, bi);
        }
        if (timer.ms() > deadline) return false;
        const double before = s.len;
        improve(s);
        if (s.len > before - 1e-9) return true;   // 縮まなければ終わり
        build_cache(s);
    }
}

Sol insertion_greedy(XorShift64& rng, double deadline) {
    Sol best, cur;
    insertion_run(best, 0.0, rng, 1e18);
    cerr << fixed << setprecision(1) << "[ins] plain=" << score(best) << "\n";
    long long runs = 1;
    while (timer.ms() < deadline) {
        const double noise = NOISE_MAX * rng.next_double();
        if (!insertion_run(cur, noise, rng, deadline)) break;
        runs++;
        if (better(score(cur), score(best))) {
            best = cur;
            cerr << "[ins] run=" << setw(6) << runs << " noise=" << setprecision(3) << noise << " score=" << setprecision(1) << score(best)
                 << " time=" << (int)timer.ms() << "ms\n";
        }
    }
    cerr << "[ins] runs=" << runs << " (" << (int)(runs / max(1e-9, timer.ms() / 1000)) << "/s)\n";
    return best;
}

int main() {
    XorShift64 rng(20261205);
    read_input(rng);
    Sol s = insertion_greedy(rng, TIME_LIMIT_MS);
    output(s);
    const double fl = full_len(s);
    cerr << fixed << setprecision(1) << "[check] len tracked=" << s.len << " full=" << fl << " limit=" << LEN_MAX << (fl > LEN_MAX + 1e-6 ? "  ★超過" : "") << "\n";
    cerr << "[result] score=" << score(s) << " time=" << (int)timer.ms() << "ms\n";
}
