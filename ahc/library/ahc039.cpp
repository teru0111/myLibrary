// =====================================================================
//  ベンチマーク #10: AHC039 "Purse Seine Fishing"      [C++20 / 単一ファイル]
//  templates/sa/3_annealing.cpp の汎用部（共通部・焼きなまし本体）を無改変で貼り付け、
//  問題固有部（入力・生成、格子の State、多角形の復元）と main を書いたもの。
//  入力が空なら問題文の生成手順で作ったケースで動く（引数 1 = seed）
//
//  方針（詳しくは notes/12_AHC039.md）
//    盤面を M×M の格子に分け、マスごとに網の内（ON）/外（OFF）を持って焼きなます。近傍は境界のマスの切り替えだけ。
//    ・位相: 周囲 8 マスの ON/OFF の切り替わりがちょうど 2 回 + 2×2 の市松を作らない → かたまりは 1 つで穴なし
//    ・周長 ≤ 4·10^5、頂点数 ≤ 1000 は周囲 3×3 だけで差分が出る（頂点 = 4 マス中 ON が 1 か 3 の格子点）
//    ・格子は 10 → 20 → 40 → 80 → 160 → 320 と細かくする（各マスを 2×2 に分けるので形を保ったまま）
//  検証（seed 5000〜5099）: 平均 3760 点/ケース（150 ケース換算 564,068）、全ケース有効、最大 1827ms
//    本番順位表: 1 位 566,997 / 83 位 394,109 / 143 位 332,008 / 221 位 291,267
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

// =====================================================================
//  問題固有部: AHC039 "Purse Seine Fishing"
//  盤面を M×M の格子に分け、各マスを網の内（ON）か外（OFF）かで持つ。ON のマスの集まりが 1 つの穴の無い
//  かたまりで、斜めにだけ接する所（2×2 の市松）が無ければ、その外周はそのまま自己交差しない多角形になる。
//  近傍は「境界のマス 1 つの ON/OFF 切り替え」だけ。周長・頂点数・位相の判定はすべて周囲 3×3 で O(1)。
//  格子は 10 → 20 → … → 320 と細かくする（親の ON/OFF を 2×2 の子へ写すので形は保たれる）
// =====================================================================
constexpr bool MAXIMIZE = true;
constexpr int NF = 5000, COORD = 100000;
constexpr int MAXM = 320;
constexpr long long PMAX = 400000;
constexpr int VMAX = 1000;

int PX[2 * NF], PY[2 * NF];
int M;                                      // 今の格子の大きさ
int BND[MAXM + 1];                          // 格子線の座標 BND[k] = round(k·10^5 / M)
int WGT[MAXM + 2][MAXM + 2];                // マスの (サバ − イワシ)。添字は 1..M（0 と M+1 は外）

void generate(uint64_t seed) {   // 問題文の生成手順（サバとイワシは独立に群れを作る）
    mt19937_64 mt(seed);
    auto ri = [&](long long l, long long r) { return l + (long long)(mt() % (uint64_t)(r - l + 1)); };
    auto rd = [&](double l, double r) { return l + (r - l) * (double)(mt() >> 11) / 9007199254740992.0; };
    set<pair<int, int>> used;
    for (int kind = 0; kind < 2; kind++) {
        int n = (int)ri(10, 25);
        vector<double> w(n); vector<int> cx(n), cy(n), sg(n);
        for (int i = 0; i < n; i++) { w[i] = rd(0, 1); cx[i] = (int)ri(20000, 80000); cy[i] = (int)ri(20000, 80000); sg[i] = (int)ri(1000, 5000); }
        discrete_distribution<int> pick(w.begin(), w.end());
        for (int k = 0; k < NF; k++) {
            while (true) {
                int i = pick(mt);
                normal_distribution<double> nx(cx[i], sg[i]), ny(cy[i], sg[i]);
                int x = (int)llround(nx(mt)), y = (int)llround(ny(mt));
                if (x < 0 || x > COORD || y < 0 || y > COORD || used.count({x, y})) continue;
                used.insert({x, y}); PX[kind * NF + k] = x; PY[kind * NF + k] = y; break;
            }
        }
    }
}

// 格子の大きさを m にして重みを数え直す（点は半開区間 [BND[k], BND[k+1]) のマスへ。右端・上端は最後のマスへ）
void set_grid(int m) {
    M = m;
    for (int k = 0; k <= M; k++) BND[k] = (int)llround((double)k * COORD / M);
    for (int i = 0; i <= M + 1; i++) for (int j = 0; j <= M + 1; j++) WGT[i][j] = 0;
    for (int p = 0; p < 2 * NF; p++) {
        int i = (int)(upper_bound(BND, BND + M + 1, PX[p]) - BND), j = (int)(upper_bound(BND, BND + M + 1, PY[p]) - BND);
        i = min(i, M); j = min(j, M);
        WGT[i][j] += p < NF ? 1 : -1;
    }
}
inline int cw(int i) { return BND[i] - BND[i - 1]; }   // 1 始まりのマス i の幅

struct Move { uint8_t type = 0; int i = 0, j = 0; long long dP = 0; int dV = 0; };
const char* MOVE_NAME[] = {"toggle"};

struct State {
    static constexpr bool APPLY_THEN_UNDO = false;
    double score = 0;
    long long P = 0;   // 周長
    int V = 0;         // 頂点数
    array<array<uint8_t, MAXM + 2>, MAXM + 2> on{};

    void init(XorShift64&) {   // 全面 ON（周長 4·10^5 ちょうど、頂点 4）
        for (auto& r : on) r.fill(0);
        for (int i = 1; i <= M; i++) for (int j = 1; j <= M; j++) on[i][j] = 1;
        P = full_perimeter(); V = full_vertices();
    }
    double full_score() const { double s = 0; for (int i = 1; i <= M; i++) for (int j = 1; j <= M; j++) if (on[i][j]) s += WGT[i][j]; return s; }
    long long full_perimeter() const {
        long long p = 0;
        for (int i = 1; i <= M; i++) for (int j = 1; j <= M; j++) if (on[i][j]) {
            if (!on[i - 1][j]) p += cw(j);
            if (!on[i + 1][j]) p += cw(j);
            if (!on[i][j - 1]) p += cw(i);
            if (!on[i][j + 1]) p += cw(i);
        }
        return p;
    }
    // 格子点 (p, q)（p, q = 0..M）を囲む 4 マスの ON の数
    inline int corner(int p, int q) const { return on[p][q] + on[p + 1][q] + on[p][q + 1] + on[p + 1][q + 1]; }
    inline bool checker(int p, int q) const { return on[p][q] == on[p + 1][q + 1] && on[p + 1][q] == on[p][q + 1] && on[p][q] != on[p + 1][q]; }
    int full_vertices() const {
        int v = 0;
        for (int p = 0; p <= M; p++) for (int q = 0; q <= M; q++) { int c = corner(p, q); v += c == 1 || c == 3; }
        return v;
    }
    bool propose(XorShift64& rng, Move& m, double) {
        // 境界のマスを引く（4 近傍に状態の違うマスがあるもの）
        int i = 0, j = 0, t = 0;
        for (; t < 64; t++) {
            i = 1 + (int)rng.next_int(M); j = 1 + (int)rng.next_int(M);
            const uint8_t s = on[i][j];
            if (on[i - 1][j] != s || on[i + 1][j] != s || on[i][j - 1] != s || on[i][j + 1] != s) break;
        }
        if (t == 64) return false;
        // 位相: 周囲 8 マスを一周して ON/OFF の切り替わりがちょうど 2 回（ON が 1 つの弧）なら切り替えても
        //       かたまりが割れず、穴もできない（市松が無い前提）
        static const int RI[8] = {-1, 0, 1, 1, 1, 0, -1, -1}, RJ[8] = {-1, -1, -1, 0, 1, 1, 1, 0};
        int tr = 0;
        for (int k = 0; k < 8; k++) tr += on[i + RI[k]][j + RJ[k]] != on[i + RI[(k + 1) & 7]][j + RJ[(k + 1) & 7]];
        if (tr != 2) return false;
        const uint8_t old = on[i][j];
        // 周長の変化
        long long dP = 0;
        dP += (on[i - 1][j] == old ? 1 : -1) * (long long)cw(j);
        dP += (on[i + 1][j] == old ? 1 : -1) * (long long)cw(j);
        dP += (on[i][j - 1] == old ? 1 : -1) * (long long)cw(i);
        dP += (on[i][j + 1] == old ? 1 : -1) * (long long)cw(i);
        if (P + dP > PMAX) return false;
        // 頂点数の変化と市松の発生（マス (i,j) を囲む格子点は (i-1..i, j-1..j)）
        int dV = 0;
        on[i][j] ^= 1;
        bool ok = true;
        for (int p = i - 1; p <= i && ok; p++) for (int q = j - 1; q <= j; q++) {
            if (checker(p, q)) { ok = false; break; }
            int c1 = corner(p, q), c0 = c1 + (old ? 1 : -1);
            dV += (c1 == 1 || c1 == 3) - (c0 == 1 || c0 == 3);
        }
        on[i][j] ^= 1;
        if (!ok || V + dV > VMAX) return false;
        m.i = i; m.j = j; m.dP = dP; m.dV = dV;
        return true;
    }
    double delta(const Move& m) const { return on[m.i][m.j] ? -WGT[m.i][m.j] : WGT[m.i][m.j]; }
    void apply(const Move& m) { on[m.i][m.j] ^= 1; P += m.dP; V += m.dV; }

    // 格子を 2 倍に細かくした状態を作る（各マスを 2×2 に分ける）
    void refine_from(const State& src, int oldM) {
        for (auto& r : on) r.fill(0);
        for (int i = 1; i <= oldM; i++) for (int j = 1; j <= oldM; j++) if (src.on[i][j])
            for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) on[2 * i - 1 + a][2 * j - 1 + b] = 1;
    }
};

// ON のかたまりの外周をたどって多角形の頂点列（曲がり角だけ）を作る
vector<pair<int, int>> trace_polygon(const State& s) {
    // 外周の辺を「ON を左に見る向き」の有向辺として集め、格子点ごとに出ていく辺を 1 本持つ
    auto id = [&](int p, int q) { return p * (M + 1) + q; };
    vector<int> nxt((M + 1) * (M + 1), -1);
    int start = -1;
    for (int i = 1; i <= M; i++) for (int j = 1; j <= M; j++) if (s.on[i][j]) {
        // マス (i,j) の格子点: 左下 (i-1, j-1)、右下 (i, j-1)、右上 (i, j)、左上 (i-1, j)（反時計回り）
        if (!s.on[i][j - 1]) nxt[id(i - 1, j - 1)] = id(i, j - 1), start = id(i - 1, j - 1);
        if (!s.on[i + 1][j]) nxt[id(i, j - 1)] = id(i, j);
        if (!s.on[i][j + 1]) nxt[id(i, j)] = id(i - 1, j);
        if (!s.on[i - 1][j]) nxt[id(i - 1, j)] = id(i - 1, j - 1);
    }
    vector<pair<int, int>> pts;
    int cur = start;
    do { pts.push_back({cur / (M + 1), cur % (M + 1)}); cur = nxt[cur]; } while (cur != start && cur >= 0 && pts.size() <= 200000);
    // 曲がり角だけ残す
    vector<pair<int, int>> poly;
    const int n = (int)pts.size();
    for (int k = 0; k < n; k++) {
        auto a = pts[(k + n - 1) % n], b = pts[k], c = pts[(k + 1) % n];
        bool straight = (a.first == b.first && b.first == c.first) || (a.second == b.second && b.second == c.second);
        if (!straight) poly.push_back({BND[b.first], BND[b.second]});
    }
    return poly;
}
// 多角形（閉じた領域, 境界を含む）の中のサバ − イワシ を点ごとに数える（最終の検算用）
int exact_score(const State& s) {
    int a = 0, b = 0;
    for (int p = 0; p < 2 * NF; p++) {
        // 点を含む閉じたマス（境界上なら最大 4 つ）のどれかが ON なら内側
        int i0 = (int)(upper_bound(BND, BND + M + 1, PX[p]) - BND), j0 = (int)(upper_bound(BND, BND + M + 1, PY[p]) - BND);
        bool in = false;
        for (int i = i0 - 1; i <= i0 && !in; i++) for (int j = j0 - 1; j <= j0 && !in; j++) {
            if (i < 1 || i > M || j < 1 || j > M) continue;
            if (BND[i - 1] <= PX[p] && PX[p] <= BND[i] && BND[j - 1] <= PY[p] && PY[p] <= BND[j] && s.on[i][j]) in = true;
        }
        if (in) (p < NF ? a : b)++;
    }
    return max(0, a - b + 1);
}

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
    const double TL = 1850;
    int n_;
    if (cin >> n_) { for (int p = 0; p < 2 * NF; p++) cin >> PX[p] >> PY[p]; }
    else generate(argc >= 2 ? strtoull(argv[1], nullptr, 10) : 0);
    XorShift64 rng(20261206);
    // 格子を 10 → 20 → … → 320 と細かくしながら焼きなます。時間の配分は細かい格子ほど多く
    const int LEVELS[] = {10, 20, 40, 80, 160, 320};
    const double SHARE[] = {0.04, 0.06, 0.10, 0.15, 0.25, 0.40};
    static State s, prev;
    Stats st;
    double t_end = timer.ms();
    for (int lv = 0; lv < 6; lv++) {
        const int oldM = M;
        set_grid(LEVELS[lv]);
        if (lv == 0) { s.init(rng); verify_diff<State>(rng); }
        else { prev = s; s.refine_from(prev, oldM); s.P = s.full_perimeter(); s.V = s.full_vertices(); }
        s.score = s.full_score();
        auto [T0, T1] = auto_temperature(s, rng, 1000);
        T1 = T0 / 1000;
        t_end += SHARE[lv] * (TL - 30);
        anneal(s, rng, min(t_end, TL), T0, T1, st, 0);
        cerr << "[level] M=" << setw(3) << M << " score=" << (long long)s.score << " P=" << s.P << " V=" << s.V
             << " T0=" << fixed << setprecision(2) << T0 << " time=" << (int)timer.ms() << "ms\n";
    }
    auto poly = trace_polygon(s);
    cout << poly.size() << "\n";
    for (auto [x, y] : poly) cout << x << ' ' << y << "\n";
    const long long fp = s.full_perimeter(); const int fv = s.full_vertices();
    const bool valid = fp <= PMAX && (int)poly.size() <= VMAX && (int)poly.size() == fv && poly.size() >= 4;
    cerr << "[check] P tracked=" << s.P << " full=" << fp << " / V tracked=" << s.V << " full=" << fv << " polygon=" << poly.size() << "\n";
    st.report();
    cerr << "[result] score=" << exact_score(s) << " grid_score=" << (long long)s.score + 1 << " valid=" << valid << " iter=" << st.iter << " time=" << (int)timer.ms() << "ms\n";
}
