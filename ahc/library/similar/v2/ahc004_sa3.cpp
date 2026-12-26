// =====================================================================
//  類題検証（新テンプレート版）: AHC004 "Alien's Genome Assembly"  [C++20 / 単一ファイル]
//  sa/3_annealing.cpp（APPLY_THEN_UNDO = true） の汎用部を無改変で貼り付け、問題固有部だけを書いたもの。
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

// =====================================================================
//  問題固有部: AHC004 "Alien's Genome Assembly"（新テンプレート 3_annealing の約束で書き直したもの）
//  状態  : 20×20 トーラスの文字（0..7 = A..H、8 = '.'）
//  評価  : 含まれている入力文字列の本数 c（最大化）。窓ごとのキーで辞書を引き、中身ごとの出現数 occ を持つ
//  近傍  : type0 = 入力文字列をランダムな位置・向きに上書き（未収録を優先、既存文字と一致が多い位置）
//          type1 = 1 マスの文字を変える
//  差分は「書き換えるマスを含む窓だけ引いて足す」なので、実際に書き換える APPLY_THEN_UNDO 方式
// =====================================================================
constexpr bool MAXIMIZE = true;
constexpr double P_T0 = 2.0, P_T1 = 0.05;
constexpr int P_PLACE_TRY = 16;
constexpr int GN = 20, GC = GN * GN;
int M;
vector<string> S;
int LMIN = 99, LMAX = 0;

inline uint64_t make_key(int L, uint64_t packed) { return packed << 4 | (uint64_t)L; }
struct Dict {
    vector<uint64_t> keys; vector<int> ids;
    int mask;
    void init(int cap) { int sz = 1; while (sz < cap * 2) sz <<= 1; keys.assign(sz, 0); ids.assign(sz, -1); mask = sz - 1; }
    inline int find(uint64_t k) const {
        int h = (int)((k * 0x9E3779B97F4A7C15ULL) >> 40) & mask;
        while (ids[h] >= 0) { if (keys[h] == k) return ids[h]; h = (h + 1) & mask; }
        return -1;
    }
    void insert(uint64_t k, int id) {
        int h = (int)((k * 0x9E3779B97F4A7C15ULL) >> 40) & mask;
        while (ids[h] >= 0) h = (h + 1) & mask;
        keys[h] = k; ids[h] = id;
    }
} dict;
vector<int> weight, str_cid;

struct Move { uint8_t type = 0; uint8_t dir = 0, k = 0; int r0 = 0, j0 = 0; array<uint8_t, 16> vals{}; };
const char* MOVE_NAME[] = {"place", "cell"};

struct State {
    static constexpr bool APPLY_THEN_UNDO = true;
    double score = 0;
    array<uint8_t, GC> g{};
    vector<int> occ;
    int c = 0;
    array<pair<int, uint8_t>, 16> chg; int nchg = 0;

    inline int window_id(int r, int j, int dir, int L) const {
        uint64_t p = 0;
        for (int t = 0; t < L; t++) {
            int rr = dir ? (r + t) % GN : r, jj = dir ? j : (j + t) % GN;
            uint8_t ch = g[rr * GN + jj];
            if (ch == 8) return -1;
            p = p << 3 | ch;
        }
        return dict.find(make_key(L, p));
    }
    inline void add_window(int r, int j, int dir, int L, int s) {
        int id = window_id(r, j, dir, L);
        if (id < 0) return;
        if (s > 0) { if (occ[id]++ == 0) c += weight[id]; }
        else { if (--occ[id] == 0) c -= weight[id]; }
    }
    void touch(int r0, int j0, int dir, int k, int s) {
        for (int L = LMIN; L <= LMAX; L++) {
            int cnt = min(GN, k + L - 1);
            for (int t = 0; t < cnt; t++) {
                int off = t - (L - 1);
                int r = dir ? ((r0 + off) % GN + GN) % GN : r0, j = dir ? j0 : ((j0 + off) % GN + GN) % GN;
                add_window(r, j, dir, L, s);
            }
            for (int q = 0; q < k; q++) {
                int rq = dir ? (r0 + q) % GN : r0, jq = dir ? j0 : (j0 + q) % GN;
                for (int u = 0; u < L; u++) {
                    int r = dir ? rq : ((rq - u) % GN + GN) % GN, j = dir ? ((jq - u) % GN + GN) % GN : jq;
                    add_window(r, j, 1 - dir, L, s);
                }
            }
        }
    }
    void full_count() {
        occ.assign(weight.size(), 0); c = 0;
        for (int r = 0; r < GN; r++) for (int j = 0; j < GN; j++) for (int dir = 0; dir < 2; dir++)
            for (int L = LMIN; L <= LMAX; L++) add_window(r, j, dir, L, +1);
    }
    void init(XorShift64& rng) { for (auto& v : g) v = (uint8_t)rng.next_int(8); full_count(); }
    double full_score() const { State t; t.g = g; t.full_count(); return t.c; }

    inline int cell(const Move& m, int q) const { return (m.dir ? (m.r0 + q) % GN : m.r0) * GN + (m.dir ? m.j0 : (m.j0 + q) % GN); }
    bool propose(XorShift64& rng, Move& m, double) const {
        if (rng.next_double() < 0.9) {
            m.type = 0;
            int i = rng.next_int(M);
            if (rng.next_double() < 0.7) for (int tries = 0; tries < 8 && occ[str_cid[i]] > 0; tries++) i = rng.next_int(M);
            const int k = (int)S[i].size();
            m.k = (uint8_t)k;
            for (int q = 0; q < k; q++) m.vals[q] = (uint8_t)(S[i][q] - 'A');
            int bm = -1;
            for (int t = 0; t < P_PLACE_TRY; t++) {
                int r = rng.next_int(GN), j = rng.next_int(GN), dir = rng.next_int(2), mm = 0;
                for (int q = 0; q < k; q++) mm += g[(dir ? (r + q) % GN : r) * GN + (dir ? j : (j + q) % GN)] == m.vals[q];
                if (mm > bm && mm < k) { bm = mm; m.r0 = r; m.j0 = j; m.dir = (uint8_t)dir; }
            }
            return bm >= 0;
        }
        m.type = 1; m.k = 1; m.dir = 0;
        m.vals[0] = (uint8_t)rng.next_int(8); m.r0 = rng.next_int(GN); m.j0 = rng.next_int(GN);
        return g[m.r0 * GN + m.j0] != m.vals[0];
    }
    double try_apply(const Move& m) {
        const int old = c;
        touch(m.r0, m.j0, m.dir, m.k, -1);
        nchg = 0;
        for (int q = 0; q < m.k; q++) { int v = cell(m, q); chg[nchg++] = {v, g[v]}; g[v] = m.vals[q]; }
        touch(m.r0, m.j0, m.dir, m.k, +1);
        return c - old;
    }
    void undo(const Move& m) {
        touch(m.r0, m.j0, m.dir, m.k, -1);
        for (int q = nchg - 1; q >= 0; q--) g[chg[q].first] = chg[q].second;
        touch(m.r0, m.j0, m.dir, m.k, +1);
    }
};
long long case_score(int c, int d) { return c < M ? llround(1e8 * c / M) : llround(1e8 * 800.0 / (800 - d)); }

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
    double TL = argc >= 3 ? atof(argv[2]) : 2850;
    int n_;
    if (!(cin >> n_ >> M)) {
        uint64_t seed = argc >= 2 ? strtoull(argv[1], nullptr, 10) : 0;
        mt19937_64 mt(seed);
        int L = 4 + (int)(mt() % 7); M = 400 + (int)(mt() % 401);
        char hid[GN][GN];
        for (auto& r : hid) for (auto& ch : r) ch = (char)('A' + mt() % 8);
        for (int t = 0; t < M; t++) {
            int i = (int)(mt() % GN), j = (int)(mt() % GN), d = (int)(mt() % 2), k = L - 2 + (int)(mt() % 5);
            string s;
            for (int q = 0; q < k; q++) s += d ? hid[(i + q) % GN][j] : hid[i][(j + q) % GN];
            S.push_back(s);
        }
    } else {
        S.resize(M); for (auto& s : S) cin >> s;
    }
    for (auto& s : S) { LMIN = min(LMIN, (int)s.size()); LMAX = max(LMAX, (int)s.size()); }
    dict.init(M + 16); str_cid.resize(M);
    for (int i = 0; i < M; i++) {
        uint64_t p = 0; for (char ch : S[i]) p = p << 3 | (uint64_t)(ch - 'A');
        uint64_t k = make_key((int)S[i].size(), p);
        int id = dict.find(k);
        if (id < 0) { id = (int)weight.size(); dict.insert(k, id); weight.push_back(0); }
        weight[id]++; str_cid[i] = id;
    }
    XorShift64 rng(20261205);
    verify_diff<State>(rng);
    static State s;
    s.init(rng); s.score = s.full_score();
    Stats st;
    anneal(s, rng, TL - 120, P_T0, P_T1, st, 5);
    // 仕上げ: 全部含まれたら '.' を増やす
    s.full_count();
    int d = 0;
    if (s.c == M) {
        for (int v = 0; v < GC; v++) {
            Move m; m.type = 1; m.k = 1; m.r0 = v / GN; m.j0 = v % GN; m.vals[0] = 8;
            s.try_apply(m);
            if (s.c == M) d++; else s.undo(m);
        }
    }
    State chk; chk.g = s.g; chk.full_count();
    for (int r = 0; r < GN; r++) { for (int j = 0; j < GN; j++) cout << (s.g[r * GN + j] == 8 ? '.' : (char)('A' + s.g[r * GN + j])); cout << '\n'; }
    cerr << "[result] M=" << M << " c=" << chk.c << " d=" << d << " score=" << case_score(chk.c, d) << " iter=" << st.iter << " time=" << (int)timer.ms() << "ms\n";
}
