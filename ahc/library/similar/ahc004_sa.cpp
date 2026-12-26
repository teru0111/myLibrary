// =====================================================================
//  類題検証: AHC004 "Alien's Genome Assembly"  [C++20 / 単一ファイル]
//  ① 焼きなましテンプレート（sa_template.cpp）の汎用部を「無改変で」貼り付け、
//     問題固有の State だけを書いたもの。入力が空なら問題文の生成手順で作ったケースで動く
// =====================================================================
#include <bits/stdc++.h>
using namespace std;

// ------------------------------- Timer -------------------------------
struct Timer {
    chrono::steady_clock::time_point st = chrono::steady_clock::now();
    void reset() { st = chrono::steady_clock::now(); }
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
    // [0, n)  (Lemire の乗算法: 剰余より速く偏りも小さい)
    inline uint32_t next_int(uint32_t n) { return (uint32_t)(((next() >> 32) * (uint64_t)n) >> 32); }
    inline int range(int l, int r) { return l + (int)next_int((uint32_t)(r - l + 1)); }  // [l, r]
    inline double next_double() { return (next() >> 11) * (1.0 / 9007199254740992.0); } // [0,1)
    inline bool coin(double p) { return next_double() < p; }
    // 重み付き選択（累積和配列 cum, cum.back()=総和）: O(log n)
    int weighted(const vector<double>& cum) {
        double r = next_double() * cum.back();
        return (int)(upper_bound(cum.begin(), cum.end(), r) - cum.begin());
    }
};

// -------------------------- AnnealingManager -------------------------
//  採択判定: Δ >= T * log(u)  (u~U(0,1))  ⇔  u <= exp(Δ/T)
//  log(u) を 2^16 エントリの表で引くので exp/log をループ内で呼ばない。
enum class Cooling { Linear, Exponential };

struct AnnealingManager {
    static constexpr int LOG_BITS = 16, LOG_SIZE = 1 << LOG_BITS;
    inline static array<double, LOG_SIZE> log_table = [] {
        array<double, LOG_SIZE> t{};
        for (int i = 0; i < LOG_SIZE; i++) t[i] = log((i + 0.5) / LOG_SIZE);
        return t;
    }();

    double t0 = 1.0, t1 = 1e-3;     // 開始・終了温度
    double start_ms = 0, end_ms = 1000;
    Cooling cooling = Cooling::Exponential;
    double temp = 1.0, progress = 0.0;

    void set(double T0, double T1, double startMs, double endMs, Cooling c = Cooling::Exponential) {
        t0 = T0; t1 = T1; start_ms = startMs; end_ms = endMs; cooling = c; temp = t0; progress = 0;
    }
    // 時刻から温度更新。戻り値 false で時間切れ
    inline bool update(double now_ms) {
        progress = (now_ms - start_ms) / (end_ms - start_ms);
        if (progress >= 1.0) return false;
        if (cooling == Cooling::Linear) temp = t0 + (t1 - t0) * progress;
        else temp = t0 * pow(t1 / t0, progress);
        return true;
    }
    inline bool accept(double delta, XorShift64& rng) const {
        if (delta >= 0) return true;
        return delta > temp * log_table[rng.next() & (LOG_SIZE - 1)];
    }
};

// 開始/終了温度の自動推定:
//   初期解周りの悪化幅 |Δ| を samples 回測り、
//   T0 = 中央値の悪化が確率 p0 で通る温度、T1 = 下位10%の悪化が確率 p1 で通る温度。
//   あくまで「最初の当たり」。最終的には cerr の採択率を見て手で詰める。
template <class S>
pair<double, double> auto_temperature(S& s, XorShift64& rng, int samples = 2000, double p0 = 0.5, double p1 = 0.01) {
    vector<double> worse;
    for (int k = 0; k < samples * 5 && (int)worse.size() < samples; k++) {
        double d = s.propose_apply(rng, 0.0);
        if (!isfinite(d)) continue;
        if (d < 0) worse.push_back(-d);
        s.rollback();
    }
    if (worse.empty()) return {1.0, 1e-3};
    sort(worse.begin(), worse.end());
    double med = worse[worse.size() / 2], low = worse[worse.size() / 10];
    double T0 = med / -log(p0), T1 = max(low / -log(p1), T0 * 1e-4);
    return {T0, min(T1, T0)};
}

// ------------------------------ SA ドライバ ---------------------------
struct SAStats {
    long long iter = 0, invalid = 0;
    static constexpr int MAXM = 8;
    array<long long, MAXM> tried{}, accepted{}, improved{};
};

template <class S>
SAStats run_sa(S& s, AnnealingManager& am, XorShift64& rng, Timer& timer,
               int log_count = 10, int check_mask = 255) {
    SAStats st;
    double best = s.score();
    double next_log = am.start_ms, log_step = (am.end_ms - am.start_ms) / log_count;
    long long win_iter = 0, win_acc = 0;
    double last_iter_ms = timer.ms();
    long long last_iter = 0;
    cerr << fixed << setprecision(4);
    cerr << "[SA] T0=" << am.t0 << " T1=" << am.t1 << " start=" << best << "\n";
    cerr << "[SA]   time(ms)        iter    iter/s         temp          cur         best  acc%(win)\n";
    while (true) {
        if ((st.iter & check_mask) == 0) {
            double now = timer.ms();
            if (!am.update(now)) break;
            if (now >= next_log) {
                double iters_per_s = (st.iter - last_iter) / max(1e-9, (now - last_iter_ms) / 1000.0);
                cerr << "[SA] " << setw(10) << setprecision(0) << now << setw(12) << st.iter << setw(10)
                     << (long long)iters_per_s << setprecision(6) << setw(13) << am.temp << setprecision(4)
                     << setw(13) << s.score() << setw(13) << best << setw(9) << setprecision(2)
                     << (win_iter ? 100.0 * win_acc / win_iter : 0.0) << "\n";
                next_log += log_step; win_iter = win_acc = 0; last_iter = st.iter; last_iter_ms = now;
            }
        }
        st.iter++;
        double d = s.propose_apply(rng, am.progress);
        int m = s.last_move;
        if (!isfinite(d)) { st.invalid++; continue; }  // 不正近傍（状態は未変更）
        st.tried[m]++; win_iter++;
        if (am.accept(d, rng)) {
            s.commit(); st.accepted[m]++; win_acc++;
            if (d > 0) st.improved[m]++;
            if (s.score() > best) { best = s.score(); s.save_best(); }
        } else {
            s.rollback();
        }
    }
    cerr << "[SA] done: iter=" << st.iter << " invalid=" << st.invalid << " best=" << setprecision(4) << best << "\n";
    for (int m = 0; m < SAStats::MAXM; m++) if (st.tried[m])
        cerr << "[SA]   move" << m << ": tried=" << st.tried[m] << " acc=" << setprecision(2)
             << 100.0 * st.accepted[m] / st.tried[m] << "% improve=" << 100.0 * st.improved[m] / st.tried[m] << "%\n";
    return st;
}

// =====================================================================
#ifdef TUNE
inline double P(const char* k, double d) { const char* v = getenv(k); return v ? atof(v) : d; }
#else
inline double P(const char*, double d) { return d; }
#endif
const double P_T0 = P("T0", 2.0), P_T1 = P("T1", 0.05);
const int P_PLACE_TRY = (int)P("PLACE_TRY", 16);

// =====================================================================
//  問題固有部: AHC004 "Alien's Genome Assembly"
//  状態  : 20×20 トーラスの文字（0..7 = A..H、8 = '.'）
//  評価  : 含まれている入力文字列の本数 c（最大化）
//          窓（始点・向き・長さ）ごとに「長さ + 3bit×文字」を詰めた 64bit キーで辞書を引き、
//          中身ごとの出現数 occ を持つ。c = Σ_{occ>0} その中身の本数
//  近傍  : move0 = 入力文字列をランダムな位置・向きに上書き（未収録の文字列を優先）
//          move1 = 1 マスの文字をランダムに変える
//  差分  : 変えたマスを含む窓だけ、変更前を引いて変更後を足す。rollback は逆操作
//  仕上げ: 全部含まれたら、'.' にしても全部含まれたままのマスを '.' にする（d を増やす）
// =====================================================================
constexpr int GN = 20, GC = GN * GN;
int M;
vector<string> S;
int LMIN = 99, LMAX = 0;

// 辞書: キー → 中身 ID（同じ中身の文字列は 1 つにまとめ、本数を重みに）
inline uint64_t make_key(int L, uint64_t packed) { return packed << 4 | (uint64_t)L; }
struct Dict {
    vector<uint64_t> keys; vector<int> ids;   // 開番地法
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
vector<int> weight;    // 中身 ID → 本数
vector<int> str_cid;   // 入力 i → 中身 ID

struct State {
    array<uint8_t, GC> g{}, best_g{};
    vector<int> occ;
    int c = 0, best_c = -1, last_move = 0;
    // rollback 用
    array<pair<int, uint8_t>, 16> chg; int nchg = 0; int old_c = 0;

    // 窓 (r, j, dir, L) のキー。'.' を含めば -1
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
    // マス集合（同じ行 or 同じ列に並んだ k マス、または 1 マス）に関わる窓を s 倍で足す
    void touch(int r0, int j0, int dir, int k, int s) {
        for (int L = LMIN; L <= LMAX; L++) {
            // 並びと同じ向きの窓: 始点は並びの先頭 −(L−1) 〜 末尾。重複しないよう最大 GN 個
            int cnt = min(GN, k + L - 1);
            for (int t = 0; t < cnt; t++) {
                int off = t - (L - 1);
                int r = dir ? ((r0 + off) % GN + GN) % GN : r0, j = dir ? j0 : ((j0 + off) % GN + GN) % GN;
                add_window(r, j, dir, L, s);
            }
            // 並びと垂直な向きの窓: 各マスごとに L 個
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
    double score() const { return c; }
    void save_best() { best_g = g; best_c = c; }
    // 並び (r0, j0, dir) の k マスを vals に書き換える
    double write(int r0, int j0, int dir, int k, const uint8_t* vals) {
        old_c = c; nchg = 0;
        bool same = true;
        for (int q = 0; q < k; q++) { int v = (dir ? (r0 + q) % GN : r0) * GN + (dir ? j0 : (j0 + q) % GN); if (g[v] != vals[q]) same = false; }
        if (same) return NAN;
        touch(r0, j0, dir, k, -1);
        for (int q = 0; q < k; q++) { int v = (dir ? (r0 + q) % GN : r0) * GN + (dir ? j0 : (j0 + q) % GN); chg[nchg++] = {v, g[v]}; g[v] = vals[q]; }
        touch(r0, j0, dir, k, +1);
        wr0 = r0; wj0 = j0; wdir = dir; wk = k;
        return c - old_c;
    }
    int wr0, wj0, wdir, wk;
    double propose_apply(XorShift64& rng, double /*progress*/) {
        uint8_t buf[16];
        if (rng.next_double() < 0.9) {   // move0: 入力文字列を上書き
            last_move = 0;
            int i = rng.next_int(M);
            if (rng.next_double() < 0.7) for (int tries = 0; tries < 8 && occ[str_cid[i]] > 0; tries++) i = rng.next_int(M);   // 未収録を優先
            int k = (int)S[i].size();
            for (int q = 0; q < k; q++) buf[q] = (uint8_t)(S[i][q] - 'A');
            // 置く位置: ランダムな候補 PLACE_TRY 個のうち、既存の文字と一致する数が最大の位置（壊す文字が少ない）
            int br = 0, bj = 0, bd = 0, bm = -1;
            for (int t = 0; t < P_PLACE_TRY; t++) {
                int r = rng.next_int(GN), j = rng.next_int(GN), dir = rng.next_int(2), m = 0;
                for (int q = 0; q < k; q++) m += g[(dir ? (r + q) % GN : r) * GN + (dir ? j : (j + q) % GN)] == buf[q];
                if (m > bm && m < k) { bm = m; br = r; bj = j; bd = dir; }
            }
            if (bm < 0) return NAN;
            return write(br, bj, bd, k, buf);
        } else {                          // move1: 1 マス変更
            last_move = 1;
            buf[0] = (uint8_t)rng.next_int(8);
            return write(rng.next_int(GN), rng.next_int(GN), 0, 1, buf);
        }
    }
    void rollback() {
        touch(wr0, wj0, wdir, wk, -1);
        for (int q = nchg - 1; q >= 0; q--) g[chg[q].first] = chg[q].second;
        touch(wr0, wj0, wdir, wk, +1);
    }
    void commit() {}
};

long long case_score(int c, int d) { return c < M ? llround(1e8 * c / M) : llround(1e8 * 800.0 / (800 - d)); }

int main(int argc, char** argv) {
    Timer timer;
    double TL = argc >= 3 ? atof(argv[2]) : 2850;   // 制限 3 秒
    int n_;
    if (!(cin >> n_ >> M)) {   // 入力なし → 問題文の生成手順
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
        cerr << "[info] no input: generated seed=" << seed << " L=" << L << "\n";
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
    cerr << "[info] M=" << M << " distinct=" << weight.size() << " len=" << LMIN << ".." << LMAX << "\n";

    XorShift64 rng(20261205);
    static State s;
    for (auto& v : s.g) v = (uint8_t)rng.next_int(8);
    s.full_count(); s.save_best();

    AnnealingManager am;
    am.set(P_T0, P_T1, timer.ms(), TL - 120, Cooling::Exponential);
    run_sa(s, am, rng, timer, 5, 63);

    // 仕上げ: 全部含まれたら '.' を増やす
    s.g = s.best_g; s.full_count();
    int d = 0;
    if (s.c == M) {
        for (int v = 0; v < GC; v++) {
            uint8_t dot = 8;
            s.write(v / GN, v % GN, 0, 1, &dot);
            if (s.c == M) d++; else s.rollback();
        }
    }
    // 検証: 全再計算した c と出力
    State chk; chk.g = s.g; chk.full_count();
    for (int r = 0; r < GN; r++) { for (int j = 0; j < GN; j++) cout << (s.g[r * GN + j] == 8 ? '.' : (char)('A' + s.g[r * GN + j])); cout << '\n'; }
    cerr << "[result] M=" << M << " c=" << chk.c << " d=" << d << " score=" << case_score(chk.c, d) << " time=" << (int)timer.ms() << "ms\n";
}
