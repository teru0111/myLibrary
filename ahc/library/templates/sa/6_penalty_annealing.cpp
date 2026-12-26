// =====================================================================
//  焼きなまし 6: ペナルティ付き焼きなまし（制約違反を許して探す）  [C++20 / 単一ファイル]
// ---------------------------------------------------------------------
//  焼きなましの段階:
//    1 山登り → 2 山登り+キック → 3 焼きなまし → 4 多点スタート → 5 再加熱 → 6 ペナルティ(これ)
//  評価 = 素点 raw の改善量 − W(t) × 違反量 viol（viol ≥ 0, 0 なら実行可能）
//    W(t) = PEN_START · (PEN_END / PEN_START)^進捗  … 序盤は違反を気にせず動き回り、終盤は違反が許されなくなる
//  最良解は「違反 0 の状態」の中でだけ記録する。終了時に違反が残っていれば REPAIR_MS で違反を消す山登りをかける。
//  使いどころ: 制約を満たしたまま動ける近傍が作りにくい問題（容量・個数・連結などの制約）
//
//  書き換えるのは「問題ごとに書き換える部分」:
//    struct Move  { uint8_t type; ... }
//    struct Delta { double raw, viol; }       手による素点・違反量の変化
//    struct State {
//      APPLY_THEN_UNDO / double raw, viol (フレームワークが管理)
//      init(rng) / full_raw() / full_viol()
//      propose(rng, Move&, progress)
//      delta(m) → Delta / apply(m)          または  try_apply(m) → Delta / undo(m)
//    }
//  違反量の設計: 「違反 1 単位を消すのに素点を何単位あきらめてよいか」が W の目安。
//    PEN_END は素点で得られる得より十分大きく（違反を残す得が無いように）
//
//  cerr の見方:
//    [PSA]     W と現在の viol、実行可能だった割合 feas%。
//              終盤になっても feas% が 0 なら PEN_END を上げる、序盤から 100% なら PEN_START を下げる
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
// #  デモ: 複数ナップサック。N 個の品物を K 個の袋（容量 C_k）に入れるか入れないかを決め、
// #        入れた品物の価値の合計を最大化する。違反量 = Σ max(0, 袋の重さ − 容量)
// #        近傍 = 1 個を別の袋（または外）へ / 別々の袋の 2 個を入れ替え
// #        入力（任意）: N K / w_1 v_1 / ... / C_1 ... C_K 。空ならランダム生成
// #####################################################################
constexpr bool   MAXIMIZE      = true;
constexpr double TIME_LIMIT_MS = 1900;
constexpr double TEMP_START    = -1;    // 負なら自動推定
constexpr double TEMP_END      = -1;
constexpr double PEN_START     = 0.3;   // W の初期値
constexpr double PEN_END       = 30;    // W の終値
constexpr double REPAIR_MS     = 50;    // 最後に違反を消す山登りに使う時間

constexpr int MAXN = 1000, MAXK = 32;
int N, K;
array<int, MAXN> W, V;
array<int, MAXK> CAP;

void read_input(XorShift64& rng) {
    if (!(cin >> N >> K)) {
        N = 300; K = 8;
        long long tw = 0;
        for (int i = 0; i < N; i++) { W[i] = rng.range(10, 100); V[i] = (int)lround(W[i] * (0.5 + rng.next_double())); tw += W[i]; }
        for (int k = 0; k < K; k++) CAP[k] = (int)(tw * 0.35 / K * (0.7 + 0.6 * rng.next_double()));
        cerr << "[info] no input: generated N=" << N << " K=" << K << "\n";
    } else {
        for (int i = 0; i < N; i++) cin >> W[i] >> V[i];
        for (int k = 0; k < K; k++) cin >> CAP[k];
    }
}

struct Move { uint8_t type = 0; int i = 0, j = 0, to = 0; };
const char* MOVE_NAME[] = {"move", "swap"};
struct Delta { double raw, viol; };

struct State {
    static constexpr bool APPLY_THEN_UNDO = false;
    double raw = 0, viol = 0;              // ★フレームワークが管理
    array<int8_t, MAXN> bin{};             // -1 = 入れない
    array<int, MAXK> load{};

    void init(XorShift64& rng) {           // 違反だらけのランダム解から始めてよい
        load.fill(0);
        for (int i = 0; i < N; i++) { bin[i] = (int8_t)(rng.range(0, K) - 1); if (bin[i] >= 0) load[bin[i]] += W[i]; }
    }
    double full_raw() const { double s = 0; for (int i = 0; i < N; i++) if (bin[i] >= 0) s += V[i]; return s; }
    double full_viol() const { double s = 0; for (int k = 0; k < K; k++) s += max(0, load[k] - CAP[k]); return s; }

    static inline int over(int l, int k) { return max(0, l - CAP[k]); }
    bool propose(XorShift64& rng, Move& m, double /*progress*/) const {
        if (rng.next_int(100) < 60) {
            m.type = 0; m.i = rng.next_int(N); m.to = rng.range(0, K) - 1;
            return m.to != bin[m.i];
        }
        m.type = 1; m.i = rng.next_int(N); m.j = rng.next_int(N);
        return bin[m.i] != bin[m.j];
    }
    Delta delta(const Move& m) const {
        if (m.type == 0) {
            int a = bin[m.i], b = m.to, w = W[m.i];
            double dv = 0;
            if (a >= 0) dv += over(load[a] - w, a) - over(load[a], a);
            if (b >= 0) dv += over(load[b] + w, b) - over(load[b], b);
            return {double((b >= 0) - (a >= 0)) * V[m.i], dv};
        }
        int a = bin[m.i], b = bin[m.j], d = W[m.j] - W[m.i];   // i: a→b, j: b→a
        double dv = 0, dr = 0;
        if (a >= 0) dv += over(load[a] + d, a) - over(load[a], a);
        if (b >= 0) dv += over(load[b] - d, b) - over(load[b], b);
        if (a < 0) dr += V[m.i] - V[m.j];   // 外にあった i が入り、j が外へ
        if (b < 0) dr += V[m.j] - V[m.i];
        return {dr, dv};
    }
    void apply(const Move& m) {
        if (m.type == 0) {
            if (bin[m.i] >= 0) load[bin[m.i]] -= W[m.i];
            bin[m.i] = (int8_t)m.to;
            if (m.to >= 0) load[m.to] += W[m.i];
            return;
        }
        int a = bin[m.i], b = bin[m.j], d = W[m.j] - W[m.i];
        if (a >= 0) load[a] += d;
        if (b >= 0) load[b] -= d;
        swap(bin[m.i], bin[m.j]);
    }
};

void output(const State& s) {
    for (int i = 0; i < N; i++) cout << (int)s.bin[i] << (i + 1 < N ? ' ' : '\n');
}
// #####################################################################
// #  ■ 問題ごとに書き換える部分（ここまで）
// #####################################################################

// =====================================================================
//  フレームワーク（通常は書き換えない）
// =====================================================================
inline double gain_of(double d) { return MAXIMIZE ? d : -d; }
inline bool better(double a, double b) { return MAXIMIZE ? a > b : a < b; }
constexpr double VALID_EPS = 1e-9;   // viol がこれ以下なら実行可能

constexpr int LOG_BITS = 12, LOG_SIZE = 1 << LOG_BITS;
const array<float, LOG_SIZE> LOG_U = [] {
    array<float, LOG_SIZE> t{};
    for (int i = 0; i < LOG_SIZE; i++) t[i] = (float)log((i + 0.5) / LOG_SIZE);
    return t;
}();

struct Stats {
    static constexpr int MT = 8;
    long long iter = 0, invalid = 0;
    array<long long, MT> tried{}, acc{};
    void report() const {
        cerr << "[stat] iter=" << iter << " invalid=" << invalid << "\n";
        for (int t = 0; t < MT; t++) if (tried[t])
            cerr << "[stat]   " << setw(8) << (t < (int)size(MOVE_NAME) ? MOVE_NAME[t] : "?") << ": tried=" << tried[t]
                 << " acc=" << fixed << setprecision(2) << 100.0 * acc[t] / tried[t] << "%\n";
    }
};
inline void tune_block(int& block, double dt_ms) {
    if (dt_ms < 0.2 && block < (1 << 20)) block <<= 1;
    else if (dt_ms > 0.8 && block > 1) block >>= 1;
}

// 1 手試す。評価 = gain(raw) − w·Δviol
template <class S>
inline bool pstep(S& s, XorShift64& rng, double temp, double w, Stats& st, double progress) {
    Move m;
    if (!s.propose(rng, m, progress)) { st.invalid++; return false; }
    st.tried[m.type]++;
    Delta d;
    if constexpr (S::APPLY_THEN_UNDO) d = s.try_apply(m); else d = s.delta(m);
    const double g = gain_of(d.raw) - w * d.viol;
    if (g >= 0 || g > temp * LOG_U[rng.next() & (LOG_SIZE - 1)]) {
        if constexpr (!S::APPLY_THEN_UNDO) s.apply(m);
        s.raw += d.raw; s.viol = max(0.0, s.viol + d.viol); st.acc[m.type]++;
        return true;
    }
    if constexpr (S::APPLY_THEN_UNDO) s.undo(m);
    return false;
}

// ★差分計算の自動検証: raw と viol の両方を全計算と照合する
constexpr int VERIFY_MOVES = 300;
template <class S>
void verify_diff(XorShift64& rng) {
    const XorShift64 saved = rng;
    static S w;
    w = S{}; w.init(rng);
    int bad = 0, tested = 0;
    for (int k = 0; k < VERIFY_MOVES * 5 && tested < VERIFY_MOVES; k++) {
        Move m;
        if (!w.propose(rng, m, 0.0)) continue;
        const double r0 = w.full_raw(), v0 = w.full_viol();
        Delta d;
        if constexpr (S::APPLY_THEN_UNDO) d = w.try_apply(m); else { d = w.delta(m); w.apply(m); }
        tested++;
        const double dr = w.full_raw() - r0, dv = w.full_viol() - v0;
        if ((fabs(dr - d.raw) > 1e-6 * max(1.0, fabs(r0)) || fabs(dv - d.viol) > 1e-6 * max(1.0, fabs(v0))) && ++bad <= 5)
            cerr << "[verify] NG type=" << (int)m.type << " raw " << d.raw << " vs " << dr << " / viol " << d.viol << " vs " << dv << "\n";
    }
    if (bad) cerr << "[verify] ★差分がずれた手 " << bad << " / " << tested << "\n";
    else cerr << "[verify] OK (" << tested << " 手で raw と viol を全計算と照合)\n";
    rng = saved;
}

// 温度の当たり: W = PEN_START での評価の悪化幅の分布から
template <class S>
pair<double, double> auto_temperature(S& s, XorShift64& rng, int samples = 2000) {
    const XorShift64 saved = rng;
    vector<double> worse;
    for (int k = 0; k < samples * 5 && (int)worse.size() < samples; k++) {
        Move m;
        if (!s.propose(rng, m, 0.0)) continue;
        Delta d;
        if constexpr (S::APPLY_THEN_UNDO) { d = s.try_apply(m); s.undo(m); } else d = s.delta(m);
        double g = gain_of(d.raw) - PEN_START * d.viol;
        if (g < 0) worse.push_back(-g);
    }
    rng = saved;
    if (worse.empty()) return {1.0, 1e-3};
    sort(worse.begin(), worse.end());
    double T0 = worse[worse.size() / 2] / -log(0.5), T1 = max(worse[worse.size() / 10] / -log(0.01), T0 * 1e-4);
    return {T0, min(T0, T1)};
}

template <class S>
void penalty_anneal(S& s, XorShift64& rng, double end_ms, double T0, double T1, Stats& st, int log_lines = 10) {
    static S best;
    bool has = s.viol <= VALID_EPS;
    if (has) best = s;
    const double begin = timer.ms(), span = end_ms - begin;
    if (span <= 0) return;
    double temp = T0, w = PEN_START, progress = 0, prev = begin, next_log = begin;
    long long win = 0, win_feas = 0;
    int block = 64;
    cerr << fixed << setprecision(4) << "[PSA] T0=" << T0 << " T1=" << T1 << " W: " << PEN_START << " -> " << PEN_END << "\n"
         << "[PSA]   time(ms)        iter         temp          W          raw       viol   feas%     best_valid\n";
    while (true) {
        for (int k = 0; k < block; k++) {
            if (pstep(s, rng, temp, w, st, progress) && s.viol <= VALID_EPS && (!has || better(s.raw, best.raw))) { best = s; has = true; }
            win_feas += s.viol <= VALID_EPS;
        }
        st.iter += block; win += block;
        const double now = timer.ms();
        if (now >= end_ms) break;
        progress = (now - begin) / span;
        temp = T0 * pow(T1 / T0, progress);
        w = PEN_START * pow(PEN_END / PEN_START, progress);
        tune_block(block, now - prev); prev = now;
        if (log_lines > 0 && now >= next_log) {
            cerr << "[PSA] " << setw(10) << setprecision(0) << now << setw(12) << st.iter << setprecision(4) << setw(13) << temp
                 << setw(11) << w << setw(13) << s.raw << setw(11) << s.viol << setw(8) << setprecision(1) << 100.0 * win_feas / max(1LL, win)
                 << setw(15) << setprecision(4) << (has ? best.raw : NAN) << "\n";
            next_log += span / log_lines; win = win_feas = 0;
        }
    }
    if (has && (s.viol > VALID_EPS || better(best.raw, s.raw))) s = best;
}

// 保険: 違反が残っていたら、違反を減らす手（同点なら素点が良くなる手）だけを採る山登り
template <class S>
void repair(S& s, XorShift64& rng, double end_ms, Stats& st) {
    if (s.viol <= VALID_EPS) return;
    cerr << "[repair] viol=" << s.viol << "\n";
    while (s.viol > VALID_EPS && timer.ms() < end_ms)
        for (int k = 0; k < 256; k++) pstep(s, rng, 0.0, 1e9, st, 1.0);
    s.viol = s.full_viol();
    cerr << "[repair] -> viol=" << s.viol << "\n";
}

int main() {
    XorShift64 rng(20261205);
    read_input(rng);
    verify_diff<State>(rng);

    static State s;
    s.init(rng);
    s.raw = s.full_raw(); s.viol = s.full_viol();
    auto [T0, T1] = auto_temperature(s, rng);
    if (TEMP_START > 0) T0 = TEMP_START;
    if (TEMP_END > 0) T1 = TEMP_END;

    Stats st;
    penalty_anneal(s, rng, TIME_LIMIT_MS - REPAIR_MS, T0, T1, st);
    repair(s, rng, TIME_LIMIT_MS, st);
    output(s);

    const double fr = s.full_raw(), fv = s.full_viol();
    cerr << fixed << setprecision(4) << "[check] raw tracked=" << s.raw << " full=" << fr << " / viol tracked=" << s.viol << " full=" << fv
         << (fabs(fr - s.raw) > 1e-6 * max(1.0, fabs(fr)) ? "  ★ずれ" : "") << "\n";
    st.report();
    cerr << "[result] score=" << fr << " valid=" << (fv <= VALID_EPS) << " iter=" << st.iter << " time=" << (int)timer.ms() << "ms\n";
}
