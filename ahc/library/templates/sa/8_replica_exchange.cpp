// =====================================================================
//  焼きなまし 8: レプリカ交換法（並列テンパリング）  [C++20 / 単一ファイル]
// ---------------------------------------------------------------------
//  焼きなましの段階:
//    1 山登り → 2 山登り+キック → 3 焼きなまし → 4 多点スタート → 5 再加熱 → 6 ペナルティ → 7 打ち切り → 8 レプリカ交換(これ)
//  温度の違う REPLICAS 本の状態を同時に持ち、それぞれを固定の温度で焼く。ときどき隣り合う温度の状態を
//  確率 min(1, exp((1/T_i − 1/T_j)·(E_i − E_j))) で入れ替える（E は小さいほど良いエネルギー）。
//  高温側で谷を越えた状態が低温側へ降りてくるので、1 本の焼きなましより局所解に捕まりにくい。
//  温度を下げていく必要がないので、冷却の速さを調整しなくてよい。最後の QUENCH の割合は最良の状態を低温で仕上げる。
//  使いどころ: 1 本の焼きなましが初期解や乱数で大きくばらつく問題、谷の深い（局所解の多い）問題。
//              状態のコピーが重い問題では不向き（交換は番号の入れ替えなのでコピーしないが、最良解の保存でコピーする）
//
//  書き換える部分は 3_annealing.cpp と同じ約束（State と Move をそのまま使える）
//
//  cerr の見方:
//    [RE]      温度ごとの採用率と交換の成立率。温度の間隔は交換率が SWAP_TARGET に近づくよう自動で直す。
//              それでも交換率がほぼ 0% の組があるなら、温度の範囲に対して REPLICAS が少ない（増やす）
//    [SA]      仕上げの焼きなましの推移（3 と同じ）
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
// #  デモ: ランダム点の巡回セールスマン（巡回路長を最小化）
// #        近傍 = 2-opt（区間反転） / Or-opt（長さ 1〜3 の区間を別の辺へ移す、反転あり）
// #        入力（任意）: N / x_1 y_1 / ... 。空ならランダム生成
// #####################################################################
constexpr bool   MAXIMIZE      = false;   // スコアを最大化するなら true
constexpr double TIME_LIMIT_MS = 1900;    // 制限時間 - 余裕
constexpr double TEMP_START    = -1;      // 開始温度（負なら auto_temperature で推定）
constexpr double TEMP_END      = -1;      // 終了温度（同上）

constexpr int MAXN = 2000;
int N;
array<double, MAXN> PX, PY;
inline double dist(int a, int b) { return hypot(PX[a] - PX[b], PY[a] - PY[b]); }

void read_input(XorShift64& rng) {
    if (!(cin >> N)) {
        N = 200;
        for (int i = 0; i < N; i++) PX[i] = rng.range(0, 1000), PY[i] = rng.range(0, 1000);
        cerr << "[info] no input: generated N=" << N << "\n";
    } else {
        for (int i = 0; i < N; i++) cin >> PX[i] >> PY[i];
    }
}

// 手。type は 0..7（手の種類ごとの統計に使う）。小さく保つ
struct Move { uint8_t type = 0; bool rev = false; int16_t len = 0; int i = 0, j = 0; };
const char* MOVE_NAME[] = {"2-opt", "or-opt"};

struct State {
    // false: propose → delta（状態は変えない）→ 採用時だけ apply
    // true : propose → try_apply（変えて差分を返す）→ 却下時に undo
    //        差分を求めるのに実際に書き換える方が楽な問題はこちら
    static constexpr bool APPLY_THEN_UNDO = false;

    double score = 0;          // ★フレームワークが管理する（apply では触らない）
    array<int, MAXN> tour{};   // ★可変データはすべて State の中に置く（verify_diff がコピーで検査するため）

    void init(XorShift64& rng) {
        for (int i = 0; i < N; i++) tour[i] = i;
        for (int i = N - 1; i > 0; i--) swap(tour[i], tour[rng.next_int(i + 1)]);
    }
    double full_score() const {
        double s = 0;
        for (int i = 0; i < N; i++) s += dist(tour[i], tour[(i + 1) % N]);
        return s;
    }
    // 手を 1 つ選ぶ（状態は変えない）。作れなければ false
    bool propose(XorShift64& rng, Move& m, double /*progress*/) const {
        if (N < 8) return false;
        if (rng.next_int(100) < 70) {   // 2-opt: [i, j] を反転
            m.type = 0;
            int i = rng.next_int(N), j = rng.next_int(N);
            if (i > j) swap(i, j);
            if (j - i < 2 || (i == 0 && j == N - 1)) return false;
            m.i = i; m.j = j;
        } else {                         // Or-opt: [i, i+len) を辺 (j, j+1) の間へ
            m.type = 1;
            m.len = (int16_t)rng.range(1, 3);
            m.i = rng.next_int(N - m.len + 1);
            m.j = rng.next_int(N);
            m.rev = rng.coin(0.5);
            int pv = (m.i - 1 + N) % N;
            if (m.j == pv || (m.j >= m.i && m.j < m.i + m.len)) return false;
        }
        return true;
    }
    // その手を指したときのスコアの変化量（状態は変えない）
    double delta(const Move& m) const {
        if (m.type == 0) {
            int a = tour[(m.i - 1 + N) % N], b = tour[m.i], c = tour[m.j], d = tour[(m.j + 1) % N];
            return dist(a, c) + dist(b, d) - dist(a, b) - dist(c, d);
        }
        int pv = tour[(m.i - 1 + N) % N], f = tour[m.i], l = tour[m.i + m.len - 1], nx = tour[(m.i + m.len) % N];
        int u = tour[m.j], w = tour[(m.j + 1) % N];
        double rem = dist(pv, f) + dist(l, nx) + dist(u, w);
        double add = dist(pv, nx) + (m.rev ? dist(u, l) + dist(f, w) : dist(u, f) + dist(l, w));
        return add - rem;
    }
    // 手を適用する（score は触らない）
    void apply(const Move& m) {
        if (m.type == 0) { reverse(tour.begin() + m.i, tour.begin() + m.j + 1); return; }
        int a, b;   // 移動後に区間が占める範囲 [a, b)
        if (m.j >= m.i + m.len) { rotate(tour.begin() + m.i, tour.begin() + m.i + m.len, tour.begin() + m.j + 1); a = m.j + 1 - m.len; }
        else { rotate(tour.begin() + m.j + 1, tour.begin() + m.i, tour.begin() + m.i + m.len); a = m.j + 1; }
        b = a + m.len;
        if (m.rev) reverse(tour.begin() + a, tour.begin() + b);
    }
    // (APPLY_THEN_UNDO = true のときだけ必要)
    // double try_apply(const Move& m) { double d = delta(m); apply(m); return d; }
    // void undo(const Move& m) { ... apply の逆 ... }
};

void output(const State& s) {
    for (int i = 0; i < N; i++) cout << s.tour[i] << (i + 1 < N ? ' ' : '\n');
}
// #####################################################################
// #  ■ 問題ごとに書き換える部分（ここまで）
// #####################################################################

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

// ------------------------------ レプリカ交換 ------------------------------
constexpr int    REPLICAS    = 16;     // 状態の本数（温度の段数）
constexpr double HIGH_SCALE  = 0.2;    // 最高温度 = 自動推定の開始温度 × これ（焼きなましの開始温度は高すぎて交換が成立しない）
constexpr int    SWAP_EVERY  = 256;    // 各レプリカがこの回数だけ手を試すごとに交換を試みる
constexpr double QUENCH      = 0.1;    // 最後のこの割合の時間は、最良の状態を低温へ冷やして仕上げる
constexpr double SWAP_TARGET = 0.25;   // 交換の成立率の目標。温度の間隔を自動で調整して近づける（端の 2 つの温度は固定）
constexpr int    ADAPT_EVERY = 32;     // この回数の交換ラウンドごとに温度の間隔を直す

template <class S>
void replica_exchange(S& s, XorShift64& rng, double end_ms, double T0, double T1, Stats& st) {
    static vector<S> rep(REPLICAS);
    static S best;
    for (auto& r : rep) r = s;
    best = s;
    // 温度は T0（高温）から T1（低温）まで等比に並べる。temp[0] が最も高い
    array<double, REPLICAS> temp{};
    const double TH = max(T1 * 1.0001, T0 * HIGH_SCALE);
    for (int r = 0; r < REPLICAS; r++) temp[r] = REPLICAS == 1 ? T1 : TH * pow(T1 / TH, (double)r / (REPLICAS - 1));
    array<int, REPLICAS> who{};            // who[k] = 温度 k を担当しているレプリカの番号
    iota(who.begin(), who.end(), 0);
    array<long long, REPLICAS> acc{}, tried{};
    array<long long, REPLICAS> sw_try{}, sw_ok{};   // 温度 k と k+1 の交換
    const double begin = timer.ms(), stop = begin + (end_ms - begin) * (1 - QUENCH);
    auto energy = [](double score) { return MAXIMIZE ? -score : score; };
    int rounds = 0;
    array<long long, REPLICAS> win_try{}, win_ok{};
    while (timer.ms() < stop) {
        for (int k = 0; k < REPLICAS; k++) {
            S& x = rep[who[k]];
            for (int i = 0; i < SWAP_EVERY; i++) {
                if (step(x, rng, temp[k], 0.5, st)) { acc[k]++; if (better(x.score, best.score)) best = x; }
            }
            tried[k] += SWAP_EVERY; st.iter += SWAP_EVERY;
        }
        // 隣り合う温度で交換（偶数回と奇数回で組を交互に）
        for (int k = rounds & 1; k + 1 < REPLICAS; k += 2) {
            const double ei = energy(rep[who[k]].score), ej = energy(rep[who[k + 1]].score);
            const double a = (1 / temp[k] - 1 / temp[k + 1]) * (ei - ej);   // 高温側の方が良ければ a > 0
            sw_try[k]++; win_try[k]++;
            if (a >= 0 || rng.next_double() < exp(a)) { swap(who[k], who[k + 1]); sw_ok[k]++; win_ok[k]++; }
        }
        rounds++;
        // 温度の間隔の調整: 交換が成立しにくい組は log 温度の間隔を縮め、成立しやすい組は広げる（両端は固定）
        if (REPLICAS > 2 && rounds % ADAPT_EVERY == 0) {
            array<double, REPLICAS> gap{}; double total = 0, newsum = 0;
            for (int k = 0; k + 1 < REPLICAS; k++) {
                gap[k] = log(temp[k] / temp[k + 1]); total += gap[k];
                const double rate = win_try[k] ? (double)win_ok[k] / win_try[k] : SWAP_TARGET;
                gap[k] *= exp(2.0 * (rate - SWAP_TARGET));
                newsum += gap[k];
                win_try[k] = win_ok[k] = 0;
            }
            for (int k = 1; k < REPLICAS; k++) temp[k] = temp[k - 1] / exp(gap[k - 1] * total / newsum);
        }
    }
    cerr << "[RE] rounds=" << rounds << " best=" << fixed << setprecision(4) << best.score << "\n";
    for (int k = 0; k < REPLICAS; k++) {
        cerr << "[RE]   T=" << setw(12) << setprecision(6) << temp[k] << " acc=" << setprecision(2) << setw(6) << 100.0 * acc[k] / max(1LL, tried[k]) << "%"
             << " score=" << setprecision(4) << rep[who[k]].score;
        if (k + 1 < REPLICAS) cerr << "  swap(" << k << "," << k + 1 << ")=" << setprecision(1) << 100.0 * sw_ok[k] / max(1LL, sw_try[k]) << "%";
        cerr << "\n";
    }
    // 仕上げ: 最良の状態を最低温度からさらに冷やす
    s = best;
    anneal(s, rng, end_ms, T1, T1 * 0.01, st, 3);
}

int main() {
    XorShift64 rng(20261205);
    read_input(rng);
    verify_diff<State>(rng);

    static State s;
    s.init(rng);
    s.score = s.full_score();
    auto [T0, T1] = auto_temperature(s, rng);
    if (TEMP_START > 0) T0 = TEMP_START;
    if (TEMP_END > 0) T1 = TEMP_END;

    Stats st;
    replica_exchange(s, rng, TIME_LIMIT_MS, T0, T1, st);
    output(s);
    final_check(s, st);
}
