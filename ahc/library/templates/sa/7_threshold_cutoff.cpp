// =====================================================================
//  焼きなまし 7: 閾値を先に決めて差分計算を打ち切る      [C++20 / 単一ファイル]
// ---------------------------------------------------------------------
//  焼きなましの段階:
//    1 山登り → 2 キック → 3 焼きなまし → 4 多点 → 5 再加熱 → 6 ペナルティ → 7 打ち切り(これ)
//  考え方:
//    採用条件「悪化量 ≤ T·(−log u)」の右辺は、差分を計算する前に決められる。乱数 u を先に引いて
//    許容悪化量 L を決め、差分計算の途中で「もう L を超えるのが確実」と分かったら計算をやめて却下する。
//    採用される確率は普通の焼きなましと全く同じで、計算だけが軽くなる。
//    打ち切りの判定は「ここまでの新しい費用 + まだ足していない部分の費用の下界 > 旧費用 + L」。
//    下界が良いほど（＝まだ足していない部分が「悪くなるだけ」と言えるほど）早く打ち切れる。
//  使いどころ: 1 手の差分計算が重い（区間のシミュレーションや多数の項の和）問題で、費用の各項が 0 以上の場合。
//    終盤は温度が低く L が小さいので、ほとんどの手が早く打ち切られる
//  効果の目安（このデモ）: 1 手あたりに足す項の数が約 15% 減り、反復数が 1.1〜1.15 倍。
//    差分の大部分が手の前半で決まる問題（遅れが後ろへ伝わる、壊した部分を先に評価できる）ほど効く
//
//  書き換えるのは「問題ごとに書き換える部分」:
//    Move / State{score, init, full_score, propose, worsen(m, limit), apply} / read_input / output
//    worsen は悪化量（負なら改善）を返し、limit を超えると分かったら limit より大きい値を返して打ち切ってよい
//
//  cerr の見方:
//    [stat] cut=…%  打ち切りで却下した割合。終盤ほど高い
//    [cutoff]      1 手あたりに足した項の数。引数 nocut で打ち切りなしと比べられる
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
// #  デモ: 1 機械の重み付き遅れ最小化。N 個の仕事の順番を決め、Σ w_j · max(0, 終了時刻_j − 納期_j) を最小化
// #        近傍 = 1 つの仕事を別の位置へ移す / 2 つの仕事を入れ替える
// #        区間 [lo, hi] の外の終了時刻は変わらないので、区間の中だけ新しい費用を足し上げて差分を出す。
// #        費用の各項は 0 以上 → 足し上げ途中で「旧費用 + 許容悪化量」を超えたら、その時点で却下が確定する
// #        入力（任意）: N / p_1 w_1 d_1 / ...。空ならランダム生成
// #####################################################################
constexpr bool   MAXIMIZE      = false;
constexpr double TIME_LIMIT_MS = 1900;
constexpr int    MAXN = 2000;
int N;
array<int, MAXN> P, W, DUE;
long long TERMS = 0;   // 差分計算で足した項の数（打ち切りの効果を見る用）

void read_input(XorShift64& rng) {
    if (cin >> N) { for (int i = 0; i < N; i++) cin >> P[i] >> W[i] >> DUE[i]; return; }
    N = 400;
    long long tot = 0;
    for (int i = 0; i < N; i++) { P[i] = rng.range(1, 100); W[i] = rng.range(1, 10); tot += P[i]; }
    for (int i = 0; i < N; i++) DUE[i] = rng.range(0, (int)(tot * 0.3));
    cerr << "[info] no input: generated N=" << N << "\n";
}

struct Move { uint8_t type = 0; int i = 0, j = 0; };
const char* MOVE_NAME[] = {"insert", "swap"};

struct State {
    double score = 0;                       // ★フレームワークが管理
    array<int, MAXN> seq{};
    array<long long, MAXN + 1> C{}, PC{};  // C[k] = k 番目の終了時刻、PC[k] = 先頭 k 個の費用の和
    void rebuild(int from) {
        long long t = from ? C[from - 1] : 0;
        for (int k = from; k < N; k++) { t += P[seq[k]]; C[k] = t; PC[k + 1] = PC[k] + (long long)W[seq[k]] * max(0LL, t - DUE[seq[k]]); }
    }
    void init(XorShift64&) {   // 納期の早い順（EDD）
        for (int k = 0; k < N; k++) seq[k] = k;
        sort(seq.begin(), seq.begin() + N, [](int a, int b) { return DUE[a] < DUE[b]; });
        PC[0] = 0; rebuild(0);
    }
    double full_score() const {
        long long t = 0, s = 0;
        for (int k = 0; k < N; k++) { t += P[seq[k]]; s += (long long)W[seq[k]] * max(0LL, t - DUE[seq[k]]); }
        return (double)s;
    }
    bool propose(XorShift64& rng, Move& m, double) const {
        m.type = rng.next_int(100) < 60 ? 0 : 1;
        m.i = rng.next_int(N); m.j = rng.next_int(N);
        if (m.type == 0) { int w = rng.range(1, 200); m.j = clamp(m.i + (rng.next_int(2) ? w : -w), 0, N - 1); }   // 近くへ動かす
        return m.i != m.j;
    }
    // ★打ち切り付きの差分: 悪化量 w（負なら改善）を返す。w が limit を超えると分かった時点で、
    //   limit より大きい値を返して打ち切ってよい（その手は却下される）。
    //   打ち切りの判定は「ここまでの新しい費用 + まだ足していない仕事の費用の下界 > 旧費用 + limit」。
    //   仕事を前へ移す手（i > j）では、間の仕事は後ろへずれるだけ（終了が遅くなるだけ）なので、
    //   まだ足していない仕事の新しい費用 ≥ 旧費用。下界にその旧費用の和（PC の差）を使える。
    //   下界が取れない手（後ろへ移す・入れ替え）は下界 0 で判定する（打ち切りは弱いが正しい）
    double worsen(const Move& m, double limit) const {
        const int lo = min(m.i, m.j), hi = max(m.i, m.j);
        const double old_seg = (double)(PC[hi + 1] - PC[lo]), cap = old_seg + limit;
        long long t = lo ? C[lo - 1] : 0;
        double acc = 0;
        auto add = [&](int job) { t += P[job]; acc += (double)W[job] * max(0LL, t - DUE[job]); TERMS++; };
        if (m.type == 0 && m.i > m.j) {          // 前へ: seq[i] を j に置き、seq[j..i-1] は p だけ遅れる
            add(seq[m.i]);
            for (int k = m.j; k < m.i; k++) {
                add(seq[k]);
                if (acc + (double)(PC[m.i] - PC[k + 1]) > cap) return acc + (double)(PC[m.i] - PC[k + 1]) - old_seg;
            }
        } else if (m.type == 0) {                 // 後ろへ: seq[i+1..j] は早まる → 下界 0
            for (int k = m.i + 1; k <= m.j; k++) { add(seq[k]); if (acc > cap) return acc - old_seg; }
            add(seq[m.i]);
        } else {
            for (int k = lo; k <= hi; k++) { add(seq[k == lo ? hi : k == hi ? lo : k]); if (acc > cap) return acc - old_seg; }
        }
        return acc - old_seg;
    }
    void apply(const Move& m) {
        const int lo = min(m.i, m.j);
        if (m.type == 0) {
            if (m.i < m.j) rotate(seq.begin() + m.i, seq.begin() + m.i + 1, seq.begin() + m.j + 1);
            else rotate(seq.begin() + m.j, seq.begin() + m.i, seq.begin() + m.i + 1);
        } else swap(seq[m.i], seq[m.j]);
        rebuild(lo);
    }
};
void output(const State& s) { for (int k = 0; k < N; k++) cout << s.seq[k] << (k + 1 < N ? ' ' : '\n'); }
// #####################################################################
// #  ■ 問題ごとに書き換える部分（ここまで）
// #####################################################################

// =====================================================================
//  フレームワーク（通常は書き換えない）
// =====================================================================
constexpr int LOG_BITS = 12, LOG_SIZE = 1 << LOG_BITS;
const array<float, LOG_SIZE> NEG_LOG_U = [] {   // −log(u)（0 以上）
    array<float, LOG_SIZE> t{};
    for (int i = 0; i < LOG_SIZE; i++) t[i] = (float)-log((i + 0.5) / LOG_SIZE);
    return t;
}();
struct Stats {
    long long iter = 0, invalid = 0, cut = 0;
    array<long long, 8> tried{}, acc{};
    void report() const {
        cerr << "[stat] iter=" << iter << " invalid=" << invalid << " cut=" << cut << " (" << fixed << setprecision(1) << 100.0 * cut / max(1LL, iter) << "%)\n";
        for (int t = 0; t < 8; t++) if (tried[t])
            cerr << "[stat]   " << setw(8) << (t < (int)size(MOVE_NAME) ? MOVE_NAME[t] : "?") << ": tried=" << tried[t] << " acc=" << setprecision(2) << 100.0 * acc[t] / tried[t] << "%\n";
    }
};

// ★閾値を先に決める: 乱数 u を先に引き、許容悪化量 L = T·(−log u) を決めてから差分を計算する。
//   採用条件「悪化量 ≤ L」は変わらない（普通の焼きなましと同じ確率で採用される）が、
//   差分計算の途中で L を超えたら打ち切れる。CUTOFF = false なら打ち切らずに最後まで計算する（比較用）
template <bool CUTOFF>
inline bool step(State& s, XorShift64& rng, double temp, Stats& st) {
    Move m;
    if (!s.propose(rng, m, 0)) { st.invalid++; return false; }
    st.tried[m.type]++;
    const double L = temp * NEG_LOG_U[rng.next() & (LOG_SIZE - 1)];
    const double w = s.worsen(m, CUTOFF ? L : 1e300);
    if (w <= L) {
        s.apply(m); s.score += MAXIMIZE ? -w : w; st.acc[m.type]++;
        return true;
    }
    st.cut += CUTOFF;
    return false;
}

// 差分の自動検証: 打ち切りなしの worsen と全計算を照合（乱数は戻す）
void verify_diff(XorShift64& rng) {
    const XorShift64 saved = rng;
    static State w;
    w = State{}; w.init(rng); w.score = w.full_score();
    int bad = 0, tested = 0;
    for (int k = 0; k < 1500 && tested < 300; k++) {
        Move m;
        if (!w.propose(rng, m, 0)) continue;
        const double before = w.full_score(), d = w.worsen(m, 1e300);
        w.apply(m); tested++;
        const double act = w.full_score() - before;
        if (fabs(act - (MAXIMIZE ? -d : d)) > 1e-6 * max(1.0, fabs(before)) && ++bad <= 5) cerr << "[verify] NG type=" << (int)m.type << " worsen=" << d << " actual=" << act << "\n";
    }
    cerr << (bad ? "[verify] ★差分がずれた手あり\n" : "[verify] OK (" + to_string(tested) + " 手を全計算と照合)\n");
    rng = saved;
}

template <bool CUTOFF>
void anneal(State& s, XorShift64& rng, double end_ms, double T0, double T1, Stats& st) {
    static State best;
    best = s;
    const double begin = timer.ms(), span = end_ms - begin;
    double temp = T0, prev = begin;
    int block = 64;
    while (true) {
        for (int k = 0; k < block; k++)
            if (step<CUTOFF>(s, rng, temp, st) && (MAXIMIZE ? s.score > best.score : s.score < best.score) && (timer.ms() - begin) > 0.5 * span) best = s;
        st.iter += block;
        const double now = timer.ms();
        if (now >= end_ms) break;
        temp = T0 * pow(T1 / T0, (now - begin) / span);
        if (now - prev < 0.2 && block < (1 << 20)) block <<= 1; else if (now - prev > 0.8 && block > 1) block >>= 1;
        prev = now;
    }
    if (MAXIMIZE ? best.score > s.score : best.score < s.score) s = best;
}

int main(int argc, char** argv) {
    XorShift64 rng(20261206);
    read_input(rng);
    verify_diff(rng);
    const bool cutoff = !(argc >= 2 && string(argv[1]) == "nocut");   // 比較用: 引数 nocut で打ち切りなし
    static State s;
    s.init(rng); s.score = s.full_score();
    const double start = s.score, T0 = 2000, T1 = 1;
    Stats st;
    if (cutoff) anneal<true>(s, rng, TIME_LIMIT_MS, T0, T1, st);
    else anneal<false>(s, rng, TIME_LIMIT_MS, T0, T1, st);
    output(s);
    st.report();
    cerr << fixed << setprecision(1) << "[cutoff] 1 手あたりに足した項の数 = " << (double)TERMS / max(1LL, st.iter) << "\n";
    cerr << fixed << setprecision(0) << "[result] cutoff=" << cutoff << " start=" << start << " score=" << s.full_score() << " tracked=" << s.score
         << " iter=" << st.iter << " time=" << (int)timer.ms() << "ms\n";
}
