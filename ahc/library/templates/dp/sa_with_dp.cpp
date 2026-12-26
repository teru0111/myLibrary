// =====================================================================
//  焼きなまし × 部分問題 DP（片方を焼き、もう片方を DP で最適に追従させる）   [C++20 / 単一ファイル]
// ---------------------------------------------------------------------
//  骨格（ここでは単語の順番）を焼きなましで動かし、骨格を決めれば最適に決まる部分（各文字を打つマス）は
//  DP でいつも最適にしておく。DP を毎回最初からやり直すと遅いので、前向き DP F と後ろ向き DP B を持ち、
//  手で変わる区間だけを F の手前から計算し直して B とつなぐ（前後 DP による差分計算）。
//  焼きなましの枠組みは sa/3_annealing.cpp と同じ。DP 部品は dp/subproblem_dp.cpp。解説は notes/14_subproblem_dp.md
//
//  cerr の見方:
//    [verify]  差分（区間だけ DP し直して B とつないだ値）と、DP を全部やり直した値の照合
//    [SA]      推移。USE_FB=false（変わった所から最後まで計算し直す）にすると iter/s が何分の一かに落ちる
//    [output]  最終的な順番で各文字のマスを layered_shortest（P1）で復元したときの費用（= score）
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

constexpr double INF = 1e300;
// ----------------------------------------------------------------------
//  P1 層状の最短路（Viterbi）
//  層 i（0..L-1）に候補 K[i] 個。候補 a を選ぶ費用 node_cost(i, a)、層 i の a から層 i+1 の b へ進む費用
//  edge_cost(i, a, b)。各層から 1 つずつ選ぶ費用最小の組を返す（choice[i] = 層 i で選んだ候補）
//  dp[i][b] = node_cost(i, b) + min_a (dp[i-1][a] + edge_cost(i-1, a, b))
// ----------------------------------------------------------------------
template <class NodeCost, class EdgeCost>
double layered_shortest(const vector<int>& K, NodeCost&& node_cost, EdgeCost&& edge_cost, vector<int>& choice) {
    const int L = (int)K.size();
    vector<vector<double>> dp(L);
    vector<vector<int>> par(L);
    dp[0].resize(K[0]); par[0].assign(K[0], -1);
    for (int a = 0; a < K[0]; a++) dp[0][a] = node_cost(0, a);
    for (int i = 1; i < L; i++) {
        dp[i].assign(K[i], INF); par[i].assign(K[i], -1);
        for (int b = 0; b < K[i]; b++) {
            const double nb = node_cost(i, b);
            for (int a = 0; a < K[i - 1]; a++) {
                if (dp[i - 1][a] >= INF) continue;
                const double v = dp[i - 1][a] + edge_cost(i - 1, a, b) + nb;
                if (v < dp[i][b]) { dp[i][b] = v; par[i][b] = a; }
            }
        }
    }
    int best = (int)(min_element(dp[L - 1].begin(), dp[L - 1].end()) - dp[L - 1].begin());
    const double res = dp[L - 1][best];
    choice.assign(L, -1);
    for (int i = L - 1; i >= 0; i--) { choice[i] = best; best = par[i][best]; }
    return res;
}

// #####################################################################
// #  ■ 問題ごとに書き換える部分（ここから）
// #  デモ（AHC028 を単純にしたもの）: N×N のキーボードの各マスに英大文字が 1 つ書いてある（同じ文字が何マスもある）。
// #    M 個の単語（5 文字）を好きな順に全部打つ。指は中央から始まり、マス c で 1 文字打つ費用は「直前のマスからの
// #    マンハッタン距離 + 1」。費用の合計を最小化する。
// #  2 段構え:
// #    ・単語の順番 … 焼きなましで決める（手 = 単語を少し離れた位置へ移す）
// #    ・各文字をどのマスで打つか … 順番を決めれば層状の最短路（P1）で最適に決まる。焼きなましは順番だけを動かし、
// #                                 打つマスはいつも最適に追従させる（「片方を焼き、もう片方を最適に追従させる」）
// #  差分計算（前後 DP）:
// #    前向き F[ℓ][k] = 文字 0..ℓ を打って文字 ℓ をその k 番目のマスで打ち終えた最小費用
// #    後ろ向き B[ℓ][k] = 文字 ℓ を k 番目のマスで打ち終えた後、残り ℓ+1.. を打つ最小費用
// #    単語の移動で変わる文字の範囲 [l, r] だけ F[l-1] から前向きに計算し直し、B[r+1] とつなげば新しい総費用
// #    （O((r−l+1)·K²)。全部やり直すと O(L·K²)）。採用しても F・B は有効範囲を縮めるだけで、必要になったら作り直す
// #  入力（任意）: N M / N 行の盤面 / M 個の単語。空ならランダム生成
// #####################################################################
constexpr bool   MAXIMIZE      = false;
constexpr double TIME_LIMIT_MS = 1900;
constexpr double TEMP_START    = -1;      // 開始温度（負なら自動推定）
constexpr double TEMP_END      = -1;
constexpr int    MAXL = 1000, MAXK = 40, WL = 5;   // 文字数の上限（AHC028 は 200 単語 × 5）, 1 文字のマス数の上限
int N, M, L, START;
vector<string> WORDS;
vector<int> CELLS[26];
inline int mdist(int a, int b) { return abs(a / N - b / N) + abs(a % N - b % N); }
constexpr bool USE_FB = true;   // false にすると差分を「変わった所から最後まで」計算し直す（比較用）

void read_input(XorShift64& rng) {
    vector<string> board;
    if (cin >> N >> M) { board.resize(N); for (auto& s : board) cin >> s; WORDS.resize(M); for (auto& w : WORDS) cin >> w; }
    else {
        N = 15; M = 120;
        board.assign(N, string(N, 'A'));
        for (auto& s : board) for (auto& ch : s) ch = (char)('A' + rng.next_int(26));
        for (int i = 0; i < M; i++) { string w; for (int k = 0; k < WL; k++) w += (char)('A' + rng.next_int(26)); WORDS.push_back(w); }
        cerr << "[info] no input: generated N=" << N << " M=" << M << "\n";
    }
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) CELLS[board[i][j] - 'A'].push_back(i * N + j);
    for (auto& w : WORDS) for (char ch : w) if (CELLS[ch - 'A'].empty() || (int)CELLS[ch - 'A'].size() > MAXK) { cerr << "[error] letter " << ch << " has " << CELLS[ch - 'A'].size() << " cells (need 1.." << MAXK << ")\n"; exit(1); }
    if (M * WL > MAXL) { cerr << "[error] M*5 > MAXL\n"; exit(1); }
    L = M * WL; START = (N / 2) * N + N / 2;
}

struct Move { uint8_t type = 0; int i = 0, j = 0; };
const char* MOVE_NAME[] = {"move", "swap"};

struct State {
    static constexpr bool APPLY_THEN_UNDO = false;
    double score = 0;
    array<int, MAXL / WL> order{};
    array<array<double, MAXK>, MAXL> F{}, B{};
    inline int letter(int l) const { return WORDS[order[l / WL]][l % WL] - 'A'; }

    // F は層 [0, f_ok) だけ、B は層 [b_ok, L) だけが正しい（遅延更新）。手を採用したら変わった区間で有効範囲を縮め、
    // 差分計算で必要になったところだけ作り直す。採用のたびに全部を作り直すと、採用率の高い序盤がとても遅くなる
    int f_ok = 0, b_ok = 0;
    static constexpr double INF_D = 1e18;
    void forward_range(int a, int b) {   // F[a..b]
        for (int l = a; l <= b; l++) {
            const auto& cur = CELLS[letter(l)];
            for (size_t j = 0; j < cur.size(); j++) {
                double best = INF_D;
                if (l == 0) best = mdist(START, cur[j]) + 1;
                else { const auto& pv = CELLS[letter(l - 1)]; for (size_t a2 = 0; a2 < pv.size(); a2++) best = min(best, F[l - 1][a2] + mdist(pv[a2], cur[j]) + 1); }
                F[l][j] = best;
            }
        }
    }
    void backward_range(int b, int a) {   // B[b..a]（b から a へ下がる）
        for (int l = b; l >= a; l--) {
            const auto& cur = CELLS[letter(l)];
            for (size_t j = 0; j < cur.size(); j++) {
                double best = 0;
                if (l + 1 < L) { best = INF_D; const auto& nx = CELLS[letter(l + 1)]; for (size_t k = 0; k < nx.size(); k++) best = min(best, mdist(cur[j], nx[k]) + 1 + B[l + 1][k]); }
                B[l][j] = best;
            }
        }
    }
    void ensure_F(int upto) { if (upto >= f_ok) { forward_range(f_ok, upto); f_ok = upto + 1; } }
    void ensure_B(int from) { if (from < b_ok) { backward_range(b_ok - 1, from); b_ok = from; } }
    void init(XorShift64&) { for (int i = 0; i < M; i++) order[i] = i; f_ok = 0; b_ok = L; }
    double full_score() const {   // DP を全部やり直す（検証用）
        static State t; t = *this; t.forward_range(0, L - 1);
        double s = INF_D; for (size_t k = 0; k < CELLS[letter(L - 1)].size(); k++) s = min(s, t.F[L - 1][k]);
        return s;
    }
    bool propose(XorShift64& rng, Move& m, double) const {
        m.type = rng.next_int(100) < 70 ? 0 : 1;
        m.i = rng.next_int(M);
        const int w = rng.range(1, 6);
        m.j = clamp(m.i + (rng.next_int(2) ? w : -w), 0, M - 1);
        return m.i != m.j;
    }
    // 手を指した後の単語の並びで、単語位置 p にある単語
    inline int word_after(const Move& m, int p) const {
        if (m.type == 1) return p == m.i ? order[m.j] : p == m.j ? order[m.i] : order[p];
        if (m.i < m.j) { if (p < m.i || p > m.j) return order[p]; return p == m.j ? order[m.i] : order[p + 1]; }
        if (p < m.j || p > m.i) return order[p];
        return p == m.j ? order[m.i] : order[p - 1];
    }
    double delta(const Move& m) {
        const int lo = min(m.i, m.j), hi = max(m.i, m.j);
        const int l = lo * WL, r = USE_FB ? hi * WL + WL - 1 : L - 1;   // 比較用: 前後 DP を使わないなら最後まで
        if (l > 0) ensure_F(l - 1);
        if (r + 1 < L) ensure_B(r + 1);
        static double T[2][MAXK];
        int cur_letter = -1, prv_letter = l ? letter(l - 1) : -1;
        for (int x = l; x <= r; x++) {
            const int p = x / WL;
            const int lt = WORDS[x <= hi * WL + WL - 1 ? word_after(m, p) : order[p]][x % WL] - 'A';
            const auto& cur = CELLS[lt];
            double* dst = T[x & 1];
            for (size_t b = 0; b < cur.size(); b++) {
                double best = INF_D;
                if (x == 0) best = mdist(START, cur[b]) + 1;
                else {
                    const auto& pv = CELLS[prv_letter];
                    const double* src = x == l ? F[l - 1].data() : T[(x - 1) & 1];
                    for (size_t a = 0; a < pv.size(); a++) best = min(best, src[a] + mdist(pv[a], cur[b]) + 1);
                }
                dst[b] = best;
            }
            prv_letter = lt; cur_letter = lt;
        }
        double total = INF_D;
        const auto& last = CELLS[cur_letter];
        if (r == L - 1) for (size_t a = 0; a < last.size(); a++) total = min(total, T[r & 1][a]);
        else {
            const auto& nx = CELLS[letter(r + 1)];
            for (size_t a = 0; a < last.size(); a++) for (size_t b = 0; b < nx.size(); b++) total = min(total, T[r & 1][a] + mdist(last[a], nx[b]) + 1 + B[r + 1][b]);
        }
        return total - score;
    }
    void apply(const Move& m) {
        if (m.type == 1) swap(order[m.i], order[m.j]);
        else if (m.i < m.j) rotate(order.begin() + m.i, order.begin() + m.i + 1, order.begin() + m.j + 1);
        else rotate(order.begin() + m.j, order.begin() + m.i, order.begin() + m.i + 1);
        const int lo = min(m.i, m.j), hi = max(m.i, m.j);
        f_ok = min(f_ok, lo * WL);              // 変わった区間より前の F、後ろの B はそのまま使える
        b_ok = max(b_ok, hi * WL + WL);
    }
};
// 層状の最短路で各文字を打つマスを復元して出力（マスの (行, 列) を 1 行ずつ）
void output(const State& s) {
    vector<int> K(L);
    for (int l = 0; l < L; l++) K[l] = (int)CELLS[s.letter(l)].size();
    vector<int> ch;
    double c = layered_shortest(K, [&](int l, int b) { return l == 0 ? mdist(START, CELLS[s.letter(0)][b]) + 1.0 : 0.0; },
                                [&](int l, int a, int b) { return mdist(CELLS[s.letter(l)][a], CELLS[s.letter(l + 1)][b]) + 1.0; }, ch);
    for (int l = 0; l < L; l++) { int cell = CELLS[s.letter(l)][ch[l]]; cout << cell / N << ' ' << cell % N << '\n'; }
    cerr << "[output] restored cost by layered_shortest=" << fixed << setprecision(0) << c << "\n";
}
// #####################################################################
// #  ■ 問題ごとに書き換える部分（ここまで）
// #####################################################################

// =====================================================================
//  フレームワーク共通部（通常は書き換えない）
// =====================================================================
inline double gain_of(double d) { return MAXIMIZE ? d : -d; }            // 改善量（正なら良くなる）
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
            s.score += d; st.acc[m.type]++; st.imp[m.type] += g > 0; return true;
        }
        s.undo(m); return false;
    } else {
        const double d = s.delta(m), g = gain_of(d);
        if (g >= 0 || g > temp * LOG_U[rng.next() & (LOG_SIZE - 1)]) {
            s.apply(m); s.score += d; st.acc[m.type]++; st.imp[m.type] += g > 0; return true;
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
    anneal(s, rng, TIME_LIMIT_MS, T0, T1, st);
    output(s);
    final_check(s, st);
}

