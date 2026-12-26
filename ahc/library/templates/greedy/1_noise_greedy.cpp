// =====================================================================
//  貪欲 1: ノイズ付き貪欲の多回実行                  [C++20 / 単一ファイル]
// ---------------------------------------------------------------------
//  貪欲の段階:
//    1 ノイズ付き貪欲(これ) → 2 挿入貪欲（ルート・並びを作る問題）→ 3 ローリングホライズン（数手先読み）
//  毎手「greedy_key が最大の手」を選ぶ貪欲を、選択基準に乱数のノイズを掛けて時間いっぱい繰り返し、
//  一番良かった 1 本を出す。1 本目はノイズなし（素の貪欲 = 基準線）。
//  使いどころ: 最初の提出。焼きなまし・ビームの初期解。貪欲の基準（greedy_key）を詰める実験台
//  ポイント: 手を選ぶ基準 greedy_key と、実際のスコアの増分 move_gain は別物でよい
//            （先読み・形の良さ・残りの余裕などを greedy_key に足す）
//
//  書き換えるのは「問題ごとに書き換える部分」:
//    Move / State / init_state / enum_moves / move_gain / greedy_key / apply_move / read_input / output / replay_score
//
//  cerr の見方:
//    [greedy]  ノイズなしの 1 本目のスコアと、更新したときのノイズの強さ。
//              更新が強いノイズの回にばかり出るなら NOISE_MAX を上げる、全く出ないなら greedy_key を見直す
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
// #  デモ: 再生する畑の収穫（ビームサーチのデモと同じ問題）。
// #        20×20 の畑でロボットが MAX_TURN 手、上下左右に 1 マスずつ動く。マス c の作物は 1 手ごとに
// #        RATE[c] ずつ育ち（上限 CAPV[c]）、踏んだ時点の量を収穫して 0 に戻る。収穫の合計を最大化
// #        入力（任意）: 400 個の RATE、400 個の CAPV。空ならランダム生成
// #####################################################################
constexpr bool   MAXIMIZE      = true;
constexpr double TIME_LIMIT_MS = 1900;
constexpr int    MAX_TURN      = 300;
constexpr int    MAX_BRANCH    = 4;

constexpr int GN = 20, CELLS = GN * GN;
int RATE[CELLS], CAPV[CELLS], NB[CELLS][4], START;

struct Move { uint16_t from, to; };
struct State {
    int pos, turn;
    array<int16_t, CELLS> last;
};

void read_input(XorShift64& rng) {
    int r0;
    if (cin >> r0) {
        RATE[0] = r0;
        for (int c = 1; c < CELLS; c++) cin >> RATE[c];
        for (int c = 0; c < CELLS; c++) cin >> CAPV[c];
    } else {
        int hx[4], hy[4];
        for (int k = 0; k < 4; k++) hx[k] = rng.next_int(GN), hy[k] = rng.next_int(GN);
        for (int c = 0; c < CELLS; c++) {
            int x = c / GN, y = c % GN, best = 99;
            for (int k = 0; k < 4; k++) best = min(best, abs(x - hx[k]) + abs(y - hy[k]));
            RATE[c] = max(0, 4 - best / 3 - (int)rng.next_int(2));
            CAPV[c] = RATE[c] * rng.range(5, 30);
        }
        cerr << "[info] no input: generated field\n";
    }
    const int DX[4] = {-1, 1, 0, 0}, DY[4] = {0, 0, -1, 1};
    for (int c = 0; c < CELLS; c++) for (int d = 0; d < 4; d++) {
        int x = c / GN + DX[d], y = c % GN + DY[d];
        NB[c][d] = (x < 0 || x >= GN || y < 0 || y >= GN) ? -1 : x * GN + y;
    }
    START = (GN / 2) * GN + GN / 2;
}
inline int crop(const State& s, int c, int t) { return min(CAPV[c], RATE[c] * (t - s.last[c])); }

void init_state(State& s) { s.pos = START; s.turn = 0; s.last.fill(0); }
int enum_moves(const State& s, Move* out) {
    if (s.turn >= MAX_TURN) return 0;
    int m = 0;
    for (int d = 0; d < 4; d++) if (NB[s.pos][d] >= 0) out[m++] = {(uint16_t)s.pos, (uint16_t)NB[s.pos][d]};
    return m;
}
// その手でのスコアの増分（状態は変えない）
inline double move_gain(const State& s, const Move& m) { return crop(s, m.to, s.turn + 1); }
// 貪欲が手を選ぶ基準（大きいほど選ばれる）。スコアの増分そのものでなくてよい:
//   ここでは「今の収穫 + LOOK × 行き先の隣で次の手に取れる最大の収穫」（行き止まりに入りにくくする）
constexpr double LOOK = 0.5;
inline double greedy_key(const State& s, const Move& m) {
    double nxt = 0;
    for (int d = 0; d < 4; d++) {
        int c = NB[m.to][d];
        if (c >= 0) nxt = max(nxt, (double)min(CAPV[c], RATE[c] * (s.turn + 2 - s.last[c])));
    }
    return move_gain(s, m) + LOOK * nxt;
}
inline void apply_move(State& s, const Move& m) { s.turn++; s.last[m.to] = (int16_t)s.turn; s.pos = m.to; }

double replay_score(const vector<Move>& path) {
    State s; init_state(s);
    double sc = 0;
    for (auto& m : path) {
        if (m.from != s.pos || find(NB[s.pos], NB[s.pos] + 4, (int)m.to) == NB[s.pos] + 4) return -1e18;
        sc += crop(s, m.to, s.turn + 1);
        apply_move(s, m);
    }
    return sc;
}
void output(const vector<Move>& path) {
    string out;
    for (auto& m : path) out += m.to == m.from - GN ? 'U' : m.to == m.from + GN ? 'D' : m.to == m.from - 1 ? 'L' : 'R';
    cout << out << "\n";
}
// #####################################################################
// #  ■ 問題ごとに書き換える部分（ここまで）
// #####################################################################

// =====================================================================
//  フレームワーク（通常は書き換えない）
// =====================================================================
inline bool better(double a, double b) { return MAXIMIZE ? a > b : a < b; }
constexpr double NOISE_MAX = 0.3;   // greedy_key に掛ける (1 + ε), ε ~ U(-noise, noise), noise ~ U(0, NOISE_MAX)
                                     // greedy_key が負の値も取るなら、加法のノイズ（key + scale·ε）に変える

// 1 本ぶん貪欲に手を進める。戻り値: スコア
double greedy_run(double noise, XorShift64& rng, vector<Move>& path) {
    static State s;
    init_state(s);
    path.clear();
    double score = 0;
    Move mv[MAX_BRANCH];
    while (true) {
        const int m = enum_moves(s, mv);
        if (m == 0) break;
        int bi = 0; double bk = -1e300;
        for (int k = 0; k < m; k++) {
            double key = greedy_key(s, mv[k]);
            if (!MAXIMIZE) key = -key;
            if (noise > 0) key *= 1 + noise * (2 * rng.next_double() - 1);
            if (key > bk) { bk = key; bi = k; }
        }
        score += move_gain(s, mv[bi]);
        apply_move(s, mv[bi]);
        path.push_back(mv[bi]);
    }
    return score;
}

vector<Move> noise_greedy(XorShift64& rng, double deadline) {
    vector<Move> best, path;
    double bs = greedy_run(0.0, rng, best);
    cerr << fixed << setprecision(1) << "[greedy] plain=" << bs << "\n";
    long long runs = 1, ups = 0;
    while (timer.ms() < deadline) {
        const double noise = NOISE_MAX * rng.next_double();
        const double sc = greedy_run(noise, rng, path);
        runs++;
        if (better(sc, bs)) {
            bs = sc; best = path; ups++;
            cerr << "[greedy] run=" << setw(6) << runs << " noise=" << setprecision(3) << noise << " score=" << setprecision(1) << sc
                 << " time=" << (int)timer.ms() << "ms\n";
        }
    }
    cerr << "[greedy] runs=" << runs << " updates=" << ups << " best=" << bs << "\n";
    return best;
}

int main() {
    XorShift64 rng(20261205);
    read_input(rng);
    auto path = noise_greedy(rng, TIME_LIMIT_MS);
    output(path);
    cerr << "[result] score=" << fixed << setprecision(1) << replay_score(path) << " time=" << (int)timer.ms() << "ms\n";
}
