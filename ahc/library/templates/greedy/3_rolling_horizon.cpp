// =====================================================================
//  貪欲 3: ローリングホライズン（数手先まで読んで 1 手だけ確定）   [C++20 / 単一ファイル]
// ---------------------------------------------------------------------
//  貪欲の段階:
//    1 ノイズ付き貪欲 → 2 挿入貪欲 → 3 ローリングホライズン(これ)
//  毎ターン、今の状態から「深さ HORIZON・幅 width の小さなビームサーチ」で先を読み、
//  一番良かった手順の最初の 1 手だけを確定して進める。これを最後まで繰り返す。
//  width は 1 ターンの持ち時間（残り時間 ÷ 残りターン）に合わせて自動で増減する。
//  使いどころ: ターン制で、遠い将来は読めない（乱数・相手・情報が後から来る）が数手先は読める問題。
//              全体のビームサーチが評価関数の近視眼で負ける問題、オンライン（対話型）問題
//
//  書き換えるのは 1 と同じ部分（greedy_key は使わない。先読みの中ではスコアの増分 move_gain で比べる）
//  先読みの末端に「その先の見込み」（leaf_bonus）を足すと強くなる
//
//  cerr の見方:
//    [rh]      ターンごとの width の推移。width が 1 桁に落ちるなら HORIZON を浅くする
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
constexpr int HORIZON = 20;          // 何手先まで読むか
constexpr int MIN_W = 4, MAX_W = 2000;
inline double leaf_bonus(const State&) { return 0; }   // 先読みの末端の見込み（任意）

struct Node { State s; double acc; int first; };

// 今の状態から width 幅・HORIZON 手のビームで読み、最良の手順の最初の手の番号を返す
int lookahead(const State& root, const Move* rmv, int rm, int width) {
    static vector<Node> cur, nxt;
    cur.clear();
    for (int k = 0; k < rm; k++) {
        Node n{root, move_gain(root, rmv[k]), k};
        apply_move(n.s, rmv[k]);
        cur.push_back(n);
    }
    Move mv[MAX_BRANCH];
    for (int d = 1; d < HORIZON; d++) {
        nxt.clear();
        for (auto& n : cur) {
            const int m = enum_moves(n.s, mv);
            if (m == 0) { nxt.push_back(n); continue; }   // 終端はそのまま残す
            for (int k = 0; k < m; k++) {
                Node c{n.s, n.acc + move_gain(n.s, mv[k]), n.first};
                apply_move(c.s, mv[k]);
                nxt.push_back(c);
            }
        }
        if ((int)nxt.size() > width) {
            nth_element(nxt.begin(), nxt.begin() + width, nxt.end(), [](const Node& a, const Node& b) { return better(a.acc, b.acc); });
            nxt.resize(width);
        }
        swap(cur, nxt);
    }
    int bi = 0; double bv = MAXIMIZE ? -1e300 : 1e300;
    for (auto& n : cur) { double v = n.acc + leaf_bonus(n.s); if (better(v, bv)) { bv = v; bi = n.first; } }
    return bi;
}

vector<Move> rolling_horizon(double deadline) {
    static State s;
    init_state(s);
    vector<Move> path;
    Move mv[MAX_BRANCH];
    int width = 16, turn = 0;
    while (true) {
        const int m = enum_moves(s, mv);
        if (m == 0) break;
        const double t0 = timer.ms();
        const int k = lookahead(s, mv, m, width);
        apply_move(s, mv[k]);
        path.push_back(mv[k]);
        turn++;
        // 1 ターンの持ち時間に合わせて幅を調整（1 回に 1.5 倍まで）
        const double now = timer.ms(), used = now - t0;
        const double budget = (deadline - now) / max(1, MAX_TURN - turn);
        if (used < budget * 0.6) width = min(MAX_W, width * 3 / 2 + 1);
        else if (used > budget) width = max(MIN_W, width * 2 / 3);
        if (turn % max(1, MAX_TURN / 10) == 0)
            cerr << "[rh] turn=" << setw(4) << turn << " width=" << setw(5) << width << " time=" << (int)now << "ms\n";
    }
    return path;
}

int main() {
    XorShift64 rng(20261205);
    read_input(rng);
    auto path = rolling_horizon(TIME_LIMIT_MS);
    output(path);
    cerr << "[result] score=" << fixed << setprecision(1) << replay_score(path) << " time=" << (int)timer.ms() << "ms\n";
}
