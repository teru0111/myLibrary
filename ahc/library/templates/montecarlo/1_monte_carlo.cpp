// =====================================================================
//  モンテカルロ 1: 原始モンテカルロ（シナリオ平均で手を選ぶ）   [C++20 / 単一ファイル]
// ---------------------------------------------------------------------
//  モンテカルロの段階:
//    1 原始モンテカルロ(これ) → 2 逐次半減（Successive Halving: 見込みの無い手を早めに捨てる）
//  先の情報が分からない問題（後から来る入力が乱数で決まる、対話型）で、毎ターン:
//    候補の手それぞれについて「その手を指した後、未来を乱数で 1 通り作って（シナリオ）、
//    軽い方策 base_policy で最後まで進めた結果」を何本も平均し、平均が一番良い手を指す。
//  公平に比べるための約束（これを外すとノイズで手の良し悪しが逆転する）:
//    ・どの候補にも同じシナリオを使う（共通乱数）。シナリオ j の乱数は (ターン, j) だけで決める
//    ・ロールアウトの中の乱数もシナリオから作る（候補ごとに別の乱数を使わない）
//    ・時間の打ち切りは「全候補が同じ本数を終えた」ところでだけ行う（ラウンド単位）
//    ・SCENARIO_MAX = 0 なら base_policy をそのまま使う（= 比較の基準線）
//  使いどころ: AHC007（辺の採否）、オンラインの割り当て・詰め込み、確率的に入力が来るターン制の問題
//
//  書き換えるのは「問題ごとに書き換える部分」:
//    Item / State / sample_item(rng) / enum_actions / apply_action / base_policy / final_score / rollout /
//    judge（本番では標準入出力の対話に置き換える）
//
//  cerr の見方:
//    [mc]      ターンごとのシナリオ本数。数本しか回らないならロールアウトを軽く（base_policy を単純に）
//    [result]  base_policy だけの基準線 baseline= と比べて伸びているか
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
    inline uint64_t next() { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return x; }   // xorshift64 (13, 7, 17)
    inline uint32_t next_int(uint32_t n) { return (uint32_t)(((next() >> 32) * (uint64_t)n) >> 32); }  // [0, n)
    inline int range(int l, int r) { return l + (int)next_int((uint32_t)(r - l + 1)); }                // [l, r]
    inline double next_double() { return (next() >> 11) * (1.0 / 9007199254740992.0); }               // [0, 1)
    inline bool coin(double p) { return next_double() < p; }
};

// #####################################################################
// #  ■ 問題ごとに書き換える部分（ここから）
// #  デモ: オンライン複数ナップサック。T 個の品物が 1 個ずつ届き（大きさ・価値は届くまで分からない）、
// #        その場で K 個の袋（容量 CAPB）のどれかに入れるか捨てるかを決める。入れた価値の合計を最大化
// #        品物の分布（sample_item）は既知とする
// #####################################################################
constexpr bool   MAXIMIZE      = true;
constexpr double TIME_LIMIT_MS = 1900;
constexpr int T = 200, K = 4, CAPB = 100, MAX_ACT = K + 1;

struct Item { int size, value; };
Item sample_item(XorShift64& r) {
    int s = r.range(1, 30);
    return {s, (int)lround(s * (0.5 + 1.5 * r.next_double()))};
}
struct State {
    int turn = 0, total = 0;
    array<int, K> load{};
};
// 指せる手（袋 k に入れる = k、捨てる = K）
int enum_actions(const State& s, const Item& it, int* out) {
    int m = 0;
    for (int k = 0; k < K; k++) if (s.load[k] + it.size <= CAPB) out[m++] = k;
    out[m++] = K;
    return m;
}
inline void apply_action(State& s, const Item& it, int a) {
    if (a < K) { s.load[a] += it.size; s.total += it.value; }
    s.turn++;
}
// ロールアウト用の軽い方策: 効率が THETA 以上なら、入る袋のうち一番きつい袋に入れる（best fit）
constexpr double THETA = 1.4;
inline int base_policy(const State& s, const Item& it) {
    if (it.value < THETA * it.size) return K;
    int best = K, rem = INT_MAX;
    for (int k = 0; k < K; k++) { int r = CAPB - s.load[k] - it.size; if (r >= 0 && r < rem) { rem = r; best = k; } }
    return best;
}
inline double final_score(const State& s) { return s.total; }
// ロールアウト: s（手を指した直後）から、シナリオの乱数 r で未来を作りながら base_policy で最後まで進めた最終スコア。
//   「未来が全部分かった前提での最適化」（後知恵最適化。例: AHC007 なら残りの辺での最小全域木）に
//   置き換えると強いことが多い。乱数は必ず r だけを使う（候補間で同じ未来にするため）
double rollout(State s, XorShift64 r) {
    while (s.turn < T) {
        const Item it = sample_item(r);
        apply_action(s, it, base_policy(s, it));
    }
    return final_score(s);
}
// #####################################################################
// #  ■ 問題ごとに書き換える部分（ここまで）
// #####################################################################

// =====================================================================
//  フレームワーク（通常は書き換えない）
// =====================================================================
inline bool better(double a, double b) { return MAXIMIZE ? a > b : a < b; }

// シナリオ j の乱数（ターンと j だけで決まる = どの候補にも同じ未来）
inline XorShift64 scenario_rng(int turn, int j) { return XorShift64(((uint64_t)turn << 32) ^ (uint64_t)(j + 1) * 0x9E3779B97F4A7C15ULL); }

constexpr int SCENARIO_MAX = 1 << 30;   // 1 手あたりのシナリオ本数の上限（0 なら base_policy をそのまま使う）

int choose_mc(const State& s, const Item& it, double budget_ms, long long& scen) {
    int act[MAX_ACT];
    const int m = enum_actions(s, it, act);
    if (m == 1 || SCENARIO_MAX == 0) return SCENARIO_MAX == 0 ? base_policy(s, it) : act[0];
    double sum[MAX_ACT] = {};
    State after[MAX_ACT];
    for (int c = 0; c < m; c++) { after[c] = s; apply_action(after[c], it, act[c]); }
    const double end = timer.ms() + budget_ms;
    int j = 0;
    do {   // 1 ラウンド = 全候補をシナリオ j で 1 回ずつ
        const XorShift64 r = scenario_rng(s.turn, j);
        for (int c = 0; c < m; c++) sum[c] += rollout(after[c], r);
        j++;
    } while (j < SCENARIO_MAX && timer.ms() < end);
    scen += j;
    int bc = 0;
    for (int c = 1; c < m; c++) if (better(sum[c], sum[bc])) bc = c;
    return act[bc];
}

// ------------------------------ 模擬ジャッジ（本番は対話に置き換える） ------------------------------
int main(int argc, char** argv) {
    uint64_t seed = argc >= 2 ? strtoull(argv[1], nullptr, 10) : 1;
    XorShift64 hidden(seed);                    // ジャッジだけが知る品物の列
    vector<Item> items(T);
    for (auto& it : items) it = sample_item(hidden);

    State base;                                 // 比較用: base_policy だけ
    for (auto& it : items) apply_action(base, it, base_policy(base, it));

    State s;
    long long scen = 0;
    for (int t = 0; t < T; t++) {
        const Item it = items[t];               // このターンに初めて分かる
        const double budget = (TIME_LIMIT_MS - timer.ms()) / (T - t);
        const int a = choose_mc(s, it, budget, scen);
        cout << a << "\n";
        apply_action(s, it, a);
        if ((t + 1) % (T / 5) == 0)
            cerr << "[mc] turn=" << setw(4) << t + 1 << " total=" << s.total << " scenarios/turn=" << scen / (t + 1) << " time=" << (int)timer.ms() << "ms\n";
    }
    cerr << "[result] score=" << final_score(s) << " baseline=" << final_score(base) << " time=" << (int)timer.ms() << "ms\n";
}
