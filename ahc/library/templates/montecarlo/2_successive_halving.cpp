// =====================================================================
//  モンテカルロ 2: 逐次半減（Successive Halving）     [C++20 / 単一ファイル]
// ---------------------------------------------------------------------
//  モンテカルロの段階:
//    1 原始モンテカルロ → 2 逐次半減(これ)
//  1 は全候補に同じ本数のシナリオを配るが、明らかに悪い手にも同じだけ時間を使ってしまう。
//  ここでは持ち時間を ⌈log2(候補数)⌉ ラウンドに等分し、各ラウンドで生き残り全員に同じシナリオを配ってから
//  平均の悪い半分を捨てる。生き残りが減るほど 1 候補あたりの本数が増え、良い手どうしの僅差の比較に時間が回る。
//  候補が多い（目安 5 個以上）問題で 1 より効く。候補が 2〜3 個なら 1 と大差ない
//  公平に比べるための約束は 1 と同じ（共通乱数・シナリオはターンと番号で決める・ラウンド単位で打ち切る）。
//  捨てる判断も「生き残り全員が同じシナリオを終えた」時点でだけ行う。
//
//  書き換えるのは 1 と同じ部分
//
//  cerr の見方:
//    [mc]      1 手あたりの平均シナリオ本数（ラウンドをまたいだ通し番号の数）
//    [sh]      最後に 1 候補まで絞れた割合（100% が普通）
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

constexpr int N0 = 4;   // 1 ラウンドで各候補に配るシナリオ本数の最小値

long long sh_decided = 0, sh_turns = 0;
// 持ち時間を ⌈log2(候補数)⌉ ラウンドに等分し、各ラウンドは時間が来るまで生き残り全員に同じシナリオを配る
int choose_sh(const State& s, const Item& it, double budget_ms, long long& scen) {
    int act[MAX_ACT];
    const int m = enum_actions(s, it, act);
    if (m == 1) return act[0];
    double sum[MAX_ACT] = {};
    State after[MAX_ACT];
    vector<int> alive(m);
    for (int c = 0; c < m; c++) { after[c] = s; apply_action(after[c], it, act[c]); alive[c] = c; }
    const double begin = timer.ms();
    const int rounds = (int)ceil(log2((double)m));
    int j = 0;
    sh_turns++;
    for (int r = 0; r < rounds && alive.size() > 1; r++) {
        const double round_end = begin + budget_ms * (r + 1) / rounds;
        const int j0 = j;
        do {   // シナリオ j を生き残り全員に（ラウンドの区切りでだけ時間を見る）
            const XorShift64 rr = scenario_rng(s.turn, j);
            for (int c : alive) sum[c] += rollout(after[c], rr);
            j++;
        } while (j - j0 < N0 || timer.ms() < round_end);
        // 平均の悪い半分を捨てる（生き残りは全員 j 本を終えているので合計で比べてよい）
        sort(alive.begin(), alive.end(), [&](int a, int b) { return better(sum[a], sum[b]); });
        alive.resize((alive.size() + 1) / 2);
    }
    scen += j;
    if (alive.size() == 1) sh_decided++;
    return act[alive[0]];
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
        const int a = choose_sh(s, it, budget, scen);
        cout << a << "\n";
        apply_action(s, it, a);
        if ((t + 1) % (T / 5) == 0)
            cerr << "[mc] turn=" << setw(4) << t + 1 << " total=" << s.total << " scenarios/turn=" << scen / (t + 1) << " time=" << (int)timer.ms() << "ms\n";
    }
    cerr << "[sh] decided=" << fixed << setprecision(1) << 100.0 * sh_decided / max(1LL, sh_turns) << "%\n";
    cerr << "[result] score=" << final_score(s) << " baseline=" << final_score(base) << " time=" << (int)timer.ms() << "ms\n";
}
