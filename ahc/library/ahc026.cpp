// =====================================================================
//  ベンチマーク #8: AHC026 "Stack of Boxes"            [C++20 / 単一ファイル]
//  templates/beam/1_beam_search.cpp の汎用部を無改変で貼り付け、問題固有部と main を書いたもの。
//  入力が空なら問題文の生成手順で作ったケースで動く（引数 1 = seed）
//
//  方針（詳しくは notes/10_AHC026.md）
//    ・1 手 = 「次に取り出す箱 v を掘り出す計画」1 つ。手数ではなく掘り出した回数で状態を揃える
//    ・計画の候補 22 個: v の上を一括で山 d へ (10) / 収まる塊を剥がしてから一括 (10) /
//      v の山を丸ごと整列し直す (2)。整列は「頂上から下へ小さくなる塊を別々の山へ退避 →
//      退避した箱のうち頂上にある最大の箱から 1 個ずつ戻す」（併合で上ほど小さい山になる）
//    ・評価 = 使った体力 + 4 × Σ_山 (悪い箱 + 悪い区間)。悪い箱 = 下に自分より小さい箱がある箱
//  検証（seed 5000〜5099）: 平均 9352.7 点/ケース（150 ケース換算 1,402,910）、全ケース完了、最大 1859ms
//    本番順位表: 37 位 1,399,810 / 41 位 1,399,432 / 67 位 1,396,055 / 82 位 1,394,313 → 37 位より上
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
// #  問題固有部: AHC026 "Stack of Boxes"
// #  1 手 = 「次に取り出す箱 v を掘り出す計画」1 つ（中で何回か移動する）。手の後、取り出せる箱は自動で取り出す。
// #    → どの状態も「掘り出した回数」で揃うので、大きく動かす手と小さく動かす手を公平に比べられる
// #       （1 回の移動を 1 手にすると、小分けに動かす状態ばかり残ってしまう）
// #  計画 (peel, gd):
// #    peel = 1 … v の上を上から見て、昇順の塊（上ほど小さい）を「その塊の最大より最小値が大きい山」の
// #               うち最小値が一番小さい山へ 1 塊ずつ移す（ぴったり収める）。収まる山が無くなったら残りを一括で
// #    peel = 0 … 剥がさずに一括で
// #    gd   = 一括の行き先（0..9 の山、AUTO = 最小値が一番大きい山 = 当分掘らない山）
// #  評価 = 使った体力 + W × Σ_山 (悪い箱の数 + 悪い箱の連続区間の数)
// #    悪い箱 = 自分より下に自分より小さい箱がある箱（いずれ必ず動かす）。小さいほど良い
// #####################################################################
constexpr bool   MAXIMIZE      = false;
constexpr double TIME_LIMIT_MS = 1850;
constexpr int    NM = 10, NB = 200, HMAX = NB;
constexpr int    MAX_TURN      = NB;     // 1 手で 1 個以上取り出すので高々 200 手
constexpr int    MAX_BRANCH    = 2 * (NM + 1) + 2;
constexpr int    BEAM_WIDTH    = 6000;
constexpr int    BEAM_CAP      = 16000;
constexpr double W_H           = 4.0;    // 悪い箱 1 個の将来コストの見積り（外へ出す + 戻す ≈ 3〜4）
constexpr uint8_t AUTO = 255;

uint64_t ZB[NB][NM][HMAX];
uint8_t INIT[NM][HMAX]; int INIT_H[NM];

struct Move { uint8_t v0, peel, gd; };
struct State {
    double eval;
    uint64_t hash;
    int next, ops, energy;
    array<uint8_t, NM> h, mn;
    array<int16_t, NM> H;
    array<bool, NM> topbad;
    uint8_t st[NM][HMAX];      // 高さ h 以上は 0xFF
    array<uint8_t, NB> wt, wi; // 箱の山・位置（取り出した箱は最後の位置のまま。ハッシュ用）
};

inline void stack_stats(State& s, int t) {
    uint8_t cur = 255; int B = 0, R = 0; bool prev = false;
    for (int i = 0; i < s.h[t]; i++) {
        uint8_t b = s.st[t][i];
        bool bad = b > cur;
        if (bad) { B++; if (!prev) R++; }
        prev = bad; cur = min(cur, b);
    }
    s.H[t] = (int16_t)(B + R); s.mn[t] = cur; s.topbad[t] = prev;
}
inline int total_H(const State& s) { int x = 0; for (int t = 0; t < NM; t++) x += s.H[t]; return x; }
inline int min_of(const State& s, int t) { return s.h[t] ? s.mn[t] : 1000; }   // 空の山は ∞

// 山 src の位置 q から上を山 d へ（1 回の移動）。log があれば出力用に (箱番号, 行き先) を積む
inline void prim_move(State& s, int src, int q, int d, vector<pair<int, int>>* log) {
    const int k = s.h[src] - q;
    if (log) log->push_back({s.st[src][q] + 1, d + 1});
    for (int i = 0; i < k; i++) {
        uint8_t b = s.st[src][q + i];
        const int pos = s.h[d]++;
        s.hash ^= ZB[b][src][q + i] ^ ZB[b][d][pos];
        s.st[d][pos] = b; s.st[src][q + i] = 0xFF; s.wt[b] = (uint8_t)d; s.wi[b] = (uint8_t)pos;
    }
    s.h[src] = (uint8_t)q;
    s.energy += k + 1; s.ops++;
    stack_stats(s, src); stack_stats(s, d);
}
inline void carry_out(State& s, vector<pair<int, int>>* log) {
    unsigned touched = 0;
    while (s.next < NB) {
        int b = s.next, t = s.wt[b];
        if (s.wi[b] != s.h[t] - 1) break;
        if (log) log->push_back({b + 1, 0});
        s.st[t][--s.h[t]] = 0xFF; s.next++; s.ops++; touched |= 1u << t;
    }
    for (int t = 0; t < NM; t++) if (touched >> t & 1) stack_stats(s, t);
}
// 山 src の頂上から「上ほど小さい塊」を 1 つ外へ出す。fit = true なら収まる山（塊の最大 < 山の最小）のうち
// 最小値が一番小さい山へ、収まらなければ（または fit = false なら）最小値が一番大きい山へ
inline void retreat_run(State& s, int src, int floor_pos, bool fit, vector<pair<int, int>>* log) {
    const int top = s.h[src] - 1;
    int r = top;
    while (r - 1 >= floor_pos && s.st[src][r - 1] > s.st[src][r]) r--;
    int dest = -1;
    if (fit) {
        int bm = 1 << 30;
        for (int d = 0; d < NM; d++) if (d != src) { int mnd = min_of(s, d); if (mnd > s.st[src][r] && mnd < bm) { bm = mnd; dest = d; } }
    }
    if (dest < 0) { int bm = -1; for (int d = 0; d < NM; d++) if (d != src) { int mnd = min_of(s, d); if (mnd > bm) { bm = mnd; dest = d; } } }
    prim_move(s, src, r, dest, log);
}
// 計画を実行する
//   type 0: v の上を一括で gd へ / type 1: 収まる塊を剥がしてから残りを一括で gd へ
//   type 2: v のある山を丸ごと整列し直す（上から塊ごとに外へ出し、取り出せる箱は取り出しながら空にする →
//           他の山の頂上にある「悪い箱」のうち一番大きいものから順に戻して、上ほど小さい山を作り直す）
void run_plan(State& s, const Move& m, vector<pair<int, int>>* log) {
    const int v = m.v0, src = s.wt[v], p = s.wi[v];
    if (m.peel == 2) {
        // 退避: 頂上から「下へ行くほど小さい」塊を 1 つずつ別の山へ（塊の頂上がその塊の最大）
        static bool ret[NB];
        static int retl[NB]; int nret = 0;
        while (s.h[src] > 0) {
            const int top = s.h[src] - 1;
            if (s.next < NB && s.st[src][top] == s.next) { carry_out(s, log); continue; }
            int r = top;
            while (r - 1 >= 0 && s.st[src][r - 1] < s.st[src][r] && s.st[src][r - 1] != s.next) r--;
            if (s.st[src][r] == s.next) r++;   // 次に取り出す箱は動かさず頂上に出す
            const int bmin = s.st[src][r];
            // 行き先: 頂上が退避した箱でない山、または退避した頂上 < 塊の最小（戻すとき大きい順に取れる）
            //   variant 0: その中で最小値が一番大きい山 / variant 1: 最小値が塊の最大より大きい山があればぴったりの山
            int dest = -1, bm = -1;
            if (m.gd == 1) {   // 塊の最大（頂上）より最小値が大きい山のうち、最小値が一番小さい山（ぴったり）
                int bf = 1 << 30;
                for (int d = 0; d < NM; d++) if (d != src) {
                    bool ok = s.h[d] == 0 || !ret[s.st[d][s.h[d] - 1]] || s.st[d][s.h[d] - 1] < bmin;
                    if (ok && min_of(s, d) > s.st[src][top] && min_of(s, d) < bf) { bf = min_of(s, d); dest = d; }
                }
            }
            if (dest < 0) for (int d = 0; d < NM; d++) if (d != src) {
                bool ok = s.h[d] == 0 || !ret[s.st[d][s.h[d] - 1]] || s.st[d][s.h[d] - 1] < bmin;
                if (ok && min_of(s, d) > bm) { bm = min_of(s, d); dest = d; }
            }
            if (dest < 0) { for (int d = 0; d < NM; d++) if (d != src && min_of(s, d) > bm) { bm = min_of(s, d); dest = d; } }
            for (int i = r; i <= top; i++) { ret[s.st[src][i]] = true; retl[nret++] = s.st[src][i]; }
            prim_move(s, src, r, dest, log);
            carry_out(s, log);
        }
        // 戻す: 退避した箱が頂上にある山のうち、一番大きい箱から 1 個ずつ元の山へ（上ほど小さい山になる）
        while (true) {
            carry_out(s, log);
            int bt = -1, bb = -1;
            for (int t = 0; t < NM; t++) if (t != src && s.h[t] > 0) {
                int b = s.st[t][s.h[t] - 1];
                if (ret[b] && b > bb && b < min_of(s, src)) { bb = b; bt = t; }
            }
            if (bt < 0) break;
            prim_move(s, bt, s.h[bt] - 1, src, log);
        }
        for (int i = 0; i < nret; i++) ret[retl[i]] = false;
        return;
    }
    while (s.h[src] - 1 > p) {
        if (m.peel) {
            const int top = s.h[src] - 1;
            int r = top;
            while (r - 1 > p && s.st[src][r - 1] > s.st[src][r]) r--;
            const int need = s.st[src][r];
            int bd = -1, bm = 1 << 30;
            for (int d = 0; d < NM; d++) if (d != src) { int mnd = min_of(s, d); if (mnd > need && mnd < bm) { bm = mnd; bd = d; } }
            if (bd >= 0) { prim_move(s, src, r, bd, log); continue; }
        }
        int dest = m.gd;
        if (dest == AUTO || dest == src) {
            int bm = -1;
            for (int d = 0; d < NM; d++) if (d != src) { int mnd = min_of(s, d); if (mnd > bm) { bm = mnd; dest = d; } }
        }
        prim_move(s, src, p + 1, dest, log);
        break;
    }
    carry_out(s, log);
}

uint64_t full_hash(const State& s) { uint64_t h = 0; for (int b = 0; b < NB; b++) h ^= ZB[b][s.wt[b]][s.wi[b]]; return h; }
double full_eval(const State& s) {
    State t = s;
    for (int k = 0; k < NM; k++) stack_stats(t, k);
    return s.energy + W_H * total_H(t);
}
void init_state(State& s) {
    memset(s.st, 0xFF, sizeof(s.st));
    for (int t = 0; t < NM; t++) {
        s.h[t] = (uint8_t)INIT_H[t];
        for (int i = 0; i < INIT_H[t]; i++) { uint8_t b = INIT[t][i]; s.st[t][i] = b; s.wt[b] = (uint8_t)t; s.wi[b] = (uint8_t)i; }
        stack_stats(s, t);
    }
    s.next = 0; s.ops = 0; s.energy = 0;
    s.hash = full_hash(s);
    carry_out(s, nullptr);
    s.eval = full_eval(s);
}
int enum_moves(const State& s, Move* out) {
    if (s.next >= NB) return 0;
    const int src = s.wt[s.next];
    int m = 0;
    for (uint8_t peel = 0; peel < 2; peel++) {
        out[m++] = {(uint8_t)s.next, peel, AUTO};
        for (int d = 0; d < NM; d++) if (d != src) out[m++] = {(uint8_t)s.next, peel, (uint8_t)d};
    }
    out[m++] = {(uint8_t)s.next, 2, 0};
    out[m++] = {(uint8_t)s.next, 2, 1};
    return m;
}
// 計画は状態を大きく変えるので、差分は作業用の写しで実行して求める（ハッシュも同時に求めて控える）
struct PlanCache { const State* s = nullptr; uint64_t parent_hash = 0; Move m{}; double delta = 0; uint64_t hash = 0; } PC;
inline void simulate(const State& s, const Move& m) {
    if (PC.s == &s && PC.parent_hash == s.hash && PC.m.v0 == m.v0 && PC.m.peel == m.peel && PC.m.gd == m.gd) return;
    static State w;
    w = s;
    run_plan(w, m, nullptr);
    PC = {&s, s.hash, m, (w.energy + W_H * total_H(w)) - (s.energy + W_H * total_H(s)), w.hash};
}
inline double move_delta(const State& s, const Move& m) { simulate(s, m); return PC.delta; }
inline uint64_t move_hash(const State& s, const Move& m) { simulate(s, m); return PC.hash; }
inline void apply_move(State& s, const Move& m) { run_plan(s, m, nullptr); }
int TURNS_EST = MAX_TURN;   // 試走で測った手数
inline int turns_left_hint(int turn) { return max(5, TURNS_EST - turn); }

// =====================================================================
//  フレームワーク共通部（通常は書き換えない）
// =====================================================================
inline bool better(double a, double b) { return MAXIMIZE ? a > b : a < b; }
constexpr double WORST = MAXIMIZE ? -1e300 : 1e300;

// 候補。状態はコピーせず「親・手・評価・ハッシュ」だけを持つ（選ばれた候補だけを実体化する）
struct Cand { double score; uint64_t hash; int32_t parent; Move mv; };

// ハッシュによる重複除去: 開番地法 + 世代番号（毎ターンのクリアが要らない）。O(候補数)
struct Dedup {
    vector<uint64_t> key; vector<uint32_t> gen; vector<int32_t> at;
    uint32_t g = 0; size_t mask = 0;
    void init(size_t n) {
        size_t sz = 1; while (sz < n * 2) sz <<= 1;
        key.assign(sz, 0); gen.assign(sz, 0); at.assign(sz, 0); mask = sz - 1; g = 0;
    }
    // 同じハッシュは良い方だけ残して前に詰め、残った個数を返す
    int compact(Cand* c, int n) {
        ++g; int m = 0;
        for (int i = 0; i < n; i++) {
            size_t s = (c[i].hash * 0x9E3779B97F4A7C15ULL) >> 20 & mask;
            while (gen[s] == g && key[s] != c[i].hash) s = (s + 1) & mask;
            if (gen[s] != g) { gen[s] = g; key[s] = c[i].hash; at[s] = m; c[m++] = c[i]; }
            else if (better(c[i].score, c[at[s]].score)) c[at[s]] = c[i];
        }
        return m;
    }
};
// 上位 w 個を前に集める（全ソートしない）
inline int select_top(Cand* c, int n, int w) {
    if (n <= w) return n;
    nth_element(c, c + w, c + n, [](const Cand& a, const Cand& b) { return better(a.score, b.score); });
    return w;
}

// ★ハッシュと差分の自動検証（main の最初に呼ぶ）
//   ランダムに手を進めながら、move_hash / move_delta の予測と、実際に apply した結果
//   (full_hash / full_eval) を突き合わせる。enum_moves が MAX_BRANCH を超えないかも調べる。
//   check_undo = true なら undo_move で完全に戻るか（hash・評価・バイト列）も調べる
template <bool check_undo, class S = State>   // S は State のまま（undo_move が無い問題でもコンパイルが通るよう型引数にしている）
void verify_state(XorShift64& rng, int walks = 20) {
    static S s, t;
    Move mv[MAX_BRANCH + 64];
    int bad_hash = 0, bad_eval = 0, bad_branch = 0, bad_undo = 0, steps = 0;
    for (int w = 0; w < walks; w++) {
        init_state(s);
        for (int turn = 0; turn < MAX_TURN; turn++) {
            int m = enum_moves(s, mv);
            if (m > MAX_BRANCH) { bad_branch++; m = MAX_BRANCH; }
            if (m == 0) break;
            const Move& mo = mv[rng.next_int(m)];
            const uint64_t ph = move_hash(s, mo);
            const double pd = move_delta(s, mo), e0 = full_eval(s);
            t = s;
            apply_move(t, mo);
            t.eval = s.eval + pd;
            steps++;
            if (ph != t.hash || t.hash != full_hash(t)) bad_hash++;
            const double e1 = full_eval(t);
            if (!isnan(e0) && fabs((e1 - e0) - pd) > 1e-6 * max(1.0, fabs(e1))) bad_eval++;
            if constexpr (check_undo) {
                S u = t;
                undo_move(u, mo);
                u.eval = s.eval;
                if (memcmp(&u, &s, sizeof(State)) != 0) bad_undo++;
            }
            s = t;
        }
    }
    if (bad_hash || bad_eval || bad_branch || bad_undo)
        cerr << "[verify] ★NG hash=" << bad_hash << " eval=" << bad_eval << " branch>MAX=" << bad_branch
             << (check_undo ? " undo=" + to_string(bad_undo) : string()) << " / " << steps << " 手\n";
    else
        cerr << "[verify] OK (" << steps << " 手で hash" << (isnan(full_eval(s)) ? "" : "・評価") << (check_undo ? "・undo" : "") << " を照合)\n";
}

// 適応ビーム幅: 1 ノードあたりの所要時間から、残りターンで時間を使い切る幅を求める
//   BEAM_WIDTH を基準に [BEAM_WIDTH/4, BEAM_WIDTH*2]（かつ BEAM_CAP 以下）、1 ターンで最大 2 倍まで動かす
constexpr bool ADAPTIVE_WIDTH = true;
inline int next_width(int width, double turn_ms, int processed, double now, double deadline, int turns_left) {
    if (now >= deadline) return 1;
    if (!ADAPTIVE_WIDTH || turns_left <= 0) return width;
    const double per = turn_ms / max(1, processed);
    const double budget = (deadline - now) / turns_left;
    int nw = (int)min(1e9, budget / max(per, 1e-9));
    nw = clamp(nw, width / 2, width * 2);
    return clamp(nw, max(1, BEAM_WIDTH / 4), min(BEAM_CAP, BEAM_WIDTH * 2));
}

// ------------------------------ ビームサーチ本体 ------------------------------
struct Hist { int32_t parent; Move mv; };

vector<Move> beam_search(double deadline) {
    static State beam[2][BEAM_CAP];
    static Cand cand[BEAM_CAP * MAX_BRANCH];
    static Dedup dd;
    dd.init(BEAM_CAP * MAX_BRANCH);
    vector<vector<Hist>> hist(1, vector<Hist>(1, Hist{-1, Move{}}));
    State* cur = beam[0];
    State* nxt = beam[1];
    init_state(cur[0]);
    int n = 1, width = min(BEAM_WIDTH, BEAM_CAP), turn = 0, max_width = width;
    double prev = timer.ms(), fin_best = WORST;
    int fin_turn = -1, fin_idx = -1;
    long long total_cand = 0, total_dup = 0;
    Move mv[MAX_BRANCH];

    for (; turn < MAX_TURN; turn++) {
        // 1) 列挙（子は作らない）
        int nc = 0;
        for (int i = 0; i < n; i++) {
            const int m = enum_moves(cur[i], mv);
            if (m == 0 && better(cur[i].eval, fin_best)) { fin_best = cur[i].eval; fin_turn = turn; fin_idx = i; }   // 終端
            for (int k = 0; k < m; k++) cand[nc++] = {cur[i].eval + move_delta(cur[i], mv[k]), move_hash(cur[i], mv[k]), i, mv[k]};
        }
        if (nc == 0) break;
        // 2) 重複除去 3) 上位 width 個
        const int before = nc;
        nc = dd.compact(cand, nc);
        const int dup = before - nc;
        total_cand += before; total_dup += dup;
        nc = select_top(cand, nc, width);
        // 4) 選ばれた候補だけ実体化し、履歴に積む
        hist.emplace_back(nc);
        for (int k = 0; k < nc; k++) {
            nxt[k] = cur[cand[k].parent];
            apply_move(nxt[k], cand[k].mv);
            nxt[k].eval = cand[k].score;
            hist.back()[k] = {cand[k].parent, cand[k].mv};
        }
        swap(cur, nxt);
        const int processed = n;
        n = nc;
        // 5) 時間とビーム幅
        const double now = timer.ms();
        if ((turn + 1) % max(1, MAX_TURN / 10) == 0) {
            double be = WORST; for (int i = 0; i < n; i++) if (better(cur[i].eval, be)) be = cur[i].eval;
            cerr << "[beam] turn=" << setw(4) << turn + 1 << " cand=" << setw(7) << before << " dup=" << setw(6) << dup
                 << " width=" << setw(5) << width << " best=" << fixed << setprecision(1) << be << " time=" << (int)now << "ms\n";
        }
        width = next_width(width, now - prev, processed, now, deadline, turns_left_hint(turn + 1));
        max_width = max(max_width, width);
        prev = now;
    }
    // 最良の葉（または途中の終端）から手順を復元する
    int bt = turn, bi = -1;
    double be = WORST;
    for (int i = 0; i < n; i++) if (better(cur[i].eval, be)) { be = cur[i].eval; bi = i; }
    if (fin_idx >= 0 && (bi < 0 || better(fin_best, be))) { bt = fin_turn; bi = fin_idx; be = fin_best; }
    vector<Move> path;
    for (int t = bt; t > 0; t--) { path.push_back(hist[t][bi].mv); bi = hist[t][bi].parent; }
    reverse(path.begin(), path.end());

    const double left = deadline - timer.ms();
    cerr << "[beam] turns=" << turn << " best_eval=" << fixed << setprecision(1) << be << " dup_rate="
         << setprecision(1) << 100.0 * total_dup / max(1LL, total_cand) << "% max_width=" << max_width << "\n";
    if (left > 0.3 * deadline) cerr << "[hint] 時間が " << (int)left << "ms 余った → BEAM_WIDTH を上げる\n";
    if (max_width >= BEAM_CAP) cerr << "[hint] 幅が BEAM_CAP に達した → BEAM_CAP を上げる（メモリに注意）\n";
    return path;
}

// ------------------------------ 入出力・試走・検証 ------------------------------
int main(int argc, char** argv) {
    int n_, m_;
    if (cin >> n_ >> m_) {
        for (int t = 0; t < NM; t++) { INIT_H[t] = NB / NM; for (int i = 0; i < INIT_H[t]; i++) { int x; cin >> x; INIT[t][i] = (uint8_t)(x - 1); } }
    } else {   // 生成: 1..200 の順列を 20 個ずつ 10 山に
        uint64_t seed = argc >= 2 ? strtoull(argv[1], nullptr, 10) : 0;
        mt19937_64 mt(seed);
        vector<int> p(NB); iota(p.begin(), p.end(), 0); shuffle(p.begin(), p.end(), mt);
        for (int t = 0; t < NM; t++) { INIT_H[t] = NB / NM; for (int i = 0; i < INIT_H[t]; i++) INIT[t][i] = (uint8_t)p[t * (NB / NM) + i]; }
    }
    XorShift64 zr(1234567);
    for (auto& a : ZB) for (auto& b : a) for (auto& z : b) z = zr.next();
    XorShift64 rng(20261206);
    verify_state<false>(rng, 5);

    {   // 試走: 評価の差分が最小の手を選び続ける貪欲で手数を測る（適応ビーム幅の残りターン見込みに使う）
        static State g; init_state(g);
        Move mv[MAX_BRANCH];
        int turns = 0;
        while (true) {
            int k = enum_moves(g, mv); if (k == 0) break;
            int bi = 0; double bd = 1e18;
            for (int i = 0; i < k; i++) { double d = move_delta(g, mv[i]); if (d < bd) { bd = d; bi = i; } }
            apply_move(g, mv[bi]); turns++;
        }
        TURNS_EST = turns * 2;   // 手数は解き方で変わるので多めに見積もる
        cerr << "[pilot] greedy turns=" << turns << " energy=" << g.energy << " score=" << max(1, 10000 - g.energy) << "\n";
    }
    auto path = beam_search(TIME_LIMIT_MS);

    // 出力と検証（初期状態から再生し直し、実際の操作列を記録する）
    static State s; init_state(s);
    vector<pair<int, int>> ops;
    for (int b = 0; b < s.next; b++) ops.push_back({b + 1, 0});
    for (auto& m : path) {
        if (m.v0 != s.next) { cerr << "[check] ★手順がずれた\n"; break; }
        run_plan(s, m, &ops);
    }
    for (auto [v, i] : ops) cout << v << ' ' << i << '\n';
    const bool ok = s.next == NB && (int)ops.size() <= 5000;
    cerr << "[result] plans=" << path.size() << " ops=" << ops.size() << " energy=" << s.energy << " done=" << ok
         << " score=" << (ok ? max(1, 10000 - s.energy) : 0) << " time=" << (int)timer.ms() << "ms\n";
}
