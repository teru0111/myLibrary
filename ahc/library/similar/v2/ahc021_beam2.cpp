// =====================================================================
//  類題検証（新テンプレート版）: AHC021 "Pyramid Sorting"  [C++20 / 単一ファイル]
//  beam/2_incremental_beam_search.cpp の汎用部を無改変で貼り付け、問題固有部だけを書いたもの。
//  入力が空なら問題文の生成手順で作ったケースで動く（引数 1 = seed）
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

// =====================================================================
//  問題固有部: AHC021 "Pyramid Sorting"（新テンプレート beam 1 / 2 の約束で書き直したもの）
//  ターン v = 番号 v のボールを「上の 2 つのうち v より大きいものと交換」しながら止まるまで上げる
//  手    : 上の 2 つがどちらも v より大きいときにどちらへ行くか。経路を「各段で左上(1)/右上(0)」の
//          ビット列で持つ（8 バイト）。apply は経路どおりに交換、undo は逆順に戻す
//  評価  : 累計交換回数 + λ × Σ_{u>v} max(0, 現在の段 − 目標の段)（小さいほど良い）
//          差分は経路上のマスを読むだけで求まる（子の盤面を作らない）
// =====================================================================
constexpr bool   MAXIMIZE      = false;
constexpr double TIME_LIMIT_MS = 1850;
constexpr int PN = 30, NB = PN * (PN + 1) / 2;   // 465
constexpr int    MAX_TURN      = NB;
constexpr int    MAX_BRANCH    = 4;
constexpr int    BEAM_WIDTH    = 6000;
constexpr int    BEAM_CAP      = 16000;
constexpr double LAMBDA = 0.5;

int ROWOF[NB], COLOF[NB], IDX[PN][PN], TROW[NB];
uint64_t ZB[NB][NB];
array<uint16_t, NB> INIT_B;

struct Move { uint32_t dirs; uint8_t len; };
struct State {
    double eval;
    uint64_t hash;
    int turn, swaps;
    array<uint16_t, NB> b, pos;
};
inline int lift(int u, int row) { return max(0, row - TROW[u]); }

void init_state(State& s) {
    s.b = INIT_B;
    for (int k = 0; k < NB; k++) s.pos[s.b[k]] = (uint16_t)k;
    s.turn = 0; s.swaps = 0; s.hash = 0;
    for (int k = 0; k < NB; k++) s.hash ^= ZB[k][s.b[k]];
    s.eval = 0;
    for (int u = 0; u < NB; u++) s.eval += LAMBDA * lift(u, ROWOF[s.pos[u]]);
}
uint64_t full_hash(const State& s) { uint64_t h = 0; for (int k = 0; k < NB; k++) h ^= ZB[k][s.b[k]]; return h; }
double full_eval(const State& s) {
    double e = s.swaps;
    for (int u = s.turn; u < NB; u++) e += LAMBDA * lift(u, ROWOF[s.pos[u]]);
    return e;
}
// v の経路を列挙（大きい方へ行く経路を先に）。上 2 つとも v より大きいときだけ分岐
int enum_moves(const State& s, Move* out) {
    if (s.turn >= NB) return 0;
    const int v = s.turn;
    int m = 0;
    // 明示スタックの DFS（位置, ビット列, 長さ）
    struct F { int p; uint32_t dirs; int len; };
    F st[64]; int sp = 0;
    st[sp++] = {s.pos[v], 0, 0};
    while (sp && m < MAX_BRANCH) {
        F f = st[--sp];
        int x = ROWOF[f.p], y = COLOF[f.p];
        int ul = (x > 0 && y > 0 && s.b[IDX[x - 1][y - 1]] > v) ? IDX[x - 1][y - 1] : -1;
        int ur = (x > 0 && y < x && s.b[IDX[x - 1][y]] > v) ? IDX[x - 1][y] : -1;
        if (ul < 0 && ur < 0) { out[m++] = {f.dirs, (uint8_t)f.len}; continue; }
        // 大きい方を先に取り出すよう、小さい方から積む
        int big = ul, small = ur; uint32_t bbit = 1, sbit = 0;
        if (ul < 0 || (ur >= 0 && s.b[ur] > s.b[ul])) { big = ur; small = ul; bbit = 0; sbit = 1; }
        if (small >= 0) st[sp++] = {small, f.dirs | sbit << f.len, f.len + 1};
        st[sp++] = {big, f.dirs | bbit << f.len, f.len + 1};
    }
    return m;
}
inline int step_up(int p, uint32_t bit) { int x = ROWOF[p], y = COLOF[p]; return bit ? IDX[x - 1][y - 1] : IDX[x - 1][y]; }
inline double move_delta(const State& s, const Move& m) {
    const int v = s.turn;
    int p = s.pos[v];
    double d = m.len - LAMBDA * lift(v, ROWOF[p]);
    for (int k = 0; k < m.len; k++) {
        int q = step_up(p, m.dirs >> k & 1), u = s.b[q];
        d += LAMBDA * (lift(u, ROWOF[p]) - lift(u, ROWOF[q]));   // u は 1 段下がる
        p = q;
    }
    return d;
}
inline uint64_t move_hash(const State& s, const Move& m) {
    const int v = s.turn;
    uint64_t h = s.hash; int p = s.pos[v];
    for (int k = 0; k < m.len; k++) {
        int q = step_up(p, m.dirs >> k & 1), u = s.b[q];
        h ^= ZB[p][v] ^ ZB[q][u] ^ ZB[p][u] ^ ZB[q][v];
        p = q;
    }
    return h;
}
inline void swap_cells(State& s, int p, int q) {
    int a = s.b[p], c = s.b[q];
    s.hash ^= ZB[p][a] ^ ZB[q][c] ^ ZB[p][c] ^ ZB[q][a];
    s.b[p] = (uint16_t)c; s.b[q] = (uint16_t)a; s.pos[c] = (uint16_t)p; s.pos[a] = (uint16_t)q;
}
inline void apply_move(State& s, const Move& m) {
    int p = s.pos[s.turn];
    for (int k = 0; k < m.len; k++) { int q = step_up(p, m.dirs >> k & 1); swap_cells(s, p, q); p = q; }
    s.swaps += m.len; s.turn++;
}
inline void undo_move(State& s, const Move& m) {
    s.turn--; s.swaps -= m.len;
    // v は経路の終点にいる。ビット列を逆順に読んで 1 段ずつ下へ戻す
    int p = s.pos[s.turn];
    for (int k = m.len - 1; k >= 0; k--) {
        int x = ROWOF[p], y = COLOF[p];
        int below = (m.dirs >> k & 1) ? IDX[x + 1][y + 1] : IDX[x + 1][y];
        swap_cells(s, p, below);
        p = below;
    }
}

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
template <bool check_undo>
void verify_state(XorShift64& rng, int walks = 20) {
    static State s, t;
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
                State u = t;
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

// ------------------------------ 差分更新ビームサーチ本体 ------------------------------
//  ツアーのイベント: id >= 0 … 葉（apply → 列挙 → undo）、id == DOWN … 潜る、id == UP … 戻る
constexpr int32_t DOWN = -1, UP = -2;
struct Ev { Move mv; int32_t id; double score; };

vector<Move> beam_search(double deadline) {
    static State s;                            // 状態はこの 1 個だけ
    static Cand cand[BEAM_CAP * MAX_BRANCH];
    static Cand sel[BEAM_CAP];
    static int32_t start[BEAM_CAP + 1], fill_at[BEAM_CAP + 1];
    static Dedup dd;
    dd.init(BEAM_CAP * MAX_BRANCH);
    init_state(s);
    vector<Ev> tour, ntour;
    vector<int32_t> stk;
    vector<Move> path, fin_path;
    tour.reserve(1 << 16); ntour.reserve(1 << 16);
    int n_leaf = 1, width = min(BEAM_WIDTH, BEAM_CAP), turn = 0, max_width = width;
    double prev = timer.ms(), fin_best = WORST;
    long long total_cand = 0, total_dup = 0;
    Move mv[MAX_BRANCH];

    auto expand_leaf = [&](int32_t leaf_id, int& nc) {
        const int m = enum_moves(s, mv);
        if (m == 0 && better(s.eval, fin_best)) { fin_best = s.eval; fin_path = path; }   // 終端: 手順を控える
        for (int k = 0; k < m; k++) cand[nc++] = {s.eval + move_delta(s, mv[k]), move_hash(s, mv[k]), leaf_id, mv[k]};
    };

    for (; turn < MAX_TURN; turn++) {
        // 1) ツアーを辿り、葉で候補を列挙する（s は最後に根の状態へ戻る）
        int nc = 0;
        path.clear();
        if (tour.empty()) expand_leaf(0, nc);
        else for (const Ev& e : tour) {
            if (e.id == UP) { undo_move(s, e.mv); path.pop_back(); continue; }
            apply_move(s, e.mv); path.push_back(e.mv);
            if (e.id >= 0) {
                s.eval = e.score;
                expand_leaf(e.id, nc);
                undo_move(s, e.mv); path.pop_back();
            }
        }
        if (nc == 0) break;
        // 2) 重複除去 3) 上位 width 個
        const int before = nc;
        nc = dd.compact(cand, nc);
        const int dup = before - nc;
        total_cand += before; total_dup += dup;
        nc = select_top(cand, nc, width);
        // 4) 選ばれた候補を親（葉）ごとにまとめる（計数ソート）
        fill(start, start + n_leaf + 1, 0);
        for (int i = 0; i < nc; i++) start[cand[i].parent + 1]++;
        for (int i = 0; i < n_leaf; i++) start[i + 1] += start[i];
        copy(start, start + n_leaf + 1, fill_at);
        for (int i = 0; i < nc; i++) sel[fill_at[cand[i].parent]++] = cand[i];
        // 5) 次のツアーを組み立てる。子が 1 つも残らなかった枝は刈る
        ntour.clear(); stk.clear();
        int new_leaf = 0;
        if (tour.empty()) {
            for (int k = 0; k < nc; k++) ntour.push_back({sel[k].mv, new_leaf++, sel[k].score});
        } else for (const Ev& e : tour) {
            if (e.id == DOWN) { stk.push_back((int32_t)ntour.size()); ntour.push_back(e); }
            else if (e.id == UP) {
                if ((int32_t)ntour.size() == stk.back() + 1) ntour.pop_back();   // 中身が空の枝
                else ntour.push_back(e);
                stk.pop_back();
            } else {
                const int b = start[e.id], en = start[e.id + 1];
                if (b == en) continue;
                ntour.push_back({e.mv, DOWN, 0});
                for (int k = b; k < en; k++) ntour.push_back({sel[k].mv, new_leaf++, sel[k].score});
                ntour.push_back({e.mv, UP, 0});
            }
        }
        swap(tour, ntour);
        const int processed = n_leaf;
        n_leaf = new_leaf;
        // 6) 時間とビーム幅
        const double now = timer.ms();
        if ((turn + 1) % max(1, MAX_TURN / 10) == 0) {
            double be = WORST; for (int k = 0; k < nc; k++) if (better(sel[k].score, be)) be = sel[k].score;
            cerr << "[beam] turn=" << setw(4) << turn + 1 << " cand=" << setw(7) << before << " dup=" << setw(6) << dup
                 << " width=" << setw(5) << width << " tour=" << setw(8) << tour.size() << " best=" << fixed << setprecision(1) << be
                 << " time=" << (int)now << "ms\n";
        }
        width = next_width(width, now - prev, processed, now, deadline, MAX_TURN - turn - 1);
        max_width = max(max_width, width);
        prev = now;
    }
    // 最良の葉を探し、ツアーを辿って手順を復元する
    int32_t best_leaf = -1;
    double be = WORST;
    for (const Ev& e : tour) if (e.id >= 0 && better(e.score, be)) { be = e.score; best_leaf = e.id; }
    vector<Move> res;
    path.clear();
    for (const Ev& e : tour) {
        if (e.id == UP) { path.pop_back(); continue; }
        path.push_back(e.mv);
        if (e.id == best_leaf) { res = path; break; }
        if (e.id >= 0) path.pop_back();
    }
    if (!fin_path.empty() && (best_leaf < 0 || better(fin_best, be))) { res = fin_path; be = fin_best; }

    const double left = deadline - timer.ms();
    cerr << "[beam] turns=" << turn << " best_eval=" << fixed << setprecision(1) << be << " dup_rate="
         << setprecision(1) << 100.0 * total_dup / max(1LL, total_cand) << "% max_width=" << max_width << "\n";
    if (left > 0.3 * deadline) cerr << "[hint] 時間が " << (int)left << "ms 余った → BEAM_WIDTH を上げる\n";
    if (max_width >= BEAM_CAP) cerr << "[hint] 幅が BEAM_CAP に達した → BEAM_CAP を上げる\n";
    return res;
}

int main(int argc, char** argv) {
    for (int x = 0, k = 0; x < PN; x++) for (int y = 0; y <= x; y++, k++) { ROWOF[k] = x; COLOF[k] = y; IDX[x][y] = k; }
    for (int u = 0; u < NB; u++) TROW[u] = ROWOF[u];
    XorShift64 zr(12345);
    for (auto& r : ZB) for (auto& z : r) z = zr.next();
    if (!(cin >> INIT_B[0])) {
        uint64_t seed = argc >= 2 ? strtoull(argv[1], nullptr, 10) : 0;
        mt19937_64 mt(seed);
        vector<int> p(NB); iota(p.begin(), p.end(), 0); shuffle(p.begin(), p.end(), mt);
        for (int k = 0; k < NB; k++) INIT_B[k] = (uint16_t)p[k];
    } else {
        for (int k = 1; k < NB; k++) cin >> INIT_B[k];
    }
    XorShift64 rng(20261205);
    verify_state<true>(rng, 3);
    auto path = beam_search(TIME_LIMIT_MS);
    // 手順 → 交換列。再生して検証
    static State s; init_state(s);
    vector<array<int, 4>> ops;
    for (auto& m : path) {
        int p = s.pos[s.turn];
        for (int k = 0; k < m.len; k++) { int q = step_up(p, m.dirs >> k & 1); ops.push_back({ROWOF[p], COLOF[p], ROWOF[q], COLOF[q]}); p = q; }
        apply_move(s, m);
    }
    int E = 0;
    for (int k = 0; k < NB; k++) { int x = ROWOF[k], y = COLOF[k]; if (x < PN - 1) { E += s.b[k] > s.b[IDX[x + 1][y]]; E += s.b[k] > s.b[IDX[x + 1][y + 1]]; } }
    int K = (int)ops.size();
    cout << K << "\n";
    for (auto& o : ops) cout << o[0] << ' ' << o[1] << ' ' << o[2] << ' ' << o[3] << "\n";
    long long sc = (K > 10000) ? 0 : (E == 0 ? 100000 - 5LL * K : 50000 - 50LL * E);
    cerr << "[result] K=" << K << " E=" << E << " score=" << sc << " time=" << (int)timer.ms() << "ms\n";
}
