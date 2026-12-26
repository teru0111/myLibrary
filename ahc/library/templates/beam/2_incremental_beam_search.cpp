// =====================================================================
//  ビームサーチ 2: 差分更新版（オイラーツアー）       [C++20 / 単一ファイル]
// ---------------------------------------------------------------------
//  ビームサーチの段階:
//    1 通常版 → 2 差分更新版(これ) → 3 Chokudai サーチ
//  状態を 1 個しか持たない。ビームが作る探索木を「潜る(apply) / 戻る(undo) / 葉」の
//  イベント列（オイラーツアー）で持ち、毎ターンそれを先頭から辿って葉で候補を列挙する。
//  ビームの手順は共通の祖先を持つことが多いので、ツアーは「幅 × 深さ」よりずっと短くなる。
//  使いどころ: 状態が大きくコピーが重い問題（目安 1KB 超）。小さい状態なら 1 の方が速いこともある
//
//  書き換えるのは 1 と同じ部分 + undo_move（apply_move を完全に巻き戻す。[verify] が照合する）
//
//  cerr の見方:
//    [beam]    tour= がツアーの長さ。幅 × ターン数より十分小さいのが普通（共通の祖先が多い）
//    [verify]  undo の照合が NG なら undo_move のバグ。State のバイト列で比べるので、
//              詰め物のある State だと誤検出することがある（そのときは hash の NG だけ見る）
//    [hint]    1 と同じ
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
// #  デモ: 再生する畑の収穫。20×20 の畑でロボットが MAX_TURN 手、上下左右に 1 マスずつ動く。
// #        マス c の作物は 1 手ごとに RATE[c] ずつ育ち（上限 CAPV[c]）、踏んだ時点の量を収穫して 0 に戻る。
// #        収穫の合計を最大化する。状態は「各マスを最後に踏んだ時刻」を持つので 800 バイト強と大きめ
// #        入力（任意）: 400 個の RATE、400 個の CAPV。空ならランダム生成
// #####################################################################
constexpr bool   MAXIMIZE      = true;
constexpr double TIME_LIMIT_MS = 1900;
constexpr int    MAX_TURN      = 300;    // 手数の上限（終端に着いた状態は enum_moves が 0 を返す）
constexpr int    MAX_BRANCH    = 4;      // 1 状態から出る手の最大数
constexpr int    BEAM_WIDTH    = 16000;  // 基準のビーム幅（ADAPTIVE_WIDTH なら [1/4, 2] 倍で自動調整）
constexpr int    BEAM_CAP      = 32000;  // ビーム幅の上限（静的配列の大きさ）

constexpr int GN = 20, CELLS = GN * GN;
int RATE[CELLS], CAPV[CELLS], NB[CELLS][4], START;
uint64_t ZP[CELLS], ZL[CELLS][MAX_TURN + 1];   // Zobrist: 位置 / (マス, 最後に踏んだ時刻)

// 手。候補配列に大量に並ぶので小さく保つ（ここは 6 バイト）
struct Move { uint16_t from, to; int16_t old_last; };
// 状態。eval はフレームワークが管理（親の eval + move_delta）
struct State {
    double eval;
    uint64_t hash;
    int pos, turn;
    array<int16_t, CELLS> last;
};

void read_input(XorShift64& rng) {
    int r0;
    if (cin >> r0) {
        RATE[0] = r0;
        for (int c = 1; c < CELLS; c++) cin >> RATE[c];
        for (int c = 0; c < CELLS; c++) cin >> CAPV[c];
    } else {   // 育つ速さに濃淡をつける（中心から離れた数か所の「肥えた土地」）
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
    XorShift64 zr(987654321);
    for (int c = 0; c < CELLS; c++) { ZP[c] = zr.next(); for (auto& z : ZL[c]) z = zr.next(); }
}
inline int crop(const State& s, int c, int t) { return min(CAPV[c], RATE[c] * (t - s.last[c])); }

uint64_t full_hash(const State& s) {
    uint64_t h = ZP[s.pos];
    for (int c = 0; c < CELLS; c++) h ^= ZL[c][s.last[c]];
    return h;
}
void init_state(State& s) {
    s.eval = 0; s.pos = START; s.turn = 0;
    s.last.fill(0);
    s.hash = full_hash(s);
}
// 手を全部 out に詰めて個数を返す。0 なら終端
int enum_moves(const State& s, Move* out) {
    if (s.turn >= MAX_TURN) return 0;
    int m = 0;
    for (int d = 0; d < 4; d++) {
        int to = NB[s.pos][d];
        if (to >= 0) out[m++] = {(uint16_t)s.pos, (uint16_t)to, s.last[to]};
    }
    return m;
}
// その手での評価値の変化（状態は変えない）。先読み項などを足してよい（真のスコアと違ってよい）
inline double move_delta(const State& s, const Move& m) { return crop(s, m.to, s.turn + 1); }
// その手の後のハッシュ（状態は変えない）。重複除去に使う
inline uint64_t move_hash(const State& s, const Move& m) {
    return s.hash ^ ZP[s.pos] ^ ZP[m.to] ^ ZL[m.to][s.last[m.to]] ^ ZL[m.to][s.turn + 1];
}
// 手を適用する（eval は触らない。hash は自分で更新する）
inline void apply_move(State& s, const Move& m) {
    s.hash ^= ZP[s.pos] ^ ZP[m.to] ^ ZL[m.to][s.last[m.to]] ^ ZL[m.to][s.turn + 1];
    s.turn++; s.last[m.to] = (int16_t)s.turn; s.pos = m.to;
}
// apply_move を完全に巻き戻す（差分更新版 2 だけで使う）
inline void undo_move(State& s, const Move& m) {
    s.hash ^= ZP[m.from] ^ ZP[m.to] ^ ZL[m.to][m.old_last] ^ ZL[m.to][s.turn];
    s.last[m.to] = m.old_last; s.pos = m.from; s.turn--;
}
// 評価値の全計算（verify_state の照合用）。全計算できない評価（先読み項など）なら NAN を返すと照合を省く
double full_eval(const State&) { return NAN; }
// 残りターン数の見込み（適応ビーム幅が 1 ターンに使える時間を決めるのに使う）。
//   手数が決まっている問題は MAX_TURN - turn のまま。ゴールに着いたら終わる問題（手数が状態で変わる）は、
//   軽い試走で手数を測って返すと時間を使い切れる
inline int turns_left_hint(int turn) { return MAX_TURN - turn; }
// 手順を初期状態から再生して真のスコアを数える（最後の [check] 用）
double replay_score(const vector<Move>& path) {
    State s; init_state(s);
    double sc = 0;
    for (auto& m : path) {
        if (NB[s.pos][0] != m.to && NB[s.pos][1] != m.to && NB[s.pos][2] != m.to && NB[s.pos][3] != m.to) return -1e18;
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

// 多様性の確保: 1 つの親から残す子を MAX_PER_PARENT 個までに制限して上位を選ぶ（0 なら制限なし）。
//   評価が近視眼的で、1 つの有望な親の子ばかりがビームを埋めてしまう問題で効く。O(候補数 log 候補数)
constexpr int MAX_PER_PARENT = 0;
inline int select_top_diverse(Cand* c, int n, int w, int n_parent) {
    sort(c, c + n, [](const Cand& a, const Cand& b) { return better(a.score, b.score); });
    static vector<int> cnt;
    cnt.assign(n_parent, 0);
    int m = 0;
    for (int k = 0; k < n && m < w; k++) if (cnt[c[k].parent] < MAX_PER_PARENT) { cnt[c[k].parent]++; c[m++] = c[k]; }
    return m;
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
        const int n_parent_now = tour.empty() ? 1 : n_leaf;
        // 2) 重複除去 3) 上位 width 個
        const int before = nc;
        nc = dd.compact(cand, nc);
        const int dup = before - nc;
        total_cand += before; total_dup += dup;
        nc = MAX_PER_PARENT > 0 ? select_top_diverse(cand, nc, width, n_parent_now) : select_top(cand, nc, width);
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
        width = next_width(width, now - prev, processed, now, deadline, turns_left_hint(turn + 1));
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

int main() {
    XorShift64 rng(20261205);
    read_input(rng);
    verify_state<true>(rng);
    auto path = beam_search(TIME_LIMIT_MS);
    output(path);
    cerr << "[check] replay_score=" << fixed << setprecision(1) << replay_score(path) << "\n";
    cerr << "[result] score=" << replay_score(path) << " moves=" << path.size() << " time=" << (int)timer.ms() << "ms\n";
}
