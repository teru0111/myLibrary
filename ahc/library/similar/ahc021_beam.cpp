// =====================================================================
//  類題検証: AHC021 "Pyramid Sorting"  [C++20 / 単一ファイル]
//  ② ビームサーチテンプレート（beam_template.cpp）の汎用部を「無改変で」貼り付け、
//     問題固有の状態と expand だけを書いたもの。入力が空なら問題文どおりのランダム配置で動く
// =====================================================================
#include <bits/stdc++.h>
using namespace std;

// ------------------------------- Timer -------------------------------
struct Timer {
    chrono::steady_clock::time_point st = chrono::steady_clock::now();
    double ms() const { return chrono::duration<double, milli>(chrono::steady_clock::now() - st).count(); }
};
// ----------------------------- XorShift64 ----------------------------
struct XorShift64 {
    uint64_t x;
    // 種は splitmix64 で攪拌してから使う（小さい種のままだと最初の出力が極端に小さく偏る）
    explicit XorShift64(uint64_t seed = 88172645463325252ULL) {
        uint64_t z = seed + 0x9E3779B97F4A7C15ULL;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        x = (z ^ (z >> 31)) | 1;
    }
    inline uint64_t next() { x ^= x << 7; x ^= x >> 9; return x; }
    inline uint32_t next_int(uint32_t n) { return (uint32_t)(((next() >> 32) * (uint64_t)n) >> 32); }
};
// ----------------------------- ZobristHash ---------------------------
template <int CELLS, int VALUES>
struct ZobristHash {
    array<array<uint64_t, VALUES>, CELLS> z;
    explicit ZobristHash(uint64_t seed = 0x9E3779B97F4A7C15ULL) {
        XorShift64 r(seed);
        for (auto& row : z) for (auto& v : row) v = r.next();
    }
    template <class Board> uint64_t full(const Board& b, int n) const { uint64_t h = 0; for (int i = 0; i < n; i++) h ^= z[i][b[i]]; return h; }
    // マス c の値が a → b に変わったときの差分
    inline uint64_t diff(int c, int a, int b) const { return z[c][a] ^ z[c][b]; }
};

// ----------------------------- BeamSearch ----------------------------
template <class State, class Action>
struct BeamSearch {
    struct Cand { State st; double eval; int parent; Action act; uint64_t hash; bool goal; };
    struct Hist { int parent; Action act; };
    vector<vector<Hist>> hist;
    vector<Cand> cur, nxt;
    vector<int> idx;
    long long expanded = 0, generated = 0, deduped = 0;
    int log_every = 0;   // >0 なら、その深さごとに cerr へ進捗を出す

    struct Pusher {
        BeamSearch* bs; int parent;
        void operator()(const State& s, const Action& a, double eval, uint64_t h, bool goal = false) {
            bs->nxt.push_back({s, eval, parent, a, h, goal}); bs->generated++;
        }
    };
    void select(int width) {
        idx.resize(nxt.size());
        iota(idx.begin(), idx.end(), 0);
        sort(idx.begin(), idx.end(), [&](int a, int b) {
            return nxt[a].hash != nxt[b].hash ? nxt[a].hash < nxt[b].hash : nxt[a].eval < nxt[b].eval;
        });
        int m = 0;
        for (int i = 0; i < (int)idx.size(); i++)
            if (i == 0 || nxt[idx[i]].hash != nxt[idx[i - 1]].hash) idx[m++] = idx[i];
        deduped += (long long)idx.size() - m;
        idx.resize(m);
        if (m > width) {
            nth_element(idx.begin(), idx.begin() + width, idx.end(), [&](int a, int b) { return nxt[a].eval < nxt[b].eval; });
            idx.resize(width);
        }
    }
    vector<Action> restore(int depth, int at) const {
        vector<Action> res;
        for (int d = depth; d > 0; d--) { res.push_back(hist[d][at].act); at = hist[d][at].parent; }
        reverse(res.begin(), res.end());
        return res;
    }
    // 通常のビームサーチ。ゴールが出た深さで止まり、その中の最良を返す（なければ最終深さの最良）
    template <class Expand>
    vector<Action> run(const State& init, int max_depth, int width, Expand&& expand, bool& found,
                       const Timer* timer = nullptr, double abort_ms = 1e18) {
        hist.assign(1, {{-1, Action{}}});
        cur.clear(); cur.push_back({init, 0, -1, Action{}, 0, false});
        found = false;
        int best_goal = -1, depth_reached = 0;
        for (int d = 0; d < max_depth; d++) {
            nxt.clear();
            for (int i = 0; i < (int)cur.size(); i++) { Pusher p{this, i}; expand(cur[i].st, d, p); expanded++; }
            if (nxt.empty() || (timer && timer->ms() > abort_ms)) break;
            size_t gen = nxt.size();
            select(width);
            hist.emplace_back();
            vector<Cand> nc; nc.reserve(idx.size());
            for (int id : idx) { hist.back().push_back({nxt[id].parent, nxt[id].act}); nc.push_back(std::move(nxt[id])); }
            cur.swap(nc);
            depth_reached = d + 1;
            double be = 1e300, bm = 1e300;
            for (int i = 0; i < (int)cur.size(); i++) {
                bm = min(bm, cur[i].eval);
                if (cur[i].goal && cur[i].eval < be) { be = cur[i].eval; best_goal = i; }
            }
            if (log_every > 0 && (d + 1) % log_every == 0)
                cerr << "[beam] depth=" << setw(4) << d + 1 << " cand=" << setw(7) << gen << " kept=" << setw(5) << cur.size()
                     << " best_eval=" << fixed << setprecision(1) << bm << (timer ? " time=" + to_string((int)timer->ms()) + "ms" : "") << "\n";
            if (best_goal >= 0) { found = true; break; }
        }
        if (depth_reached == 0) return {};
        int at = best_goal;
        if (at < 0) at = (int)(min_element(cur.begin(), cur.end(), [](auto& a, auto& b) { return a.eval < b.eval; }) - cur.begin());
        return restore(depth_reached, at);
    }
    // Chokudai Search: 深さごとの優先度付きキューから毎周 per_turn 個ずつ取り出して展開する。
    // 時間が来るまで周回するので、ビーム幅を事前に決めなくても時間いっぱい探索が広がる
    template <class Expand>
    vector<Action> chokudai(const State& init, int max_depth, int per_turn, Expand&& expand, bool& found,
                            const Timer& timer, double end_ms) {
        auto worse = [](const Cand& a, const Cand& b) { return a.eval > b.eval; };   // min-heap
        vector<vector<Cand>> heap(max_depth + 1);
        vector<unordered_set<uint64_t>> seen(max_depth + 1);
        hist.assign(max_depth + 1, {});
        heap[0].push_back({init, 0, -1, Action{}, 0, false});
        found = false;
        int gd = -1, gi = -1; double ge = 1e300;
        int deep_d = 0, deep_i = 0; double deep_e = 1e300;
        long long laps = 0;
        while (timer.ms() < end_ms) {
            bool any = false;
            for (int d = 0; d <= max_depth; d++) {
                for (int k = 0; k < per_turn && !heap[d].empty(); k++) {
                    pop_heap(heap[d].begin(), heap[d].end(), worse);
                    Cand c = std::move(heap[d].back()); heap[d].pop_back();
                    if (!seen[d].insert(c.hash).second) { k--; deduped++; continue; }
                    int id = (int)hist[d].size();
                    hist[d].push_back({c.parent, c.act});
                    any = true;
                    if (d > deep_d || (d == deep_d && c.eval < deep_e)) { deep_d = d; deep_i = id; deep_e = c.eval; }
                    if (c.goal) { if (c.eval < ge) { ge = c.eval; gd = d; gi = id; found = true; } continue; }
                    if (d == max_depth) continue;
                    nxt.clear();
                    Pusher p{this, id}; expand(c.st, d, p); expanded++;
                    for (auto& ch : nxt) { heap[d + 1].push_back(std::move(ch)); push_heap(heap[d + 1].begin(), heap[d + 1].end(), worse); }
                }
            }
            laps++;
            if (!any) break;
        }
        if (log_every > 0) cerr << "[chokudai] laps=" << laps << " expanded=" << expanded << " found=" << found << "\n";
        return found ? restore(gd, gi) : restore(deep_d, deep_i);
    }
};

// =====================================================================
#ifdef TUNE
inline double P(const char* k, double d) { const char* v = getenv(k); return v ? atof(v) : d; }
#else
inline double P(const char*, double d) { return d; }
#endif
const double P_LAMBDA = P("LAMBDA", 0.5), P_BRANCH = P("BRANCH", 4), P_WIDTH = P("WIDTH", 20), P_TL = P("TL", 1850);

// =====================================================================
//  問題固有部: AHC021 "Pyramid Sorting"
//  1 ステップ = 番号 v のボールを「上の 2 つのうち v より大きいものと交換」しながら止まるまで上げる
//               （小さい順に全ボールを処理すると、上 < 下 がすべて満たされる）
//  分岐   : 上の 2 つがどちらも v より大きいとき、どちらと交換するか（経路を最大 BRANCH 本列挙）
//  評価   : 累計交換回数 + λ × Σ_{u>v} max(0, 現在の段 − 目標の段)（まだ上がる必要がある量の見積もり）
//  重複排除: 盤面の Zobrist ハッシュ（交換 1 回で 4 回の XOR で差分更新）
// =====================================================================
constexpr int PN = 30, NB = PN * (PN + 1) / 2;   // 465
int ROWOF[NB], COLOF[NB], IDX[PN][PN];
int TROW[NB];                                    // ボール u の目標の段（番号順に上から詰めたときの段）
uint64_t ZB[NB][NB];

struct Board {
    array<uint16_t, NB> b;      // 位置 → ボール番号
    array<uint16_t, NB> pos;    // ボール番号 → 位置
    uint64_t h = 0;
    int swaps = 0;
    inline void swap_pos(int p, int q) {
        int a = b[p], c = b[q];
        h ^= ZB[p][a] ^ ZB[q][c] ^ ZB[p][c] ^ ZB[q][a];
        b[p] = (uint16_t)c; b[q] = (uint16_t)a; pos[c] = (uint16_t)p; pos[a] = (uint16_t)q; swaps++;
    }
};
struct Act { int off = 0, len = 0; };            // 交換列 pool の区間
vector<pair<uint16_t, uint16_t>> pool;           // (位置, 位置)

const double LAMBDA = P_LAMBDA;
const int BRANCH = (int)P_BRANCH;

// v を上げる経路を DFS で列挙（分岐は上 2 つとも v より大きいときだけ）
void enumerate_paths(const Board& bd, int v, vector<vector<int>>& out) {
    out.clear();
    vector<int> path;
    function<void(int)> dfs = [&](int p) {
        if ((int)out.size() >= BRANCH) return;
        int x = ROWOF[p], y = COLOF[p];
        int cand[2], nc = 0;
        if (x > 0) {
            if (y > 0 && bd.b[IDX[x - 1][y - 1]] > v) cand[nc++] = IDX[x - 1][y - 1];
            if (y < x && bd.b[IDX[x - 1][y]] > v) cand[nc++] = IDX[x - 1][y];
        }
        if (nc == 0) { out.push_back(path); return; }
        // 大きい方を先に（基本の貪欲と同じ順）
        if (nc == 2 && bd.b[cand[0]] < bd.b[cand[1]]) swap(cand[0], cand[1]);
        for (int k = 0; k < nc; k++) { path.push_back(cand[k]); dfs(cand[k]); path.pop_back(); }
    };
    dfs(bd.pos[v]);
}
// 見積もり: まだ目標の段より下にいるボール（u > v）が上がる必要のある段数の合計
inline int remaining_lift(const Board& bd, int v) {
    int s = 0;
    for (int u = v + 1; u < NB; u++) { int d = ROWOF[bd.pos[u]] - TROW[u]; if (d > 0) s += d; }
    return s;
}

int main(int argc, char** argv) {
    Timer timer;
    for (int x = 0, k = 0; x < PN; x++) for (int y = 0; y <= x; y++, k++) { ROWOF[k] = x; COLOF[k] = y; IDX[x][y] = k; }
    for (int u = 0; u < NB; u++) TROW[u] = ROWOF[u];   // 番号 u を位置 u（行優先）に置いた形が目標の目安
    XorShift64 zr(12345);
    for (auto& r : ZB) for (auto& z : r) z = zr.next();
    Board init;
    if (!(cin >> init.b[0])) {   // 入力なし → 問題文どおり 0..464 をランダムに並べる
        uint64_t seed = argc >= 2 ? strtoull(argv[1], nullptr, 10) : 0;
        mt19937_64 mt(seed);
        vector<int> p(NB); iota(p.begin(), p.end(), 0); shuffle(p.begin(), p.end(), mt);
        for (int k = 0; k < NB; k++) init.b[k] = (uint16_t)p[k];
        cerr << "[info] no input: generated seed=" << seed << "\n";
    } else {
        for (int k = 1; k < NB; k++) cin >> init.b[k];
    }
    for (int k = 0; k < NB; k++) init.pos[init.b[k]] = (uint16_t)k;
    init.h = 0; for (int k = 0; k < NB; k++) init.h ^= ZB[k][init.b[k]];

    int width = (int)P_WIDTH;
    BeamSearch<Board, Act> bs;
    bs.log_every = 93;
    vector<vector<int>> paths;
    auto expand = [&](const Board& bd, int depth, auto& push) {
        int v = depth;   // 深さ = 処理するボール番号
        enumerate_paths(bd, v, paths);
        for (auto& path : paths) {
            Board c = bd;
            int p = c.pos[v];
            Act a{(int)pool.size(), (int)path.size()};
            for (int q : path) { pool.push_back({(uint16_t)p, (uint16_t)q}); c.swap_pos(p, q); p = q; }
            double ev = c.swaps + LAMBDA * remaining_lift(c, v);
            push(c, a, ev, c.h, depth == NB - 1);
        }
    };
    // 時間に合わせて幅を決める: 小さい幅で 1 回測り、残り時間に収まる幅で解き直す
    vector<pair<uint16_t, uint16_t>> best_ops; int best_swaps = INT_MAX;
    const double TL = P_TL;
    while (true) {
        pool.clear();
        bool found = false; double t0 = timer.ms();
        auto acts = bs.run(init, NB, width, expand, found, &timer, TL);
        double used = timer.ms() - t0;
        int sw = 0; for (auto& a : acts) sw += a.len;
        if (found && sw < best_swaps) {
            best_swaps = sw; best_ops.clear();
            for (auto& a : acts) for (int t = 0; t < a.len; t++) best_ops.push_back(pool[a.off + t]);
        }
        cerr << "[beam] width=" << width << " found=" << found << " swaps=" << sw << " time=" << (int)used << "ms\n";
        double remain = TL - timer.ms();
        // 幅を広げると重複排除のソートなどで所要時間は線形より速く増えるので、1 回に最大 4 倍まで
        int next = min(width * 4, (int)(width * remain / max(1.0, used) * 0.5));
        if (next <= width * 1.2) break;
        width = next;
        bs.log_every = 0;
    }
    // 検証と出力
    Board chk = init; vector<array<int, 4>> ops;
    for (auto [p, q] : best_ops) { ops.push_back({ROWOF[p], COLOF[p], ROWOF[q], COLOF[q]}); chk.swap_pos(p, q); }
    int E = 0;
    for (int k = 0; k < NB; k++) { int x = ROWOF[k], y = COLOF[k]; if (x < PN - 1) { E += chk.b[k] > chk.b[IDX[x + 1][y]]; E += chk.b[k] > chk.b[IDX[x + 1][y + 1]]; } }
    int K = (int)ops.size();
    cout << K << "\n";
    for (auto& o : ops) cout << o[0] << ' ' << o[1] << ' ' << o[2] << ' ' << o[3] << "\n";
    long long sc = (K > 10000) ? 0 : (E == 0 ? 100000 - 5LL * K : 50000 - 50LL * E);
    cerr << "[result] K=" << K << " E=" << E << " score=" << sc << " time=" << (int)timer.ms() << "ms\n";
}
