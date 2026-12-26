// =====================================================================
//  AHC011 "Sliding Tree Puzzle"  [C++20 / 単一ファイル]
//  ② ビームサーチテンプレート（履歴木・Zobrist 重複排除・nth_element 選択）を適用
//  ---------------------------------------------------------------------
//  1. 完成図: 全域木の「辺を 1 本足して閉路上の 1 本を切る」焼きなまし。
//             コスト = タイル種類ごとの枚数のずれ × 大 + 各マスに必要な種類の
//             「初期盤面で最も近い同種タイルまでの距離」の和（揃えやすさ）
//  2. 解く順: 上の行と左の列を交互に 1 本ずつ確定し、最後の 3x3 は逆 BFS 表で最短手順
//             1 マスの配置: (空きマス, 運ぶタイル) の 2 つ組 BFS（他のタイルは気にしない）
//             行末 2 マス: 定石（右端用を手前に置き、もう 1 枚を下に置いて L,D で回す）
//  3. ビーム: 深さ = 配置ステップ。子 = 「同種タイルのどれを運ぶか」の選択違い。
//             評価 = 累計手数 + 次の数マスの最寄り距離。盤面の Zobrist ハッシュで重複排除
//  時間内で「完成図の作り直し → ビーム幅を広げて解き直し」を繰り返し、最短の解を出力。
//  入力が空 → 公式と同じ手順で生成したケース（seed=引数, 既定 0）で動く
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
    inline double next_double() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};

// =====================================================================
//  ② ビームサーチエンジン（汎用部）
//   State : コピー可能な状態。Action : 復元用の小さな値（ここでは手順文字列の区間）
//   expand(state, depth, push) で子を push(state, action, eval, hash, goal) する。eval は小さいほど良い
//   履歴は深さごとの (親番号, 行動) 配列に持ち、状態そのものは現世代の分だけ保持（省メモリ）
// =====================================================================
template <class State, class Action>
struct BeamSearch {
    struct Cand { State st; double eval; int parent; Action act; uint64_t hash; bool goal; };
    struct Hist { int parent; Action act; };
    vector<vector<Hist>> hist;
    vector<Cand> cur, nxt;
    vector<int> idx;
    // 統計（cerr 用）
    long long expanded = 0, generated = 0, deduped = 0;

    struct Pusher {
        BeamSearch* bs; int parent;
        void operator()(const State& s, const Action& a, double eval, uint64_t h, bool goal = false) {
            bs->nxt.push_back({s, eval, parent, a, h, goal}); bs->generated++;
        }
    };
    // 同一ハッシュは評価の良い 1 つだけ残し、上位 width 個を nth_element で選ぶ: O(C log C)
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
    // 戻り値: 最良ゴール（なければ最終深さの最良）の行動列。found にゴール到達を返す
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
            select(width);
            hist.emplace_back();
            vector<Cand> nc; nc.reserve(idx.size());
            for (int id : idx) { hist.back().push_back({nxt[id].parent, nxt[id].act}); nc.push_back(std::move(nxt[id])); }
            cur.swap(nc);
            depth_reached = d + 1;
            double be = 1e300;
            for (int i = 0; i < (int)cur.size(); i++) if (cur[i].goal && cur[i].eval < be) { be = cur[i].eval; best_goal = i; }
            if (best_goal >= 0) { found = true; break; }
        }
        if (depth_reached == 0) return {};
        int at = best_goal;
        if (at < 0) at = (int)(min_element(cur.begin(), cur.end(), [](auto& a, auto& b) { return a.eval < b.eval; }) - cur.begin());
        vector<Action> res;
        for (int d = depth_reached; d > 0; d--) { res.push_back(hist[d][at].act); at = hist[d][at].parent; }
        reverse(res.begin(), res.end());
        return res;
    }
};

// =====================================================================
//  問題固有部
// =====================================================================
constexpr int MAXN = 10, MAXV = 100;
int N, T, V;
// 方向 d: 0=左 1=上 2=右 3=下（タイルのビット 1<<d と一致）。空きマスが d 方向へ動く操作の文字
const int DI[4] = {0, -1, 0, 1}, DJ[4] = {-1, 0, 1, 0};
const char MOVEC[4] = {'L', 'U', 'R', 'D'};
inline int dir_of(char c) { return c == 'L' ? 0 : c == 'U' ? 1 : c == 'R' ? 2 : 3; }
int nb[MAXV][4];
inline int rc(int i, int j) { return i * N + j; }
inline int manh(int a, int b) { return abs(a / N - b / N) + abs(a % N - b % N); }

struct Board {
    array<uint8_t, MAXV> t{};
    int e = 0;     // 空きマス
    int g = 0;     // 累計手数
    void move(int d) { int ne = nb[e][d]; t[e] = t[ne]; t[ne] = 0; e = ne; g++; }
};
Board init_board;
array<int, 16> given_cnt{};
uint64_t zob[MAXV][16];

uint64_t hash_board(const Board& b) { uint64_t h = 0; for (int v = 0; v < V; v++) h ^= zob[v][b.t[v]]; return h; }

// ---------------------------- 入力生成 -------------------------------
void generate(uint64_t seed) {
    mt19937_64 mt(seed);
    N = (int)(seed % 5) + 6; T = 2 * N * N * N; V = N * N;
    vector<pair<int, int>> es;
    int last = V - 1;
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
        if (j + 1 < N && rc(i, j) != last && rc(i, j + 1) != last) es.push_back({rc(i, j), rc(i, j + 1)});
        if (i + 1 < N && rc(i, j) != last && rc(i + 1, j) != last) es.push_back({rc(i, j), rc(i + 1, j)});
    }
    shuffle(es.begin(), es.end(), mt);
    vector<int> par(V); iota(par.begin(), par.end(), 0);
    function<int(int)> f = [&](int x) { return par[x] == x ? x : par[x] = f(par[x]); };
    Board b; b.e = last;
    for (auto [u, v] : es) {
        if (f(u) == f(v)) continue;
        par[f(u)] = f(v);
        if (v == u + 1) { b.t[u] |= 4; b.t[v] |= 1; } else { b.t[u] |= 8; b.t[v] |= 2; }
    }
    int prev = -1;
    for (int k = 0; k < T; k++) {
        int d;
        do { d = (int)(mt() % 4); } while (nb[b.e][d] < 0 || (prev >= 0 && d == (prev ^ 2)));
        b.move(d); prev = d;
    }
    b.g = 0; init_board = b;
}

// ------------------------------ 評価 ---------------------------------
// 最大の木の大きさ
int largest_tree(const Board& b) {
    vector<int> par(V), sz(V, 1), ec(V, 0); iota(par.begin(), par.end(), 0);
    function<int(int)> f = [&](int x) { return par[x] == x ? x : par[x] = f(par[x]); };
    for (int v = 0; v < V; v++) {
        if (!b.t[v]) continue;
        for (int d : {2, 3}) {
            int w = nb[v][d];
            if (w < 0 || !b.t[w] || !(b.t[v] >> d & 1) || !(b.t[w] >> (d ^ 2) & 1)) continue;
            int a = f(v), c = f(w);
            if (a == c) ec[a]++; else { par[a] = c; sz[c] += sz[a]; ec[c] += ec[a] + 1; }
        }
    }
    int best = 0;
    for (int v = 0; v < V; v++) if (b.t[v] && f(v) == v && ec[v] == sz[v] - 1) best = max(best, sz[v]);
    return best;
}
long long score_of(const string& ans) {
    Board b = init_board;
    for (char c : ans) {
        int d = dir_of(c);
        if (nb[b.e][d] < 0) return -1;
        b.move(d);
    }
    if ((int)ans.size() > T) return -1;
    int s = largest_tree(b);
    if (s < V - 1) return llround(500000.0 * s / (V - 1));
    return llround(500000.0 * (2.0 - (double)ans.size() / T));
}

// =====================================================================
//  1. 完成図（全域木）の焼きなまし
// =====================================================================
array<array<int, MAXV>, 16> near_dist;   // near_dist[type][v]: 初期盤面で v に最も近い type タイルまでの距離

struct TreeSA {
    array<uint8_t, MAXV> m{};   // 各マスのタイル種類（木の辺のビット）
    array<int, 16> cnt{};
    int diff = 0; double dist = 0;
    XorShift64 rng;
    explicit TreeSA(uint64_t seed) : rng(seed) {}

    void random_tree() {
        m.fill(0);
        vector<pair<int, int>> es;
        int last = V - 1;
        for (int v = 0; v < V; v++) for (int d : {2, 3}) {
            int w = nb[v][d];
            if (w >= 0 && v != last && w != last) es.push_back({v, d});
        }
        for (int i = (int)es.size() - 1; i > 0; i--) swap(es[i], es[rng.next_int(i + 1)]);
        vector<int> par(V); iota(par.begin(), par.end(), 0);
        function<int(int)> f = [&](int x) { return par[x] == x ? x : par[x] = f(par[x]); };
        for (auto [v, d] : es) {
            int w = nb[v][d];
            if (f(v) == f(w)) continue;
            par[f(v)] = f(w); m[v] |= 1 << d; m[w] |= 1 << (d ^ 2);
        }
        recount();
    }
    void recount() {
        cnt.fill(0); dist = 0;
        for (int v = 0; v < V - 1; v++) { cnt[m[v]]++; dist += near_dist[m[v]][v]; }
        diff = 0; for (int k = 1; k < 16; k++) diff += abs(cnt[k] - given_cnt[k]);
    }
    // 木の上で u→v の経路（辺の列: (頂点, 方向)）
    int path_edges(int u, int v, array<pair<int, int>, MAXV>& out) {
        static array<int, MAXV> pv, pd; static array<int, MAXV> q;
        pv.fill(-2); pv[u] = -1;
        int qh = 0, qt = 0; q[qt++] = u;
        while (qh < qt) {
            int x = q[qh++];
            if (x == v) break;
            for (int d = 0; d < 4; d++) if (m[x] >> d & 1) {
                int y = nb[x][d];
                if (pv[y] != -2) continue;
                pv[y] = x; pd[y] = d; q[qt++] = y;
            }
        }
        int len = 0;
        for (int x = v; x != u; x = pv[x]) out[len++] = {pv[x], pd[x]};
        return len;
    }
    // 焼きなまし。W_DIST: 揃えやすさの重み。戻り値: 枚数が一致したか
    bool anneal(const Timer& timer, double end_ms, double w_dist) {
        random_tree();
        auto cost = [&](int df, double ds) { return df * 100.0 + w_dist * ds; };
        double cur = cost(diff, dist);
        array<uint8_t, MAXV> best_m = m; double best = diff == 0 ? cur : 1e300;
        array<pair<int, int>, MAXV> path;
        double st = timer.ms();
        const double T0 = 3.0, T1 = 0.05;
        long long it = 0;
        double temp = T0;
        while (true) {
            if ((it & 127) == 0) {
                double p = (timer.ms() - st) / (end_ms - st);
                if (p >= 1) break;
                temp = T0 * pow(T1 / T0, p);
            }
            it++;
            int u = rng.next_int(V - 1), d = rng.next_int(4), v = nb[u][d];
            if (v < 0 || v == V - 1 || (m[u] >> d & 1)) continue;
            int len = path_edges(u, v, path);
            auto [a, ad] = path[rng.next_int(len)];
            int b = nb[a][ad];
            // 影響を受けるマス（最大 4、重複あり得る）の新しい種類を計算
            int cells[4] = {u, v, a, b}; uint8_t nm[4];
            for (int k = 0; k < 4; k++) nm[k] = m[cells[k]];
            auto upd = [&](int c, int bit, bool add) { for (int k = 0; k < 4; k++) if (cells[k] == c) nm[k] = add ? (nm[k] | bit) : (nm[k] & ~bit); };
            upd(u, 1 << d, true); upd(v, 1 << (d ^ 2), true); upd(a, 1 << ad, false); upd(b, 1 << (ad ^ 2), false);
            array<int, 16> c2 = cnt; double ds = dist;
            bool seen[4] = {};
            for (int k = 0; k < 4; k++) {
                bool dup = false; for (int l = 0; l < k; l++) if (cells[l] == cells[k]) dup = true;
                if (dup) continue;
                seen[k] = true;
                c2[m[cells[k]]]--; c2[nm[k]]++; ds += near_dist[nm[k]][cells[k]] - near_dist[m[cells[k]]][cells[k]];
            }
            int df = 0; for (int k = 1; k < 16; k++) df += abs(c2[k] - given_cnt[k]);
            double nc = cost(df, ds);
            if (nc <= cur || rng.next_double() < exp((cur - nc) / temp)) {
                for (int k = 0; k < 4; k++) if (seen[k]) m[cells[k]] = nm[k];
                cnt = c2; diff = df; dist = ds; cur = nc;
                if (diff == 0 && cur < best) { best = cur; best_m = m; }
            }
        }
        if (best > 1e299) return false;
        m = best_m; recount();
        return true;
    }
};

// =====================================================================
//  2. スライドパズル部品
// =====================================================================
using Fixed = array<uint8_t, MAXV>;
// (空きマス, 運ぶタイル) の BFS。タイル x を p へ運ぶ最短手順を返す（固定マスは動かさない）
bool bfs_tile(const Board& b, const Fixed& fx, int x0, int p, string& out) {
    out.clear();
    if (x0 == p) return true;
    static array<int, MAXV * MAXV> par; static array<uint8_t, MAXV * MAXV> pdir; static array<int, MAXV * MAXV> stamp;
    static int cur_stamp = 0; static array<int, MAXV * MAXV> q;
    cur_stamp++;
    int s0 = b.e * V + x0, qh = 0, qt = 0, goal = -1;
    stamp[s0] = cur_stamp; par[s0] = -1; q[qt++] = s0;
    while (qh < qt && goal < 0) {
        int s = q[qh++], e = s / V, x = s % V;
        for (int d = 0; d < 4; d++) {
            int ne = nb[e][d];
            if (ne < 0 || fx[ne]) continue;
            int nx = ne == x ? e : x, ns = ne * V + nx;
            if (stamp[ns] == cur_stamp) continue;
            stamp[ns] = cur_stamp; par[ns] = s; pdir[ns] = (uint8_t)d; q[qt++] = ns;
            if (nx == p) { goal = ns; break; }
        }
    }
    if (goal < 0) return false;
    for (int s = goal; par[s] >= 0; s = par[s]) out += MOVEC[pdir[s]];
    reverse(out.begin(), out.end());
    return true;
}
// 空きマスだけを q へ動かす BFS
bool bfs_empty(const Board& b, const Fixed& fx, int target, string& out) {
    out.clear();
    if (b.e == target) return true;
    static array<int, MAXV> par; static array<uint8_t, MAXV> pdir; static array<int, MAXV> q;
    par.fill(-2); par[b.e] = -1;
    int qh = 0, qt = 0; q[qt++] = b.e;
    while (qh < qt) {
        int e = q[qh++];
        if (e == target) break;
        for (int d = 0; d < 4; d++) {
            int ne = nb[e][d];
            if (ne < 0 || fx[ne] || par[ne] != -2) continue;
            par[ne] = e; pdir[ne] = (uint8_t)d; q[qt++] = ne;
        }
    }
    if (par[target] == -2) return false;
    for (int s = target; par[s] >= 0; s = par[s]) out += MOVEC[pdir[s]];
    reverse(out.begin(), out.end());
    return true;
}
inline void apply_moves(Board& b, const string& s) { for (char c : s) b.move(dir_of(c)); }

// 解く手順（ステップ列）
struct Step { int kind; int p, q; };   // kind 0: 1 マス, 1: 行末 2 マス, 2: 列末 2 マス, 3: 最後の 3x3
vector<Step> steps;
vector<Fixed> fixed_before;           // 各ステップ開始時の固定マス
vector<vector<int>> lookahead;        // 各ステップ後に評価に使う「次の数マス」

void build_steps() {
    steps.clear(); fixed_before.clear(); lookahead.clear();
    Fixed fx{}; int r0 = 0, c0 = 0, h = N, w = N;
    auto add = [&](Step s, initializer_list<int> fixes) { steps.push_back(s); fixed_before.push_back(fx); for (int v : fixes) fx[v] = 1; };
    while (h > 3 || w > 3) {
        if (h > 3 && (h >= w || w <= 3)) {
            for (int c = c0; c <= N - 3; c++) add({0, rc(r0, c), -1}, {rc(r0, c)});
            add({1, rc(r0, N - 2), rc(r0, N - 1)}, {rc(r0, N - 2), rc(r0, N - 1)});
            r0++; h--;
        } else {
            for (int r = r0; r <= N - 3; r++) add({0, rc(r, c0), -1}, {rc(r, c0)});
            add({2, rc(N - 2, c0), rc(N - 1, c0)}, {rc(N - 2, c0), rc(N - 1, c0)});
            c0++; w--;
        }
    }
    add({3, -1, -1}, {});
    // 先読み用: ステップ s の後に来るマス（最大 3 つ）
    vector<int> order;
    for (auto& s : steps) { if (s.kind == 0) order.push_back(s.p); else if (s.kind <= 2) { order.push_back(s.p); order.push_back(s.q); } }
    int pos = 0;
    for (auto& s : steps) {
        pos += (s.kind == 0) ? 1 : (s.kind <= 2 ? 2 : 0);
        vector<int> la;
        for (int k = pos; k < (int)order.size() && k < pos + 3; k++) la.push_back(order[k]);
        lookahead.push_back(la);
    }
}

// 最後の 3x3: 完成図から逆向き BFS した距離表（同種タイルは区別しない）
struct Final3 {
    array<int, 9> cells;
    unordered_map<uint64_t, uint8_t> dist;
    uint64_t key(const Board& b) const { uint64_t k = 0; for (int i = 0; i < 9; i++) k |= (uint64_t)b.t[cells[i]] << (4 * i); return k; }
    void build(const array<uint8_t, MAXV>& tgt) {
        for (int i = 0; i < 9; i++) cells[i] = rc(N - 3 + i / 3, N - 3 + i % 3);
        dist.clear(); dist.reserve(200000);
        uint64_t g = 0; for (int i = 0; i < 9; i++) g |= (uint64_t)tgt[cells[i]] << (4 * i);
        vector<uint64_t> q{g}; dist[g] = 0;
        for (size_t h = 0; h < q.size(); h++) {
            uint64_t k = q[h]; int e = 0; while ((k >> (4 * e) & 15) != 0) e++;
            uint8_t dd = dist[k];
            for (int d = 0; d < 4; d++) {
                int r = e / 3 + DI[d], c = e % 3 + DJ[d];
                if (r < 0 || r > 2 || c < 0 || c > 2) continue;
                int ne = r * 3 + c; uint64_t tile = k >> (4 * ne) & 15;
                uint64_t nk = (k & ~(15ull << (4 * ne))) | (tile << (4 * e));
                if (dist.emplace(nk, dd + 1).second) q.push_back(nk);
            }
        }
    }
    // 盤面を完成まで動かす手順（到達不能なら false）
    bool solve(Board b, string& out) const {
        out.clear();
        auto it = dist.find(key(b));
        if (it == dist.end()) return false;
        int dd = it->second;
        while (dd > 0) {
            bool moved = false;
            for (int d = 0; d < 4 && !moved; d++) {
                int ne = nb[b.e][d];
                if (ne < 0 || find(cells.begin(), cells.end(), ne) == cells.end()) continue;
                Board c = b; c.move(d);
                auto jt = dist.find(key(c));
                if (jt != dist.end() && jt->second == dd - 1) { b = c; out += MOVEC[d]; dd--; moved = true; }
            }
            if (!moved) return false;
        }
        return true;
    }
};

// =====================================================================
//  3. ビームサーチで解く
// =====================================================================
struct Span { int off = 0, len = 0; };
string pool;                          // 全ての手順片を連結（Action は区間で参照）
#ifdef TUNE
inline double P(const char* k, double d) { const char* v = getenv(k); return v ? atof(v) : d; }
#else
inline double P(const char*, double d) { return d; }
#endif
int CAND = (int)P("CAND", 4);         // 1 ステップで試す同種タイル候補数
double H_W = P("HW", 1.5);            // 先読み距離の重み

int candidates(const Board& b, const Fixed& fx, int type, int p, int k, array<int, 8>& out) {
    array<pair<int, int>, MAXV> c; int n = 0;
    for (int v = 0; v < V; v++) if (!fx[v] && b.t[v] == type) c[n++] = {manh(v, p) * 4 + manh(b.e, v), v};
    int m = min(n, k);
    partial_sort(c.begin(), c.begin() + m, c.begin() + n);
    for (int i = 0; i < m; i++) out[i] = c[i].second;
    return m;
}
double heuristic(const Board& b, const Fixed& fx_after, const vector<int>& la, const array<uint8_t, MAXV>& tgt) {
    double h = 0;
    for (int p : la) {
        int best = 99;
        for (int v = 0; v < V; v++) if (!fx_after[v] && b.t[v] == tgt[p]) best = min(best, manh(v, p));
        h += best;
    }
    return h;
}

struct SolveResult { bool ok = false; string moves; };
SolveResult solve_puzzle(const array<uint8_t, MAXV>& tgt, int width, const Timer& timer, double abort_ms, BeamSearch<Board, Span>& bs) {
    static Final3 fin;
    fin.build(tgt);
    pool.clear();
    int S = (int)steps.size();
    auto expand = [&](const Board& b, int depth, auto& push) {
        const Step& st = steps[depth];
        const Fixed& fx = fixed_before[depth];
        Fixed after = depth + 1 < S ? fixed_before[depth + 1] : fx;
        string mv, mv2, mv3;
        auto emit = [&](Board nb_, const string& all) {
            if (nb_.g > T) return;
            Span sp{(int)pool.size(), (int)all.size()}; pool += all;
            double ev = nb_.g + H_W * heuristic(nb_, after, lookahead[depth], tgt);
            bool goal = depth == S - 1;
            push(nb_, sp, ev, hash_board(nb_), goal);
        };
        array<int, 8> ca, cb;
        if (st.kind == 0) {
            int n = candidates(b, fx, tgt[st.p], st.p, CAND, ca);
            for (int i = 0; i < n; i++) if (bfs_tile(b, fx, ca[i], st.p, mv)) { Board c = b; apply_moves(c, mv); emit(c, mv); }
        } else if (st.kind == 1 || st.kind == 2) {
            bool row = st.kind == 1;
            int p = st.p, q = st.q;
            int stage = row ? p + N : p + 1;         // 2 枚目を一時的に置くマス（p の下 / p の右）
            // (A) 素直に p, q の順に置けるならそれも候補
            int n = candidates(b, fx, tgt[p], p, 2, ca);
            for (int i = 0; i < n; i++) {
                if (!bfs_tile(b, fx, ca[i], p, mv)) continue;
                Board c = b; apply_moves(c, mv);
                Fixed f1 = fx; f1[p] = 1;
                array<int, 8> cq; int m = candidates(c, f1, tgt[q], q, 1, cq);
                if (m && bfs_tile(c, f1, cq[0], q, mv2)) { Board d2 = c; apply_moves(d2, mv2); emit(d2, mv + mv2); }
            }
            // (B) 定石: q 用のタイルを p に、p 用のタイルを stage に置き、空きを q に回して 2 手で回す
            int nbq = candidates(b, fx, tgt[q], p, 2, cb);
            for (int i = 0; i < nbq; i++) {
                if (!bfs_tile(b, fx, cb[i], p, mv)) continue;
                Board c = b; apply_moves(c, mv);
                Fixed f1 = fx; f1[p] = 1;
                int na = candidates(c, f1, tgt[p], stage, 2, ca);
                for (int j = 0; j < na; j++) {
                    if (!bfs_tile(c, f1, ca[j], stage, mv2)) continue;
                    Board d2 = c; apply_moves(d2, mv2);
                    Fixed f2 = f1; f2[stage] = 1;
                    if (!bfs_empty(d2, f2, q, mv3)) continue;
                    Board d3 = d2; apply_moves(d3, mv3);
                    string tail = row ? "LD" : "UR";
                    apply_moves(d3, tail);
                    emit(d3, mv + mv2 + mv3 + tail);
                }
            }
        } else {
            if (fin.solve(b, mv)) { Board c = b; apply_moves(c, mv); emit(c, mv); }
        }
    };
    bool found = false;
    Board init = init_board; init.g = 0;
    auto acts = bs.run(init, S, width, expand, found, &timer, abort_ms);
    SolveResult r;
    if (!found) return r;
    for (auto& a : acts) r.moves += pool.substr(a.off, a.len);
    r.ok = true;
    return r;
}

int main(int argc, char** argv) {
    Timer timer;
    const double TIME_LIMIT_MS = 2600;   // 制限 3 秒。システムテストは数 % 遅いことがある
    if (!(cin >> N >> T)) {
        uint64_t seed = argc >= 2 ? strtoull(argv[1], nullptr, 10) : 0;
        N = (int)(seed % 5) + 6; V = N * N;
        for (int v = 0; v < V; v++) for (int d = 0; d < 4; d++) {
            int i = v / N + DI[d], j = v % N + DJ[d];
            nb[v][d] = (i < 0 || i >= N || j < 0 || j >= N) ? -1 : rc(i, j);
        }
        generate(seed);
        cerr << "[info] no input: generated seed=" << seed << "\n";
#ifdef TUNE
        if (getenv("DUMP")) {
            cout << N << ' ' << T << '\n';
            for (int i = 0; i < N; i++) { for (int j = 0; j < N; j++) cout << "0123456789abcdef"[init_board.t[rc(i, j)]]; cout << '\n'; }
            return 0;
        }
#endif
    } else {
        V = N * N;
        for (int v = 0; v < V; v++) for (int d = 0; d < 4; d++) {
            int i = v / N + DI[d], j = v % N + DJ[d];
            nb[v][d] = (i < 0 || i >= N || j < 0 || j >= N) ? -1 : rc(i, j);
        }
        for (int i = 0; i < N; i++) {
            string s; cin >> s;
            for (int j = 0; j < N; j++) {
                int t = isdigit(s[j]) ? s[j] - '0' : s[j] - 'a' + 10;
                init_board.t[rc(i, j)] = (uint8_t)t;
                if (t == 0) init_board.e = rc(i, j);
            }
        }
    }
    for (int v = 0; v < V; v++) given_cnt[init_board.t[v]]++;
    given_cnt[0] = 0;
    XorShift64 rng(998244353);
    for (auto& r : zob) for (auto& z : r) z = rng.next();
    for (int k = 0; k < 16; k++) for (int v = 0; v < V; v++) {
        int best = 99;
        for (int w = 0; w < V; w++) if (init_board.t[w] == k) best = min(best, manh(v, w));
        near_dist[k][v] = best;
    }
    build_steps();
    cerr << "[info] N=" << N << " T=" << T << " steps=" << steps.size() << "\n";

    string best_ans; long long best_score = score_of("");
    BeamSearch<Board, Span> bs;
    int width = 4, attempt = 0;
    double w_dist = P("WDIST", 4.0), sa_ms = P("SA0", 10) + P("SAV", 0.5) * V;   // 完成図 1 枚あたりの焼きなまし時間
    const int WMAX = (int)P("WMAX", 64);
    double last_cost_per_width = 0;
    while (true) {
        double now = timer.ms();
        if (now + sa_ms > TIME_LIMIT_MS) break;
        TreeSA sa(1000 + attempt);
        bool ok = sa.anneal(timer, now + sa_ms, w_dist);
        double t_sa = timer.ms() - now;
        if (!ok) { cerr << "[tree] attempt " << attempt << ": count mismatch (diff=" << sa.diff << ")\n"; attempt++; continue; }
        // ビーム幅: 前回の 1 幅あたりの所要時間から、残り時間に収まる範囲で広げる
        double remain = TIME_LIMIT_MS - timer.ms();
        if (last_cost_per_width > 0) width = max(1, min({width * 2, WMAX, (int)(remain * 0.45 / last_cost_per_width)}));
        double t0 = timer.ms();
        auto res = solve_puzzle(sa.m, width, timer, TIME_LIMIT_MS, bs);
        double t_solve = timer.ms() - t0;
        last_cost_per_width = t_solve / width;
        long long sc = res.ok ? score_of(res.moves) : -1;
        cerr << "[try " << attempt << "] tree_dist=" << sa.dist << " sa=" << (int)t_sa << "ms width=" << width
             << " solved=" << res.ok << " K=" << (res.ok ? (int)res.moves.size() : -1) << " score=" << sc
             << " solve=" << (int)t_solve << "ms\n";
        if (res.ok && sc > best_score) { best_score = sc; best_ans = res.moves; }
        attempt++;
    }
    cout << best_ans << "\n";
    cerr << "[result] N=" << N << " K=" << best_ans.size() << " T=" << T << " score=" << score_of(best_ans)
         << " time=" << (int)timer.ms() << "ms\n";
}
