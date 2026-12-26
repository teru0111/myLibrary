// =====================================================================
//  AHC013 "Server Room"  [C++20 / 単一ファイル]
//  ③ 局所探索テンプレート（多点スタート + 破壊と再構築）を適用
//  ---------------------------------------------------------------------
//  同種 100 台を 1 クラスタにすると 4950 点。種類の優先順に「クラスタを 1 台ずつ育てる」構成型の貪欲:
//    候補 (a) クラスタから直線で見通せる同種につなぐ（1 手）
//         (b) 間に挟まる別種（未固定・最大 2 台）を線と垂直な空きマスへどかしてつなぐ（1+台数 手）
//         (c) 未固定の同種を、クラスタを見通せる空きマスまで BFS で運んでつなぐ（距離+1 手）
//    評価 = 増えるペア数 / 手数 × (1 + ノイズ)。最良を適用して繰り返す
//    接続済みは固定（動かさない）。計画ケーブルのマスは移動先・経路から除外（交差・遮断を防ぐ）
//    出力は「移動を全部 → 接続を全部」だが、各移動時点の盤面は構築時と同じなので合法
//  仕上げに残り手数で同種の見通しペアを Kruskal 的に（短い順・別成分のみ）つなぐ
//  時間の前半: 種類順・種・ノイズを変えて多点スタート
//  時間の後半: 最良解の操作列の先頭 30〜100% だけ再生し、続きを乱択で作り直す（破壊と再構築）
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
#ifdef TUNE
inline double P(const char* k, double d) { const char* v = getenv(k); return v ? atof(v) : d; }
#else
inline double P(const char*, double d) { return d; }
#endif

// ----------------------------- Union-Find ----------------------------
//  配列版（ヒープ確保なし）。reset で必要な要素だけ初期化できる
constexpr int MAXC = 48 * 48;
struct UF {
    array<int, MAXC> p, sz;
    void reset(int n) { for (int i = 0; i < n; i++) p[i] = i, sz[i] = 1; }
    int find(int x) { while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; } return x; }
    bool unite(int a, int b) {
        a = find(a); b = find(b);
        if (a == b) return false;
        if (sz[a] < sz[b]) swap(a, b);
        p[b] = a; sz[a] += sz[b]; return true;
    }
};

// =====================================================================
//  問題固有部
// =====================================================================
int N, K, NC, LIMIT;               // NC = N*N, LIMIT = 100K（操作数の上限）
using Grid = array<uint8_t, MAXC>;
Grid init_grid;
const int DI[4] = {0, -1, 0, 1}, DJ[4] = {-1, 0, 1, 0};

struct Move { int from, to; };
struct Conn { int a, b; };

void generate(uint64_t seed) {
    mt19937_64 mt(seed);
    K = (int)(seed % 4) + 2;
    int lo = 12 + 3 * K, hi = 30 + 3 * K;   // K=2: 15..39, K=3: 18..42, ...（公式の範囲と同じ）
    N = lo + (int)(mt() % (hi - lo + 1));
    NC = N * N;
    vector<int> cells(NC, 0);
    for (int k = 0; k < K; k++) for (int i = 0; i < 100; i++) cells[k * 100 + i] = k + 1;
    shuffle(cells.begin(), cells.end(), mt);
    for (int v = 0; v < NC; v++) init_grid[v] = (uint8_t)cells[v];
}

// =====================================================================
//  構築状態: 盤面・計画済みケーブル・Union-Find・操作列
//  ・接続済みのコンピュータは「固定」（動かすとケーブルがずれる）
//  ・移動は全て接続より前に出力されるが、各移動の時点の盤面は構築時と同じなので合法
//  ・計画ケーブルのマスには最終的にコンピュータを置けない → 移動先・経路から除外（保守的）
// =====================================================================
struct Build {
    Grid g{};
    array<uint8_t, MAXC> cable{}, locked{};
    UF uf;
    vector<Move> moves;
    vector<Conn> conns;
    vector<pair<char, Move>> log;   // 操作の順序（'m' 移動 / 'c' 接続）。破壊と再構築の再生用
    int ops() const { return (int)(moves.size() + conns.size()); }
    void init() { g = init_grid; cable.fill(0); locked.fill(0); uf.reset(NC); moves.clear(); conns.clear(); log.clear(); }
    void move(int a, int b) { g[b] = g[a]; g[a] = 0; moves.push_back({a, b}); log.push_back({'m', {a, b}}); }
    void connect(int a, int b) {
        log.push_back({'c', {a, b}});
        if (a > b) swap(a, b);
        int step = (b - a < N && a / N == b / N) ? 1 : N;
        for (int x = a + step; x < b; x += step) cable[x] = 1;
        locked[a] = locked[b] = 1; uf.unite(a, b); conns.push_back({a, b});
    }
    long long score() {
        static array<array<int, 6>, MAXC> cnt;
        for (int v = 0; v < NC; v++) if (g[v]) cnt[uf.find(v)] = {};
        for (int v = 0; v < NC; v++) if (g[v]) cnt[uf.find(v)][g[v]]++;
        long long s = 0;
        for (int v = 0; v < NC; v++) if (g[v] && uf.find(v) == v) {
            long long tot = 0, same = 0;
            for (int t = 1; t <= K; t++) { tot += cnt[v][t]; same += (long long)cnt[v][t] * (cnt[v][t] - 1) / 2; }
            s += same - (tot * (tot - 1) / 2 - same);
        }
        return s;
    }
};

inline bool inside(int i, int j) { return i >= 0 && i < N && j >= 0 && j < N; }

// ------------------------ クラスタを 1 台ずつ育てる ------------------------
//  候補 (a) 直接見通せる / (b) 間の別種を最大 2 台、横へ 1 マスどかす / (c) 同種を運んでくる
//  評価 = 増えるペア数 / 手数 × (1 + ノイズ)。最良を 1 つ適用して true
struct GrowParams { double noise; int max_cost; };
bool grow_step(Build& B, int t, int root, int budget, XorShift64& rng, const GrowParams& gp) {
    int R = B.uf.find(root);
    long long csz = B.uf.sz[R];
    struct Cand { double val; int kind; int c, x, cost; array<pair<int, int>, 2> bl; int nbl; };
    Cand best{-1, 0, 0, 0, 0, {}, 0};
    auto consider = [&](Cand cd, long long gain) {
        if (B.ops() + cd.cost > budget || cd.cost > gp.max_cost) return;
        cd.val = (double)gain / cd.cost * (1.0 + gp.noise * rng.next_double());
        if (cd.val > best.val) best = cd;
    };
    static array<int, MAXC> owner, dist, par;
    static vector<int> q;
    owner.fill(-1);
    q.clear();
    for (int c = 0; c < NC; c++) {
        if (B.g[c] != t || B.uf.find(c) != R) continue;
        int ci = c / N, cj = c % N;
        for (int d = 0; d < 4; d++) {
            int bl[2], nbl = 0;
            bool clear = true;   // ここまで障害物なし（(c) の到着マス判定用）
            for (int i = ci + DI[d], j = cj + DJ[d]; inside(i, j); i += DI[d], j += DJ[d]) {
                int x = i * N + j;
                if (B.cable[x]) break;
                if (!B.g[x]) {
                    if (clear && owner[x] < 0) { owner[x] = c; q.push_back(x); }
                    continue;
                }
                clear = false;
                if (B.g[x] == t) {
                    if (B.uf.find(x) == R) break;
                    // (a)/(b): 障害物をそれぞれ線と垂直な空きマスへ
                    Cand cd{0, 0, c, x, 1 + nbl, {}, nbl};
                    bool ok = true;
                    for (int k = 0; k < nbl && ok; k++) {
                        int bi = bl[k] / N, bj = bl[k] % N, dest = -1;
                        for (int dd : {(d + 1) % 4, (d + 3) % 4}) {
                            int ni = bi + DI[dd], nj = bj + DJ[dd];
                            if (!inside(ni, nj)) continue;
                            int y = ni * N + nj;
                            if (B.g[y] || B.cable[y] || (k == 1 && cd.bl[0].second == y)) continue;
                            dest = y; break;
                        }
                        if (dest < 0) ok = false; else cd.bl[k] = {bl[k], dest};
                    }
                    if (ok) consider(cd, csz * B.uf.sz[B.uf.find(x)]);
                    break;
                }
                if (B.locked[x] || nbl >= 2) break;
                bl[nbl++] = x;
            }
        }
    }
    // (c): 到着マス（クラスタを見通せる空きマス）から BFS し、隣にいる未固定の同種を運ぶ
    static array<int, MAXC> vis; static int stamp = 0;
    stamp++;
    for (int x : q) dist[x] = 0, par[x] = -1, vis[x] = stamp;
    for (size_t h = 0; h < q.size(); h++) {
        int y = q[h];
        if (dist[y] + 2 > gp.max_cost) continue;
        int yi = y / N, yj = y % N;
        for (int d = 0; d < 4; d++) {
            int ni = yi + DI[d], nj = yj + DJ[d];
            if (!inside(ni, nj)) continue;
            int z = ni * N + nj;
            if (B.g[z]) {
                if (B.g[z] == t && !B.locked[z] && B.uf.find(z) != R) {
                    Cand cd{0, 1, -1, z, dist[y] + 2, {{{y, 0}, {0, 0}}}, 0};
                    consider(cd, csz);
                }
                continue;
            }
            if (B.cable[z] || vis[z] == stamp) continue;
            vis[z] = stamp; dist[z] = dist[y] + 1; par[z] = y; q.push_back(z);
        }
    }
    if (best.val < 0) return false;
    if (best.kind == 0) {
        for (int k = 0; k < best.nbl; k++) B.move(best.bl[k].first, best.bl[k].second);
        B.connect(best.c, best.x);
    } else {
        // z を y へ入れ、親をたどって到着マスへ
        int z = best.x, y = best.bl[0].first;
        B.move(z, y);
        while (par[y] >= 0) { B.move(y, par[y]); y = par[y]; }
        B.connect(owner[y], y);
    }
    return true;
}

// ---------------- 仕上げ: 残りの手数で同種の見通しペアを Kruskal 的につなぐ ----------------
void kruskal_pass(Build& B, const array<int, 6>& prio) {
    static vector<array<int, 3>> es; es.clear();
    for (int v = 0; v < NC; v++) {
        if (!B.g[v]) continue;
        int i = v / N, j = v % N;
        for (int d : {2, 3}) {
            for (int ni = i + DI[d], nj = j + DJ[d]; inside(ni, nj); ni += DI[d], nj += DJ[d]) {
                int u = ni * N + nj;
                if (B.cable[u]) break;
                if (!B.g[u]) continue;
                if (B.g[u] == B.g[v]) es.push_back({prio[B.g[v]] * 1000 + abs(ni - i) + abs(nj - j), v, u});
                break;
            }
        }
    }
    sort(es.begin(), es.end());
    for (auto& [key, a, b] : es) {
        if (B.ops() >= LIMIT) break;
        if (B.uf.find(a) == B.uf.find(b)) continue;
        int step = (b - a < N && a / N == b / N) ? 1 : N;
        bool ok = true;
        for (int x = a + step; x < b; x += step) if (B.cable[x] || B.g[x]) { ok = false; break; }
        if (ok) B.connect(a, b);
    }
}

// =====================================================================
//  1 回の構築（多点スタートの 1 本）
// =====================================================================
struct Result {
    long long score = -1; vector<Move> moves; vector<Conn> conns;
    vector<pair<char, Move>> log; vector<int> order, seeds;   // 再構築用
};

// keep >= 0 なら base の操作列の先頭 keep 個を再生してから続きを作る（破壊と再構築）
Result construct(XorShift64& rng, const Result* base = nullptr, int keep = 0) {
    static Build B;
    B.init();
    vector<int> order(K), seeds(K, -1);
    if (base) { order = base->order; seeds = base->seeds; }
    else {
        iota(order.begin(), order.end(), 1);
        for (int i = K - 1; i > 0; i--) swap(order[i], order[rng.next_int(i + 1)]);
    }
    if (base) for (int k = 0; k < keep; k++) {
        auto [op, m] = base->log[k];
        if (op == 'm') B.move(m.from, m.to); else B.connect(m.from, m.to);
    }
    array<int, 6> prio{};
    for (int r = 0; r < K; r++) prio[order[r]] = r;
    GrowParams gp{P("NOISE", 0.5), (int)P("MAXCOST", 16)};
    double share0 = P("SHARE0", 0.7);    // 最優先の種類に使ってよい手数の割合
    for (int r = 0; r < K; r++) {
        int t = order[r];
        int seed = seeds[r];
        if (seed >= 0 && !(B.locked[seed] && B.g[seed] == t)) seed = -1;   // 再生範囲より後で選ばれた種は選び直す
        if (seed < 0) {
            // 種: 同種の見通しが多いものを乱択で
            int bestv = -1;
            for (int v = 0; v < NC; v++) {
                if (B.g[v] != t || B.locked[v]) continue;
                int sc = 0;
                for (int d = 0; d < 4; d++)
                    for (int i = v / N + DI[d], j = v % N + DJ[d]; inside(i, j); i += DI[d], j += DJ[d]) {
                        int x = i * N + j; if (!B.g[x]) continue; if (B.g[x] == t) sc++; break;
                    }
                sc = sc * 16 + (int)rng.next_int(16);
                if (sc > bestv) { bestv = sc; seed = v; }
            }
        }
        if (seed < 0) continue;
        seeds[r] = seed;
        int budget = r == 0 ? (int)(LIMIT * share0) : LIMIT;
        while (B.ops() < budget && grow_step(B, t, seed, budget, rng, gp)) {}
    }
    kruskal_pass(B, prio);
    return {B.score(), B.moves, B.conns, B.log, order, seeds};
}

// 出力の正当性を独立に検証してスコアを返す
long long verify(const vector<Move>& mv, const vector<Conn>& cn) {
    if ((int)(mv.size() + cn.size()) > LIMIT) return -1;
    Grid g = init_grid;
    for (auto [a, b] : mv) {
        if (!g[a] || g[b] || abs(a / N - b / N) + abs(a % N - b % N) != 1) return -2;
        g[b] = g[a]; g[a] = 0;
    }
    array<uint8_t, MAXC> cable{}; UF uf; uf.reset(NC);
    set<pair<int, int>> used;
    for (auto [a, b] : cn) {
        if (a > b) swap(a, b);
        if (!g[a] || !g[b] || a == b || !used.insert({a, b}).second) return -3;
        bool row = a / N == b / N; if (!row && a % N != b % N) return -4;
        int step = row ? 1 : N;
        for (int x = a + step; x < b; x += step) if (g[x] || cable[x]) return -5;
        for (int x = a + step; x < b; x += step) cable[x] = 1;
        uf.unite(a, b);
    }
    // ペアごとの ±1 を種類別のクラスタ集計で計算
    map<int, array<long long, 6>> cl;
    for (int v = 0; v < NC; v++) if (g[v]) cl[uf.find(v)][g[v]]++;
    long long s = 0;
    for (auto& [r, c] : cl) {
        long long tot = 0, same = 0;
        for (int t = 1; t <= K; t++) { tot += c[t]; same += c[t] * (c[t] - 1) / 2; }
        s += same - (tot * (tot - 1) / 2 - same);
    }
    return max(0LL, s);
}

int main(int argc, char** argv) {
    Timer timer;
    const double TIME_LIMIT_MS = P("TL", 2700);   // 制限 3 秒。システムテストは数 % 遅いことがある
    if (!(cin >> N >> K)) {
        generate(argc >= 2 ? strtoull(argv[1], nullptr, 10) : 0);
        cerr << "[info] no input: generated\n";
#ifdef TUNE
        if (getenv("DUMP")) {
            cout << N << ' ' << K << '\n';
            for (int i = 0; i < N; i++) { for (int j = 0; j < N; j++) cout << (int)init_grid[i * N + j]; cout << '\n'; }
            return 0;
        }
#endif
    } else {
        NC = N * N;
        for (int i = 0; i < N; i++) { string s; cin >> s; for (int j = 0; j < N; j++) init_grid[i * N + j] = (uint8_t)(s[j] - '0'); }
    }
    LIMIT = 100 * K;
    cerr << "[info] N=" << N << " K=" << K << " density=" << fixed << setprecision(2) << 100.0 * K / (N * N) << "\n";

    Result best; int starts = 0, lns_iter = 0, lns_acc = 0;
    XorShift64 rng(20261205);
    const double MS_SHARE = P("MSSHARE", 0.5);   // 多点スタートに使う時間の割合（残りは破壊と再構築）
    double t_first = 0;
    while (true) {
        double t0 = timer.ms();
        if (starts > 0 && t0 + t_first * 1.5 > TIME_LIMIT_MS * MS_SHARE) break;
        Result r = construct(rng);
        if (starts == 0) t_first = timer.ms() - t0;
        if (r.score > best.score) {
            best = r;
            cerr << "[start " << starts << "] score=" << r.score << " moves=" << r.moves.size() << " conns=" << r.conns.size()
                 << " time=" << (int)timer.ms() << "ms\n";
        }
        starts++;
    }
    long long ms_best = best.score;
    // 破壊と再構築: 最良解の操作列の先頭 keep 個だけ残して作り直す。同点以上なら採用
    while (timer.ms() + t_first * 1.5 < TIME_LIMIT_MS) {
        int L = (int)best.log.size();
        int keep = (int)(L * (0.3 + 0.7 * rng.next_double()));
        Result r = construct(rng, &best, keep);
        lns_iter++;
        if (r.score >= best.score) { if (r.score > best.score) lns_acc++; best = r; }
    }
    cerr << "[lns] multistart_best=" << ms_best << " -> " << best.score << " iters=" << lns_iter << " improved=" << lns_acc << "\n";
    long long sc = verify(best.moves, best.conns);
    if (sc < 0) {   // 万一の不正は「移動なし・接続なし」に落とす
        cerr << "[ERR] verify failed: " << sc << "\n";
        best.moves.clear(); best.conns.clear(); sc = 0;
    }
    auto& conns = best.conns;
    cout << best.moves.size() << "\n";
    for (auto [a, b] : best.moves) cout << a / N << ' ' << a % N << ' ' << b / N << ' ' << b % N << "\n";
    cout << conns.size() << "\n";
    for (auto [a, b] : conns) cout << a / N << ' ' << a % N << ' ' << b / N << ' ' << b % N << "\n";
    cerr << "[result] N=" << N << " K=" << K << " score=" << sc << " moves=" << best.moves.size()
         << " conns=" << conns.size() << " starts=" << starts << " lns=" << lns_iter << " time=" << (int)timer.ms() << "ms\n";
}
