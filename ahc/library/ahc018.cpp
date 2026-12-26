// =====================================================================
//  AHC018 "Excavation"  [C++20 / 単一ファイル]
//  ---------------------------------------------------------------------
//  グラフ: 水源・家・格子点（間隔 D=20、行は D/2 おきで奇数行を D/2 ずらす。縦横 D と斜め (D/2, ±D/2) の辺）
//  見積り: マスごとに掘った累積だけを持つ（割れたマスは硬さの範囲 [lo, hi]）。周りからの補間はしない
//          割れていないマスは「掘っていなければ楽観的、掘っても割れないほど急に悲観的」な式で見積もる
//  辺の費用: 間の割れていないマス数 × (C + 両端の見積りの平均) + 行き先が割れていなければ (C + 見積り) + C
//  反復  : 水の来ているノードから未着の家への最短路（多始点ダイクストラ）を求め、経路上の割れていないノードのうち
//          打撃回数の最も少ないものを 1 回だけ叩いて（パワー C + 50）、引き直す。
//          経路上のノードが全部割れたら、間のマスを水側から順に割る（直前のマスの硬さ 7 割 + 両端の線形補間 3 割で見積もる）
//  掘り方: 間のマスは「打撃回数 × C + 打ち過ぎ」の釣り合いでパワーを選ぶ。C ≥ 64 では、硬さを見積りの周りの
//          対数正規分布と見て、期待費用 E[打撃回数]·(C + p) が最小の p を選ぶ
//  参考  : AHC018 1 位（Psyho 氏）の方針（thun-c 氏の解説記事）を、このライブラリの部品で再構成した
//  モード: 入力が空 → 問題文の手順で生成したケースと模擬ジャッジ（seed = 引数）。入力あり → 本番の対話（flush）
//  cerr  : [breakdown] 掘ったマスの真の硬さの合計・打ち過ぎ・C × 打撃回数・水路にならなかった掘削（模擬時のみ）
//          [result] cost（= 消費体力）、oracle（真の硬さを知っていた場合の貪欲な理想コスト）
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

constexpr int N = 200, NN = N * N;
int W, K, C;
vector<int> sources, houses;
const int DI[4] = {-1, 1, 0, 0}, DJ[4] = {0, 0, -1, 1};

// =====================================================================
//  模擬ジャッジ（入力生成込み）
// =====================================================================
struct Perlin {   // 2 次元パーリンノイズ（格子点にランダム勾配）
    array<int, 512> perm; array<double, 256> gx, gy;
    explicit Perlin(uint64_t seed) {
        mt19937_64 mt(seed);
        vector<int> p(256); iota(p.begin(), p.end(), 0); shuffle(p.begin(), p.end(), mt);
        for (int i = 0; i < 512; i++) perm[i] = p[i & 255];
        uniform_real_distribution<double> u(0, 2 * M_PI);
        for (int i = 0; i < 256; i++) { double a = u(mt); gx[i] = cos(a); gy[i] = sin(a); }
    }
    static double fade(double t) { return t * t * t * (t * (t * 6 - 15) + 10); }
    double grad(int ix, int iy, double dx, double dy) const { int h = perm[(perm[ix & 255] + iy) & 511] & 255; return gx[h] * dx + gy[h] * dy; }
    double operator()(double x, double y) const {
        int x0 = (int)floor(x), y0 = (int)floor(y); double fx = x - x0, fy = y - y0;
        double u = fade(fx), v = fade(fy);
        double a = grad(x0, y0, fx, fy), b = grad(x0 + 1, y0, fx - 1, fy);
        double c = grad(x0, y0 + 1, fx, fy - 1), d = grad(x0 + 1, y0 + 1, fx - 1, fy - 1);
        return (a + (b - a) * u) + ((c + (d - c) * u) - (a + (b - a) * u)) * v;
    }
};
struct LocalJudge {
    vector<int> S, rem;
    vector<char> broken;
    long long total = 0;
    void generate(uint64_t seed) {
        mt19937_64 mt(seed);
        auto ur = [&](double a, double b) { return uniform_real_distribution<double>(a, b)(mt); };
        double f0 = ur(2, 8), f1 = ur(10, 20), dy0 = ur(0, 1), dy1 = ur(0, 1), dx0 = ur(0, 1), dx1 = ur(0, 1);
        Perlin n0(mt()), n1(mt());
        vector<double> a(NN), b(NN);
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
            a[i * N + j] = n0(f0 * i / N + dy0, f0 * j / N + dx0);
            b[i * N + j] = n1(f1 * i / N + dy1, f1 * j / N + dx1);
        }
        // 2 次元・単位勾配のパーリンノイズの理論上の範囲 ±√2/2 を [-1, 1] に合わせる
        for (auto& x : a) x *= M_SQRT2;
        for (auto& x : b) x *= M_SQRT2;
        double p = ur(2, 4);
        vector<double> s(NN);
        for (int v = 0; v < NN; v++) { double x = a[v] + 0.2 * b[v]; s[v] = pow(1 / (1 + exp(-3 * (x - 0.25))), p); }
        auto [mn, mx] = minmax_element(s.begin(), s.end()); double lo = *mn, hi = *mx;
        S.resize(NN);
        for (int v = 0; v < NN; v++) S[v] = (int)llround(10 + (s[v] - lo) / (hi - lo) * 4990);
        W = 1 + (int)(mt() % 4); K = 1 + (int)(mt() % 10); C = 1 << (int)(mt() % 8);
        // 配置: 硬さの逆数に比例した確率で選び、最小距離を満たさなければやり直す
        vector<double> cum(NN); double acc = 0;
        for (int v = 0; v < NN; v++) { acc += 1.0 / S[v]; cum[v] = acc; }
        int md = (int)llround(400.0 / (W + K));
        while (true) {
            vector<int> pts;
            for (int k = 0; k < W + K; k++) pts.push_back((int)(lower_bound(cum.begin(), cum.end(), ur(0, acc)) - cum.begin()));
            bool ok = true;
            for (int x = 0; x < W + K && ok; x++) for (int y = x + 1; y < W + K; y++)
                if (abs(pts[x] / N - pts[y] / N) + abs(pts[x] % N - pts[y] % N) < md) { ok = false; break; }
            if (!ok) continue;
            sources.assign(pts.begin(), pts.begin() + W); houses.assign(pts.begin() + W, pts.end());
            break;
        }
        rem = S; broken.assign(NN, 0);
    }
    // 掘削: 0 = 割れず, 1 = 割れた, 2 = 全家に水
    int dig(int v, int pw) {
        if (broken[v] || pw < 1 || pw > 5000) return -1;
        total += C + pw; rem[v] -= pw;
        if (rem[v] > 0) return 0;
        broken[v] = 1;
        // 全家に水が来たか（水源から割れたマスをたどる）
        vector<char> vis(NN, 0); vector<int> q;
        for (int s : sources) if (broken[s]) { vis[s] = 1; q.push_back(s); }
        for (size_t h = 0; h < q.size(); h++) {
            int u = q[h];
            for (int d = 0; d < 4; d++) {
                int i = u / N + DI[d], j = u % N + DJ[d];
                if (i < 0 || i >= N || j < 0 || j >= N) continue;
                int w = i * N + j; if (broken[w] && !vis[w]) { vis[w] = 1; q.push_back(w); }
            }
        }
        for (int h : houses) if (!vis[h]) return 1;
        return 2;
    }
};

// =====================================================================
//  解法
// =====================================================================
bool LOCAL = false;
LocalJudge judge;
bool finished = false;
long long spent = 0;
int calls = 0;
vector<char> crushed(NN, 0), watered(NN, 0);
vector<int> cumv(NN, 0), lastp(NN, 0), nhit(NN, 0);
// 硬さの範囲: 割れたマスは [lo, hi]（lo = 最後の一撃の前の累積 + 1, hi = 累積）、割れていないマスは hi = 累積（下限）
inline int lo_of(int v) { return cumv[v] - lastp[v] + 1; }

void flood_from(int v) {
    bool adj = find(sources.begin(), sources.end(), v) != sources.end();
    for (int d = 0; d < 4 && !adj; d++) {
        int i = v / N + DI[d], j = v % N + DJ[d];
        if (i >= 0 && i < N && j >= 0 && j < N && watered[i * N + j]) adj = true;
    }
    if (!adj) return;
    vector<int> q{v}; watered[v] = 1;
    for (size_t h = 0; h < q.size(); h++) {
        int u = q[h];
        for (int d = 0; d < 4; d++) {
            int i = u / N + DI[d], j = u % N + DJ[d];
            if (i < 0 || i >= N || j < 0 || j >= N) continue;
            int w = i * N + j; if (crushed[w] && !watered[w]) { watered[w] = 1; q.push_back(w); }
        }
    }
}
bool hit(int v, int pw) {
    pw = clamp(pw, 1, 5000);
    int r;
    if (LOCAL) r = judge.dig(v, pw);
    else { cout << v / N << ' ' << v % N << ' ' << pw << '\n' << flush; cin >> r; }
    calls++; spent += C + pw;
    cumv[v] += pw; lastp[v] = pw; nhit[v]++;
    if (r < 0) { cerr << "[ERR] invalid dig\n"; exit(0); }
    if (r >= 1) { crushed[v] = 1; flood_from(v); }
    if (r == 2) finished = true;
    return r >= 1;
}

// ------------------------------ パラメータ ------------------------------
double LC;   // log2(C)
double A_UNB, B_UNB, OFS_UNB, OFS_BRK, W_WASTE, P0A, P0B, GROWV;
int D;
void set_params() {
    LC = log2((double)C);
    A_UNB = P("A_UNB", 85); B_UNB = P("B_UNB", 4); OFS_UNB = P("OFS_UNB", 220) + P("OFS_UNBC", 0.0) * (LC - 3.5);
    OFS_BRK = P("OFS_BRK", 10);
    W_WASTE = P("W_WASTE", 0.5) * (1 + P("W_WASTE_C", 0.0) * LC);   // 打ち過ぎ 1 あたりの重み
    P0A = P("P0A", 1.0) + P("P0AC", 0.0) * (LC - 3.5); P0B = P("P0B", 50); GROWV = P("GROWV", 0.0);
    D = 2 * (int)llround(0.5 * (P("D", 20) + P("DC", 0.0) * (LC - 3.5)));   // 偶数に丸める
}
// マスの見積り硬さ
//   割れたマス: 範囲 [lo, hi] の中央 + OFS_BRK
//   割れていないマス: 累積 h に対し h·(A − B·log2 C) / ((ln(h+1))² + 1) + OFS_UNB
//     掘っていないうちは OFS_UNB（楽観的なので試し掘りに行く）。掘っても割れないほど見積りが急に上がり、避けるようになる
inline double value_of(int v) {
    if (crushed[v]) return 0.5 * (lo_of(v) + cumv[v]) + OFS_BRK;
    double h = cumv[v], l = log(h + 1);
    return floor(h * (A_UNB - B_UNB * LC) / (l * l + 1)) + OFS_UNB;
}
// 残り e を割るパワー: 打撃回数 × C + 打ち過ぎ × 重み を最小にする
int best_power(double e) {
    e = max(e, 1.0);
    int best = 1; double bw = 1e18;
    for (int p = 1; p <= 1001; p += (p < 50 ? 1 : 5)) {
        double w = ceil(e / p) * C + (p * ceil(e / p) - e + p * 0.5) * 0.5 * W_WASTE;
        if (w < bw) { bw = w; best = p; }
    }
    return best;
}

// ------------------------------ グラフ ------------------------------
struct Node { int cell; };
vector<Node> nodes;
vector<vector<int>> nadj;
vector<vector<vector<int>>> ecells;   // ecells[a][k] = nadj[a][k] へ向かう間のマス（両端を除く）
void cells_between(int u, int v, vector<int>& out) {
    out.clear();
    int i0 = u / N, j0 = u % N, i1 = v / N, j1 = v % N;
    int di = i1 - i0, dj = j1 - j0, L = abs(di) + abs(dj);
    int ci = i0, cj = j0;
    for (int t = 1; t < L; t++) {
        double want_i = (double)abs(di) * t / L;
        if ((abs(ci - i0) < want_i - 1e-9 && ci != i1) || cj == j1) ci += (di > 0 ? 1 : -1); else cj += (dj > 0 ? 1 : -1);
        out.push_back(ci * N + cj);
    }
}
void build_graph() {
    for (int s : sources) nodes.push_back({s});
    for (int h : houses) nodes.push_back({h});
    const int H = D / 2;
    // 格子点: 行は H おき、奇数行は H ずらす（斜めの辺 (H, ±H) が張れる配置）
    for (int r = 0; r * H + H / 2 < N; r++) for (int j = (r % 2) * H + H / 2; j < N; j += D) {
        int i = r * H + H / 2; nodes.push_back({i * N + j});
    }
    int V = (int)nodes.size();
    nadj.assign(V, {}); ecells.assign(V, {});
    auto link = [&](int a, int b) {
        vector<int> t;
        cells_between(nodes[a].cell, nodes[b].cell, t); nadj[a].push_back(b); ecells[a].push_back(t);
        cells_between(nodes[b].cell, nodes[a].cell, t); nadj[b].push_back(a); ecells[b].push_back(t);
    };
    const int base = W + K;
    for (int a = base; a < V; a++) for (int b = a + 1; b < V; b++) {
        int di = nodes[b].cell / N - nodes[a].cell / N, dj = nodes[b].cell % N - nodes[a].cell % N;
        if ((di == 0 && abs(dj) == D) || (dj == 0 && abs(di) == D) || (abs(di) == H && abs(dj) == H)) link(a, b);
    }
    // 水源・家は、マンハッタン距離 RLINK 以内の格子点・水源・家とつなぐ
    const int RLINK = (int)P("RLINK", 1.0 * D);
    for (int a = 0; a < base; a++) for (int b = 0; b < V; b++) {
        if (b == a || (b < base && b < a)) continue;
        int dd = abs(nodes[a].cell / N - nodes[b].cell / N) + abs(nodes[a].cell % N - nodes[b].cell % N);
        if (dd <= RLINK && dd > 0) link(a, b);
    }
    // 孤立した水源・家があれば最も近い格子点へ
    for (int a = 0; a < base; a++) if (nadj[a].empty()) {
        int bb = -1, bd = INT_MAX;
        for (int b = base; b < V; b++) { int dd = abs(nodes[a].cell / N - nodes[b].cell / N) + abs(nodes[a].cell % N - nodes[b].cell % N); if (dd < bd) { bd = dd; bb = b; } }
        link(a, bb);
    }
}

// ------------------------------ 掘る ------------------------------
// 格子点・水源・家の試し掘り 1 回（割れるまで一気には掘らない）
void probe_once(int v) {
    int pw = (int)max(P0A * C + P0B, cumv[v] * GROWV);
    hit(v, pw);
}
// 間のマスを割り切る。硬さ S は見積り est を中心に対数正規（幅 SIG）と見て、既に掘った量 cum で条件付け、
// 「同じパワー p で割れるまで叩く」ときの期待費用 E[⌈(S − cum)/p⌉]·(C + p) が最小の p を選ぶ
//   （費用 = 打撃回数 × (C + p)。打撃回数を減らす得と打ち過ぎの損の釣り合い）
double ZQ[15];
vector<int> PGRID;
void init_power_model() {
    for (int k = 0; k < 15; k++) {   // 標準正規の分位点（二分法）
        double q = (k + 0.5) / 15, lo = -6, hi = 6;
        for (int it = 0; it < 60; it++) { double m = 0.5 * (lo + hi); (0.5 * erfc(-m / M_SQRT2) < q ? lo : hi) = m; }
        ZQ[k] = 0.5 * (lo + hi);
    }
    for (double x = 1; x <= 5000; x *= 1.06) if (PGRID.empty() || (int)x != PGRID.back()) PGRID.push_back((int)x);
}
int best_power_dist(double est, int cum, double sig) {
    double S[15]; int n = 0;
    for (int k = 0; k < 15; k++) { double s = est * exp(sig * ZQ[k]); if (s > cum) S[n++] = s; }
    if (n == 0) { double g = P("RE_GROW", 1.3); for (int k = 0; k < 15; k++) S[n++] = cum * (1 + (g - 1) * (k + 1) / 8.0); }
    int best = 1; double bc = 1e18;
    for (int p : PGRID) {
        double c = 0;
        for (int k = 0; k < n; k++) c += ceil((S[k] - cum) / p);
        c = c / n * (C + p);
        if (c < bc) { bc = c; best = p; }
    }
    return best;
}
void dig_through(int v, double est) {
    static const double SIG = P("SIG", 0.15);
    static const double PM_C = P("PM_C", 64);
    while (!crushed[v] && !finished) {
        if (C >= PM_C) hit(v, best_power_dist(est, cumv[v], SIG));
        else {
            double e = est;
            if (cumv[v] > 0) e = max(est, cumv[v] * P("RE_GROW", 1.3));
            hit(v, best_power(e - cumv[v]));
        }
    }
}

// =====================================================================
int main(int argc, char** argv) {
    Timer timer;
    int n_;
    if (!(cin >> n_ >> W >> K >> C)) {
        LOCAL = true; judge.generate(argc >= 2 ? strtoull(argv[1], nullptr, 10) : 0);
        cerr << "[info] no input: generated\n";
    } else {
        for (int k = 0; k < W; k++) { int a, b; cin >> a >> b; sources.push_back(a * N + b); }
        for (int k = 0; k < K; k++) { int a, b; cin >> a >> b; houses.push_back(a * N + b); }
    }
    cerr << "[info] W=" << W << " K=" << K << " C=" << C << "\n";
    set_params(); init_power_model();
    build_graph();
    const int V = (int)nodes.size();
    cerr << "[info] nodes=" << V << " D=" << D << "\n";

    int probes = 0, rounds = 0;
    vector<double> dist(V); vector<int> par(V), pare(V);
    while (!finished) {
        rounds++;
        // 多始点ダイクストラ: 水の来ているノードは 0、未着の水源はそのマスの見積り
        fill(dist.begin(), dist.end(), 1e18); fill(par.begin(), par.end(), -1);
        priority_queue<pair<double, int>, vector<pair<double, int>>, greater<>> pq;
        for (int k = 0; k < V; k++) if (watered[nodes[k].cell]) { dist[k] = 0; pq.push({0, k}); }
        for (int k = 0; k < W; k++) if (!watered[nodes[k].cell]) {
            int v = nodes[k].cell;
            dist[k] = crushed[v] ? 0 : value_of(v) + 2 * C; pq.push({dist[k], k});
        }
        while (!pq.empty()) {
            auto [du, u] = pq.top(); pq.pop();
            if (du > dist[u]) continue;
            const double vu = value_of(nodes[u].cell);
            for (size_t e = 0; e < nadj[u].size(); e++) {
                int w = nadj[u][e], cw = nodes[w].cell;
                if (watered[cw]) continue;
                const double vw = value_of(cw), avg = 0.5 * (vu + vw);
                int unc = 0;
                for (int c : ecells[u][e]) unc += !crushed[c];
                double c = unc * (C + avg) + (crushed[cw] ? 0 : (C + vw) + C);
                if (du + c < dist[w]) { dist[w] = du + c; par[w] = u; pare[w] = (int)e; pq.push({dist[w], w}); }
            }
        }
        int target = -1;
        for (int k = W; k < W + K; k++) if (!watered[nodes[k].cell] && (target < 0 || dist[k] < dist[target])) target = k;
        if (target < 0) break;
        vector<int> path;
        for (int x = target; x >= 0; x = par[x]) path.push_back(x);
        reverse(path.begin(), path.end());   // 水側 → 家
        // 経路上の割れていないノードのうち、打撃回数が最少のもの（同数なら家に近い方）を 1 回だけ掘る
        int pick = -1;
        for (int t = 0; t < (int)path.size(); t++) {
            int v = nodes[path[t]].cell;
            if (crushed[v]) continue;
            if (pick < 0 || nhit[v] <= nhit[nodes[path[pick]].cell]) pick = t;
        }
        if (pick >= 0) { probe_once(nodes[path[pick]].cell); probes++; continue; }
        // 全ノードが割れた: 間のマスを水側から順に割る
        for (size_t t = 0; t + 1 < path.size() && !finished; t++) {
            int u = path[t], w = path[t + 1];
            int e = -1;
            for (size_t q = 0; q < nadj[u].size(); q++) if (nadj[u][q] == w) { e = (int)q; break; }
            const auto& cs = ecells[u][e];
            double a = 0.5 * (lo_of(nodes[u].cell) + cumv[nodes[u].cell]), b = 0.5 * (lo_of(nodes[w].cell) + cumv[nodes[w].cell]);
            double prev = a; int L = (int)cs.size() + 1;
            for (int s = 0; s < (int)cs.size() && !finished; s++) {
                int c = cs[s];
                if (crushed[c]) { prev = 0.5 * (lo_of(c) + cumv[c]); continue; }
                double f = (s + 1.0) / L, lin = a * (1 - f) + b * f;
                double est = P("PREVW", 0.7) * prev + (1 - P("PREVW", 0.7)) * lin;
                dig_through(c, est);
                prev = 0.5 * (lo_of(c) + cumv[c]);
            }
        }
    }
    long long oracle = -1;
    if (LOCAL) {
        vector<char> wet(NN, 0); oracle = 0;
        vector<long long> dd(NN); vector<int> pr(NN);
        vector<char> done_h(K, 0);
        for (int step = 0; step < K; step++) {
            fill(dd.begin(), dd.end(), LLONG_MAX);
            priority_queue<pair<long long, int>, vector<pair<long long, int>>, greater<>> q;
            bool any = false;
            for (int v = 0; v < NN; v++) if (wet[v]) { dd[v] = 0; pr[v] = -1; q.push({0, v}); any = true; }
            if (!any) for (int s0 : sources) { dd[s0] = judge.S[s0] + C; pr[s0] = -1; q.push({dd[s0], s0}); }
            while (!q.empty()) {
                auto [du, u] = q.top(); q.pop();
                if (du > dd[u]) continue;
                for (int d = 0; d < 4; d++) {
                    int i = u / N + DI[d], j = u % N + DJ[d];
                    if (i < 0 || i >= N || j < 0 || j >= N) continue;
                    int w = i * N + j; long long nd = du + (wet[w] ? 0 : judge.S[w] + C);
                    if (nd < dd[w]) { dd[w] = nd; pr[w] = u; q.push({nd, w}); }
                }
            }
            int bh = -1;
            for (int k = 0; k < K; k++) if (!done_h[k] && (bh < 0 || dd[houses[k]] < dd[houses[bh]])) bh = k;
            oracle += dd[houses[bh]]; done_h[bh] = 1;
            for (int v = houses[bh]; v >= 0; v = pr[v]) wet[v] = 1;
        }
        long long over = 0, need = 0, wasted = 0;
        for (int v = 0; v < NN; v++) if (cumv[v]) {
            if (crushed[v]) { over += cumv[v] - judge.S[v]; need += judge.S[v]; if (!watered[v]) wasted += cumv[v]; }
            else wasted += cumv[v];
        }
        cerr << "[breakdown] true_S_of_crushed=" << need << " overshoot=" << over << " C_x_hits=" << (long long)C * calls
             << " unused_digging=" << wasted << "\n";
    }
    cerr << "[result] W=" << W << " K=" << K << " C=" << C << " cost=" << spent << " digs=" << calls << " rounds=" << rounds
         << " probes=" << probes << " finished=" << finished << " oracle=" << oracle << " time=" << (int)timer.ms() << "ms\n";
}
