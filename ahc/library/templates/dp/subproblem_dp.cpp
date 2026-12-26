// =====================================================================
//  部分問題の DP 部品集                                 [C++20 / 単一ファイル]
// ---------------------------------------------------------------------
//  焼きなまし・貪欲・ビームで「骨格」（順番・割り当て・形）を決め、それに付随する決定を DP で最適に決める、
//  あるいは解の一部を壊して DP で厳密に作り直す、という使い方をする部品。解説は notes/14_subproblem_dp.md。
//  必要な関数だけを解法のファイルへ写して使う。どれも計算量の小さい順序構造（列・木・DAG・細い帯）が前提。
//
//    P1 layered_shortest      層状の最短路（Viterbi）。決まった順に回る各地点に複数の候補があるとき  O(Σ K_i·K_{i+1})
//    P2 partition_dp          列を連続区間に分ける最適分割（便への分割・帯の分割）                  O(n·max_len)
//    P3 knapsack_01           予算内で選ぶ 0/1 ナップサック（復元つき）                             O(n·W)
//    P4 interval_scheduling   重なり不可の区間を重み最大で選ぶ（1 マス・1 機械への割り当て）        O(n log n)
//    P5 bit_tsp               少数点の最適な順番（始点固定・終点固定/自由・巡回）                   O(2^n·n²)
//    P6 tree_knapsack         根を含む連結な部分木を大きさ K 以下で重み最大に                       O(n·K)
//    P7 ProbDAG               DAG 上の前向き DP・後ろ向き DP。1 頂点の変更の差分を O(1) で           O(V) / 差分 O(1)
//    P8 grid_profile_mis      細い帯を 1 マスずつ掃く輪郭（ビット）DP。隣接しないマスの重み最大       O(H·W·2^W)
//    P9 spacetime_path        時刻 × 位置の DP。動く障害物を避ける最短時間の経路                    O(T·マス数)
//  動作確認: 入力なしで実行すると、各部品を総当たり（または妥当性の検査）と照合して cerr に出す
// =====================================================================
#include <bits/stdc++.h>
using namespace std;

struct Timer {
    chrono::steady_clock::time_point t0 = chrono::steady_clock::now();
    inline double ms() const { return chrono::duration<double, milli>(chrono::steady_clock::now() - t0).count(); }
} timer;
struct XorShift64 {
    uint64_t x;
    explicit XorShift64(uint64_t seed = 88172645463325252ULL) {
        uint64_t z = seed + 0x9E3779B97F4A7C15ULL;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        x = (z ^ (z >> 31)) | 1;
    }
    inline uint64_t next() { x ^= x << 7; x ^= x >> 9; return x; }
    inline uint32_t next_int(uint32_t n) { return (uint32_t)(((next() >> 32) * (uint64_t)n) >> 32); }
    inline int range(int l, int r) { return l + (int)next_int((uint32_t)(r - l + 1)); }
    inline double next_double() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};
constexpr double INF = 1e300;

// ----------------------------------------------------------------------
//  P1 層状の最短路（Viterbi）
//  層 i（0..L-1）に候補 K[i] 個。候補 a を選ぶ費用 node_cost(i, a)、層 i の a から層 i+1 の b へ進む費用
//  edge_cost(i, a, b)。各層から 1 つずつ選ぶ費用最小の組を返す（choice[i] = 層 i で選んだ候補）
//  dp[i][b] = node_cost(i, b) + min_a (dp[i-1][a] + edge_cost(i-1, a, b))
// ----------------------------------------------------------------------
template <class NodeCost, class EdgeCost>
double layered_shortest(const vector<int>& K, NodeCost&& node_cost, EdgeCost&& edge_cost, vector<int>& choice) {
    const int L = (int)K.size();
    vector<vector<double>> dp(L);
    vector<vector<int>> par(L);
    dp[0].resize(K[0]); par[0].assign(K[0], -1);
    for (int a = 0; a < K[0]; a++) dp[0][a] = node_cost(0, a);
    for (int i = 1; i < L; i++) {
        dp[i].assign(K[i], INF); par[i].assign(K[i], -1);
        for (int b = 0; b < K[i]; b++) {
            const double nb = node_cost(i, b);
            for (int a = 0; a < K[i - 1]; a++) {
                if (dp[i - 1][a] >= INF) continue;
                const double v = dp[i - 1][a] + edge_cost(i - 1, a, b) + nb;
                if (v < dp[i][b]) { dp[i][b] = v; par[i][b] = a; }
            }
        }
    }
    int best = (int)(min_element(dp[L - 1].begin(), dp[L - 1].end()) - dp[L - 1].begin());
    const double res = dp[L - 1][best];
    choice.assign(L, -1);
    for (int i = L - 1; i >= 0; i--) { choice[i] = best; best = par[i][best]; }
    return res;
}

// ----------------------------------------------------------------------
//  P2 最適な区間分割
//  要素 0..n-1 を連続区間 [j, i) に分ける。区間の費用 seg_cost(j, i)（不可能なら INF 以上）、区間長は max_len 以下。
//  dp[i] = min_{i-max_len ≤ j < i} dp[j] + seg_cost(j, i)。cuts は区間の始まりの位置（0 を含む）
//  例: 巡回の順番（大きな 1 本の巡回路）を容量つきの便に切り分ける（Prins の split）、行を帯に分ける
// ----------------------------------------------------------------------
template <class SegCost>
double partition_dp(int n, SegCost&& seg_cost, int max_len, vector<int>& cuts) {
    vector<double> dp(n + 1, INF); vector<int> from(n + 1, -1);
    dp[0] = 0;
    for (int i = 1; i <= n; i++)
        for (int j = max(0, i - max_len); j < i; j++) {
            if (dp[j] >= INF) continue;
            const double c = seg_cost(j, i);
            if (c >= INF) continue;
            if (dp[j] + c < dp[i]) { dp[i] = dp[j] + c; from[i] = j; }
        }
    cuts.clear();
    if (dp[n] >= INF) return INF;
    for (int i = n; i > 0; i = from[i]) cuts.push_back(from[i]);
    reverse(cuts.begin(), cuts.end());
    return dp[n];
}

// ----------------------------------------------------------------------
//  P3 0/1 ナップサック（重さは整数, 復元つき）。予算 W 以内で価値最大の選び方を chosen に返す
//  dp[i+1][w] = max(dp[i][w], dp[i][w - wt[i]] + val[i])。復元のため「i 番を取ったか」を i×(W+1) ビットで持つ
// ----------------------------------------------------------------------
double knapsack_01(const vector<int>& wt, const vector<double>& val, int W, vector<int>& chosen) {
    const int n = (int)wt.size();
    vector<double> dp(W + 1, 0);
    vector<vector<char>> take(n, vector<char>(W + 1, 0));
    for (int i = 0; i < n; i++)
        for (int w = W; w >= wt[i]; w--)
            if (dp[w - wt[i]] + val[i] > dp[w]) { dp[w] = dp[w - wt[i]] + val[i]; take[i][w] = 1; }
    chosen.clear();
    for (int i = n - 1, w = W; i >= 0; i--) if (take[i][w]) { chosen.push_back(i); w -= wt[i]; }
    reverse(chosen.begin(), chosen.end());
    return dp[W];
}

// ----------------------------------------------------------------------
//  P4 重み付き区間スケジューリング。区間 [s, e)（e > s）を重ならないように選び、重みの和を最大に
//  終わりの早い順に並べ、dp[k] = max(dp[k-1], w_k + dp[区間 k の始まり以前に終わる最後の区間])
//  例: 1 つのマス・1 台の機械に、作物・仕事（時間区間）を割り当てる
// ----------------------------------------------------------------------
struct Interval { int s, e; double w; };
double interval_scheduling(const vector<Interval>& iv, vector<int>& chosen) {
    const int n = (int)iv.size();
    vector<int> ord(n); iota(ord.begin(), ord.end(), 0);
    sort(ord.begin(), ord.end(), [&](int a, int b) { return iv[a].e < iv[b].e; });
    vector<int> ends(n); for (int k = 0; k < n; k++) ends[k] = iv[ord[k]].e;
    vector<double> dp(n + 1, 0); vector<int> prv(n);
    for (int k = 0; k < n; k++) {
        prv[k] = (int)(upper_bound(ends.begin(), ends.begin() + k, iv[ord[k]].s) - ends.begin());   // 終わり ≤ 始まり の個数
        dp[k + 1] = max(dp[k], dp[prv[k]] + iv[ord[k]].w);
    }
    chosen.clear();
    for (int k = n; k > 0;) {
        if (dp[k] == dp[k - 1]) k--;
        else { chosen.push_back(ord[k - 1]); k = prv[k - 1]; }
    }
    return dp[n];
}

// ----------------------------------------------------------------------
//  P5 bit DP による少数点の最適順（n ≤ 16 程度）
//  d[i][j] = i から j への費用。start から全点を回る順番を返す。end ≥ 0 なら終点固定、cycle なら start へ戻る
//  dp[S][v] = 集合 S を回って v にいる最小費用。O(2^n·n²)。LNS で「壊した 10 点ほどを厳密に並べ直す」のに使う
// ----------------------------------------------------------------------
double bit_tsp(const vector<vector<double>>& d, int start, int end, bool cycle, vector<int>& order) {
    const int n = (int)d.size(), FULL = 1 << n;
    vector<double> dp((size_t)FULL * n, INF); vector<int8_t> par((size_t)FULL * n, -1);
    auto at = [&](int S, int v) -> size_t { return (size_t)S * n + v; };
    dp[at(1 << start, start)] = 0;
    for (int S = 0; S < FULL; S++) for (int v = 0; v < n; v++) {
        const double cur = dp[at(S, v)];
        if (cur >= INF) continue;
        for (int u = 0; u < n; u++) if (!(S >> u & 1)) {
            const double nv = cur + d[v][u];
            if (nv < dp[at(S | 1 << u, u)]) { dp[at(S | 1 << u, u)] = nv; par[at(S | 1 << u, u)] = (int8_t)v; }
        }
    }
    int last = -1; double best = INF;
    for (int v = 0; v < n; v++) {
        if (end >= 0 && v != end) continue;
        const double c = dp[at(FULL - 1, v)] + (cycle ? d[v][start] : 0);
        if (c < best) { best = c; last = v; }
    }
    order.clear();
    for (int S = FULL - 1, v = last; v >= 0;) { order.push_back(v); int p = par[at(S, v)]; S ^= 1 << v; v = p; }
    reverse(order.begin(), order.end());
    return best;
}

// ----------------------------------------------------------------------
//  P6 木のナップサック: 根を含む連結な部分木を、頂点数 K 以下で重みの和が最大になるように選ぶ
//  dp[v][k] = v を含み v の部分木の中で連結に k 個選んだときの最大。子を 1 つずつ畳み込む（大きさで上限を切ると O(n·K)）
// ----------------------------------------------------------------------
double tree_knapsack(const vector<vector<int>>& children, const vector<double>& w, int root, int K, vector<int>& chosen) {
    const int n = (int)w.size();
    vector<vector<double>> dp(n);
    vector<int> sz(n, 1), order;
    // 帰りがけ順
    vector<pair<int, int>> st = {{root, 0}};
    while (!st.empty()) {
        auto& [v, i] = st.back();
        if (i < (int)children[v].size()) { int c = children[v][i++]; st.push_back({c, 0}); }
        else { order.push_back(v); st.pop_back(); }
    }
    // take[v][c 番目の子][k] = その子までを畳み込んで k 個にしたとき、その子に何個割り当てたか（復元用）
    vector<vector<vector<int>>> take(n);
    for (int v : order) {
        dp[v] = {-INF, w[v]};   // dp[v][0] は使わない（v を選ばないなら部分木からは何も選べない）
        take[v].resize(children[v].size());
        for (size_t ci = 0; ci < children[v].size(); ci++) {
            const int c = children[v][ci];
            const int lim = min(K, sz[v] + sz[c]);
            vector<double> nd(lim + 1, -INF); vector<int> tk(lim + 1, 0);
            for (int a = 1; a < (int)dp[v].size(); a++) {
                if (dp[v][a] <= -INF) continue;
                if (dp[v][a] > nd[a]) { nd[a] = dp[v][a]; tk[a] = 0; }   // c からは選ばない
                for (int b = 1; b < (int)dp[c].size() && a + b <= lim; b++)
                    if (dp[c][b] > -INF && dp[v][a] + dp[c][b] > nd[a + b]) { nd[a + b] = dp[v][a] + dp[c][b]; tk[a + b] = b; }
            }
            dp[v] = nd; take[v][ci] = tk; sz[v] += sz[c];
        }
    }
    int bk = 1;
    for (int k = 1; k < (int)dp[root].size(); k++) if (dp[root][k] > dp[root][bk]) bk = k;
    chosen.clear();
    vector<pair<int, int>> q = {{root, bk}};   // （頂点, その部分木に割り当てた個数）
    while (!q.empty()) {
        auto [v, k] = q.back(); q.pop_back();
        chosen.push_back(v);
        for (int ci = (int)children[v].size() - 1; ci >= 0; ci--) {   // 畳み込みの逆順に剥がす
            int b = take[v][ci][k];
            if (b > 0) { q.push_back({children[v][ci], b}); k -= b; }
        }
    }
    return dp[root][bk];
}

// ----------------------------------------------------------------------
//  P7 DAG の前向き DP・後ろ向き DP（確率の流れ）
//  頂点はトポロジカル順 0..V-1、頂点 0 が入口。分岐頂点 v は確率 p[v] で子 c0[v]、1−p[v] で c1[v] へ流す。
//  出口（子なし）t は報酬 r[t]。f[v] = v に流れ着く確率（前向き）、b[v] = v から先の期待報酬（後ろ向き）。
//  スコア = b[0] = Σ_t f[t]·r[t]。分岐頂点 u の p や子を変えたときの差分は f[u]·(新しい b[u] − 旧 b[u]) で O(1)
//  （u より前の f も、u より後ろの b も変わらないので）。適用したら、u より後ろの f と u より前の b を更新する
// ----------------------------------------------------------------------
struct ProbDAG {
    int V = 0; vector<int> c0, c1; vector<double> p, r, f, b;
    double score() const { return b[0]; }
    void full() {
        f.assign(V, 0); b.assign(V, 0); f[0] = 1;
        for (int v = 0; v < V; v++) if (c0[v] >= 0) { f[c0[v]] += f[v] * p[v]; f[c1[v]] += f[v] * (1 - p[v]); }
        for (int v = V - 1; v >= 0; v--) b[v] = c0[v] < 0 ? r[v] : p[v] * b[c0[v]] + (1 - p[v]) * b[c1[v]];
    }
    // 分岐頂点 u を (np, n0, n1) に変えたときのスコアの差分（子はトポロジカル順で u より後ろであること）
    double delta(int u, double np, int n0, int n1) const { return f[u] * ((np * b[n0] + (1 - np) * b[n1]) - b[u]); }
    void apply(int u, double np, int n0, int n1) {
        p[u] = np; c0[u] = n0; c1[u] = n1;
        for (int v = u + 1; v < V; v++) f[v] = 0;   // u より後ろの f を作り直す（u 以前からの流入を足し直す）
        for (int v = 0; v < V; v++) if (c0[v] >= 0) {
            if (c0[v] > u) f[c0[v]] += f[v] * p[v];
            if (c1[v] > u) f[c1[v]] += f[v] * (1 - p[v]);
        }
        for (int v = u; v >= 0; v--) if (c0[v] >= 0) b[v] = p[v] * b[c0[v]] + (1 - p[v]) * b[c1[v]];   // u 以前の b
    }
};

// ----------------------------------------------------------------------
//  P8 輪郭（ビット）DP: 幅 W ≤ 12 程度の帯を 1 マスずつ行優先に掃き、「直前の W マスを選んだか」をビットで持つ。
//  ここでは上下左右に隣り合うマスを同時に選ばない条件で重み最大（独立集合）。状態は直前 W マスだけで足りる
//  経路・連結性を扱う場合は、ビットの代わりに「境界のマスがどの成分に属するか」のラベルを持つ（フロンティア DP）
// ----------------------------------------------------------------------
double grid_profile_mis(int H, int W, const vector<double>& w, vector<int>& chosen) {
    const int S = 1 << W, N = H * W;
    vector<double> dp(S, -INF), nd(S);
    vector<vector<int>> from(N, vector<int>(S, -1));   // 復元: マス k を処理した後の状態 → 処理前の状態
    dp[0] = 0;
    for (int k = 0; k < N; k++) {
        const int col = k % W;
        fill(nd.begin(), nd.end(), -INF);
        for (int m = 0; m < S; m++) {
            if (dp[m] <= -INF) continue;
            // ビット W-1 = 真上のマス（W マス前）、ビット 0 = 直前のマス（左隣）
            const int nm0 = (m << 1) & (S - 1);
            if (dp[m] > nd[nm0]) { nd[nm0] = dp[m]; from[k][nm0] = m; }          // 選ばない
            const bool up = m >> (W - 1) & 1, left = col > 0 && (m & 1);
            if (!up && !left) { const int nm1 = nm0 | 1; if (dp[m] + w[k] > nd[nm1]) { nd[nm1] = dp[m] + w[k]; from[k][nm1] = m; } }
        }
        swap(dp, nd);
    }
    int bm = (int)(max_element(dp.begin(), dp.end()) - dp.begin());
    const double res = dp[bm];
    chosen.clear();
    for (int k = N - 1, m = bm; k >= 0; k--) { if (m & 1) chosen.push_back(k); m = from[k][m]; }
    reverse(chosen.begin(), chosen.end());
    return res;
}

// ----------------------------------------------------------------------
//  P9 時刻 × 位置の DP: 時刻ごとに塞がるマス blocked(t, c) が分かっているとき、s から g へ最短時間で着く経路
//  （待機も可）。dp[t][c] = 時刻 t に c にいられるか。T_MAX 手まで。経路（各時刻の位置）を返す。無ければ空
// ----------------------------------------------------------------------
template <class Blocked>
vector<int> spacetime_path(int H, int W, int s, int g, int T_MAX, Blocked&& blocked) {
    const int N = H * W;
    vector<vector<int>> par(T_MAX + 1, vector<int>(N, -2));   // -2 = 未到達
    par[0][s] = -1;
    const int DX[5] = {0, -1, 1, 0, 0}, DY[5] = {0, 0, 0, -1, 1};   // 0 は待機
    for (int t = 0; t < T_MAX; t++) for (int c = 0; c < N; c++) {
        if (par[t][c] == -2) continue;
        if (c == g) {   // 着いた: 復元
            vector<int> path(t + 1);
            for (int tt = t, cc = c; tt >= 0; tt--) { path[tt] = cc; cc = par[tt][cc]; }
            return path;
        }
        for (int d = 0; d < 5; d++) {
            int x = c / W + DX[d], y = c % W + DY[d];
            if (x < 0 || x >= H || y < 0 || y >= W) continue;
            int nc = x * W + y;
            if (blocked(t + 1, nc) || par[t + 1][nc] != -2) continue;
            par[t + 1][nc] = c;
        }
    }
    return {};
}

// =====================================================================
//  動作確認（総当たりとの照合）
// =====================================================================
int main() {
    XorShift64 rng(2026);
    bool all_ok = true;
    auto report = [&](const char* name, int bad, int cases) {
        cerr << "[" << name << "] " << cases << " cases: mismatches=" << bad << "\n";
        all_ok &= bad == 0;
    };
    {   // P1: 総当たり（全候補の組）と比べる
        int bad = 0;
        for (int t = 0; t < 300; t++) {
            int L = rng.range(1, 5); vector<int> K(L); for (auto& k : K) k = rng.range(1, 4);
            vector<vector<double>> nc(L); vector<vector<vector<double>>> ec(L);
            for (int i = 0; i < L; i++) { nc[i].resize(K[i]); for (auto& x : nc[i]) x = rng.range(0, 20); }
            for (int i = 0; i + 1 < L; i++) { ec[i].assign(K[i], vector<double>(K[i + 1])); for (auto& r : ec[i]) for (auto& x : r) x = rng.range(0, 20); }
            vector<int> ch;
            double got = layered_shortest(K, [&](int i, int a) { return nc[i][a]; }, [&](int i, int a, int b) { return ec[i][a][b]; }, ch);
            double best = INF; vector<int> cur(L, 0);
            while (true) {
                double s = 0; for (int i = 0; i < L; i++) { s += nc[i][cur[i]]; if (i + 1 < L) s += ec[i][cur[i]][cur[i + 1]]; }
                best = min(best, s);
                int i = 0; while (i < L && ++cur[i] == K[i]) cur[i++] = 0;
                if (i == L) break;
            }
            double chk = 0; for (int i = 0; i < L; i++) { chk += nc[i][ch[i]]; if (i + 1 < L) chk += ec[i][ch[i]][ch[i + 1]]; }
            bad += fabs(got - best) > 1e-9 || fabs(chk - got) > 1e-9;
        }
        report("P1 layered_shortest", bad, 300);
    }
    {   // P2: 容量つきの便への分割（Prins の split）。分割の全列挙と比べる
        int bad = 0;
        for (int t = 0; t < 300; t++) {
            int n = rng.range(1, 11), Q = rng.range(10, 30);
            vector<double> x(n), y(n); vector<int> dem(n);
            for (int i = 0; i < n; i++) { x[i] = rng.range(-50, 50); y[i] = rng.range(-50, 50); dem[i] = rng.range(1, 10); }
            auto dd = [&](int a, int b) { return hypot(x[a] - x[b], y[a] - y[b]); };
            auto dep = [&](int a) { return hypot(x[a], y[a]); };   // 拠点は原点
            vector<double> pre(n, 0); for (int i = 1; i < n; i++) pre[i] = pre[i - 1] + dd(i - 1, i);
            vector<int> pd(n + 1, 0); for (int i = 0; i < n; i++) pd[i + 1] = pd[i] + dem[i];
            auto seg = [&](int j, int i) { return pd[i] - pd[j] > Q ? INF : dep(j) + (pre[i - 1] - pre[j]) + dep(i - 1); };
            vector<int> cuts;
            double got = partition_dp(n, seg, n, cuts);
            double best = INF;
            for (int mask = 0; mask < (1 << max(0, n - 1)); mask++) {   // 要素 i と i+1 の間で切るか
                double s = 0; int j = 0;
                for (int i = 1; i <= n; i++) if (i == n || (mask >> (i - 1) & 1)) { double c = seg(j, i); if (c >= INF) { s = INF; break; } s += c; j = i; }
                best = min(best, s);
            }
            bad += fabs(got - best) > 1e-6;
        }
        report("P2 partition_dp (split into trips)", bad, 300);
    }
    {   // P3
        int bad = 0;
        for (int t = 0; t < 300; t++) {
            int n = rng.range(1, 12), W = rng.range(0, 40);
            vector<int> wt(n); vector<double> val(n);
            for (int i = 0; i < n; i++) { wt[i] = rng.range(1, 15); val[i] = rng.range(0, 30); }
            vector<int> ch; double got = knapsack_01(wt, val, W, ch);
            double best = 0;
            for (int m = 0; m < (1 << n); m++) { int sw = 0; double sv = 0; for (int i = 0; i < n; i++) if (m >> i & 1) sw += wt[i], sv += val[i]; if (sw <= W) best = max(best, sv); }
            int cw = 0; double cv = 0; for (int i : ch) cw += wt[i], cv += val[i];
            bad += fabs(got - best) > 1e-9 || cw > W || fabs(cv - got) > 1e-9;
        }
        report("P3 knapsack_01", bad, 300);
    }
    {   // P4
        int bad = 0;
        for (int t = 0; t < 300; t++) {
            int n = rng.range(1, 12); vector<Interval> iv(n);
            for (auto& v : iv) { v.s = rng.range(0, 30); v.e = v.s + rng.range(1, 10); v.w = rng.range(1, 20); }
            vector<int> ch; double got = interval_scheduling(iv, ch);
            double best = 0;
            for (int m = 0; m < (1 << n); m++) {
                bool ok = true; double s = 0;
                for (int i = 0; i < n && ok; i++) if (m >> i & 1) { s += iv[i].w; for (int j = i + 1; j < n; j++) if (m >> j & 1) if (iv[i].s < iv[j].e && iv[j].s < iv[i].e) { ok = false; break; } }
                if (ok) best = max(best, s);
            }
            double cs = 0; bool cok = true;
            for (size_t a = 0; a < ch.size(); a++) { cs += iv[ch[a]].w; for (size_t b = a + 1; b < ch.size(); b++) if (iv[ch[a]].s < iv[ch[b]].e && iv[ch[b]].s < iv[ch[a]].e) cok = false; }
            bad += fabs(got - best) > 1e-9 || !cok || fabs(cs - got) > 1e-9;
        }
        report("P4 interval_scheduling", bad, 300);
    }
    {   // P5: 順列の全列挙と比べる（開路・終点固定・巡回）
        int bad = 0;
        for (int t = 0; t < 300; t++) {
            int n = rng.range(1, 7);
            vector<vector<double>> d(n, vector<double>(n));
            for (auto& r : d) for (auto& x : r) x = rng.range(1, 50);
            int mode = t % 3, st = 0, en = mode == 1 ? n - 1 : -1;
            if (mode == 1 && n == 1) en = 0;
            vector<int> ord; double got = bit_tsp(d, st, en, mode == 2, ord);
            vector<int> pm(n); iota(pm.begin(), pm.end(), 0);
            double best = INF;
            do {
                if (pm[0] != st || (en >= 0 && pm[n - 1] != en)) continue;
                double s = 0; for (int i = 0; i + 1 < n; i++) s += d[pm[i]][pm[i + 1]];
                if (mode == 2) s += d[pm[n - 1]][st];
                best = min(best, s);
            } while (next_permutation(pm.begin(), pm.end()));
            double cs = 0; for (int i = 0; i + 1 < (int)ord.size(); i++) cs += d[ord[i]][ord[i + 1]]; if (mode == 2) cs += d[ord.back()][st];
            bad += fabs(got - best) > 1e-9 || (int)ord.size() != n || fabs(cs - got) > 1e-9;
        }
        report("P5 bit_tsp", bad, 300);
    }
    {   // P6: 根を含む連結な部分集合の全列挙と比べる
        int bad = 0;
        for (int t = 0; t < 300; t++) {
            int n = rng.range(1, 11), K = rng.range(1, n);
            vector<int> par(n, -1); vector<vector<int>> ch(n);
            for (int v = 1; v < n; v++) { par[v] = rng.next_int(v); ch[par[v]].push_back(v); }
            vector<double> w(n); for (auto& x : w) x = rng.range(-10, 20);
            vector<int> sel; double got = tree_knapsack(ch, w, 0, K, sel);
            double best = -INF;
            for (int m = 1; m < (1 << n); m++) {
                if (!(m & 1) || __builtin_popcount(m) > K) continue;
                bool ok = true; double s = 0;
                for (int v = 0; v < n; v++) if (m >> v & 1) { s += w[v]; if (v && !(m >> par[v] & 1)) ok = false; }
                if (ok) best = max(best, s);
            }
            double cs = 0; vector<char> in(n, 0); for (int v : sel) in[v] = 1, cs += w[v];
            bool cok = (int)sel.size() <= K && in[0]; for (int v : sel) if (v && !in[par[v]]) cok = false;
            bad += fabs(got - best) > 1e-9 || !cok || fabs(cs - got) > 1e-9;
        }
        report("P6 tree_knapsack", bad, 300);
    }
    {   // P7: 差分 O(1) と全計算の照合、適用後の部分更新と全計算の照合
        int bad = 0;
        for (int t = 0; t < 100; t++) {
            ProbDAG g; g.V = rng.range(3, 30);
            g.c0.assign(g.V, -1); g.c1.assign(g.V, -1); g.p.assign(g.V, 0); g.r.assign(g.V, 0);
            const int sinks = max(1, g.V / 4);
            for (int v = 0; v < g.V - sinks; v++) { g.c0[v] = rng.range(v + 1, g.V - 1); g.c1[v] = rng.range(v + 1, g.V - 1); g.p[v] = rng.next_double(); }
            for (int v = g.V - sinks; v < g.V; v++) g.r[v] = rng.next_double();
            g.full();
            for (int k = 0; k < 50; k++) {
                int u = rng.next_int(g.V - sinks);
                double np = rng.next_double(); int n0 = rng.range(u + 1, g.V - 1), n1 = rng.range(u + 1, g.V - 1);
                const double before = g.score(), d = g.delta(u, np, n0, n1);
                g.apply(u, np, n0, n1);
                ProbDAG h = g; h.full();
                bad += fabs(h.score() - (before + d)) > 1e-9 || fabs(h.score() - g.score()) > 1e-9;
                for (int v = 0; v < g.V; v++) bad += fabs(h.f[v] - g.f[v]) > 1e-9 || fabs(h.b[v] - g.b[v]) > 1e-9;
            }
        }
        report("P7 ProbDAG delta/apply", bad, 5000);
    }
    {   // P8
        int bad = 0;
        for (int t = 0; t < 200; t++) {
            int H = rng.range(1, 4), W = rng.range(1, 4), N = H * W;
            vector<double> w(N); for (auto& x : w) x = rng.range(0, 20);
            vector<int> sel; double got = grid_profile_mis(H, W, w, sel);
            double best = 0;
            for (int m = 0; m < (1 << N); m++) {
                bool ok = true; double s = 0;
                for (int k = 0; k < N && ok; k++) if (m >> k & 1) {
                    s += w[k];
                    if (k % W + 1 < W && (m >> (k + 1) & 1)) ok = false;
                    if (k + W < N && (m >> (k + W) & 1)) ok = false;
                }
                if (ok) best = max(best, s);
            }
            double cs = 0; vector<char> in(N, 0); for (int k : sel) in[k] = 1, cs += w[k];
            bool cok = true; for (int k : sel) { if (k % W + 1 < W && in[k + 1]) cok = false; if (k + W < N && in[k + W]) cok = false; }
            bad += fabs(got - best) > 1e-9 || !cok || fabs(cs - got) > 1e-9;
        }
        report("P8 grid_profile_mis", bad, 200);
    }
    {   // P9: 動く障害物（横に往復する壁）を避ける。経路の妥当性と、障害物なしの最短距離以上であることを確認
        int bad = 0, found = 0;
        for (int t = 0; t < 100; t++) {
            const int H = 12, W = 12, T = 200;
            int s = rng.next_int(H * W), g = rng.next_int(H * W);
            vector<int> row(4), speed(4);
            for (int k = 0; k < 4; k++) { row[k] = rng.range(1, H - 2); speed[k] = rng.range(1, 3); }
            auto blocked = [&](int tt, int c) {   // 行 row[k] の列 (tt·speed) mod W 付近 3 マスが塞がる
                int x = c / W, y = c % W;
                for (int k = 0; k < 4; k++) if (x == row[k]) { int pos = (tt * speed[k]) % W; if (abs(y - pos) <= 1) return true; }
                return false;
            };
            if (blocked(0, s)) continue;
            auto path = spacetime_path(H, W, s, g, T, blocked);
            if (path.empty()) continue;
            found++;
            bool ok = path.front() == s && path.back() == g && (int)path.size() - 1 >= abs(s / W - g / W) + abs(s % W - g % W);
            for (size_t i = 1; i < path.size(); i++) {
                int a = path[i - 1], c = path[i];
                if (abs(a / W - c / W) + abs(a % W - c % W) > 1 || blocked((int)i, c)) ok = false;
            }
            bad += !ok;
        }
        cerr << "[P9 spacetime_path] " << found << " paths found: invalid=" << bad << "\n";
        all_ok &= bad == 0 && found > 0;
    }
    cerr << "[result] all_checks_passed=" << all_ok << " time=" << (int)timer.ms() << "ms\n";
}
