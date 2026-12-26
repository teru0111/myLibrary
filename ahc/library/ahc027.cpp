// =====================================================================
//  ベンチマーク #9: AHC027 "Recurring Cleaning Route"   [C++20 / 単一ファイル]
//  templates/sa/3_annealing.cpp の汎用部（共通部・焼きなまし本体）を無改変で貼り付け、
//  問題固有部（入力・生成、全点対 BFS、初期解の構築、State）と main を書いたもの。
//  入力が空なら問題文の生成手順で作ったケースで動く（引数 1 = seed）
//
//  方針（詳しくは notes/11_AHC027.md）
//    下界: 位置の制約を外すと、訪問回数を √d に比例させたときの (Σ√d)²/2 − Σd/2 が最小
//    1) 初期解: √d が最大の何分の 1 かで「段」を決め、段 0 の巡回路 → 周回を 2 倍に複製 → 次の段のマスを
//       一番安い位置へ挿入 → 複製 … を繰り返す（段 k のマスは 2^k 周回に 1 回、等間隔に現れる）。
//       段の数と閾値の倍率を振って実スコア最良を取り、マス間は「汚れやすいマスを通る」最短路でつなぐ
//    2) 焼きなまし: 経路の 1 マスを「前後の両方に隣接する別のマス」に置き換える（経路長は不変、差分 O(log)）
//  検証（seed 5000〜5099）: 下界比 平均 1.244（初期解 1.325）、全ケース有効、最大 1851ms
//    相対評価なので順位は推定のみ（notes/11 参照）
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
//  問題固有部: AHC027 "Recurring Cleaning Route"
// =====================================================================
constexpr int MAXN = 40, MAXC = MAXN * MAXN, MAXL = 100000;
int N, C;
int D[MAXC];
int NB[MAXC][4];                       // 壁で塞がれていれば -1
const char DIRC[4] = {'U', 'D', 'L', 'R'};
uint16_t DIST[MAXC][MAXC];             // 最短距離
uint16_t PAR[MAXC][MAXC];              // 始点 s からの最短路木で t の 1 つ手前（汚れやすいマスを通る方を優先）

void read_or_generate(int argc, char** argv) {
    vector<string> h, v;
    if (cin >> N) {
        h.resize(N - 1); v.resize(N);
        for (auto& s : h) cin >> s;
        for (auto& s : v) cin >> s;
        for (int i = 0; i < N * N; i++) cin >> D[i];
    } else {   // 問題文の生成手順
        uint64_t seed = argc >= 2 ? strtoull(argv[1], nullptr, 10) : 0;
        mt19937_64 mt(seed);
        auto ri = [&](int l, int r) { return l + (int)(mt() % (uint64_t)(r - l + 1)); };
        auto rd = [&](double l, double r) { return l + (r - l) * (double)(mt() >> 11) / 9007199254740992.0; };
        N = ri(20, 40);
        const int w = ri(1, N);
        while (true) {
            h.assign(N - 1, string(N, '0')); v.assign(N, string(N - 1, '0'));
            for (int t = 0; t < w; t++) {
                int dir = ri(0, 3);
                if (dir < 2) {
                    int i = ri(0, N - 2), j = ri(0, N - 1), k = ri(3, N / 2);
                    if (dir == 0) for (int x = j; x >= max(j - k + 1, 0); x--) h[i][x] = '1';
                    else for (int x = j; x <= min(j + k - 1, N - 1); x++) h[i][x] = '1';
                } else {
                    int i = ri(0, N - 1), j = ri(0, N - 2), k = ri(3, N / 2);
                    if (dir == 2) for (int x = i; x >= max(i - k + 1, 0); x--) v[x][j] = '1';
                    else for (int x = i; x <= min(i + k - 1, N - 1); x++) v[x][j] = '1';
                }
            }
            // 連結か
            vector<char> seen(N * N, 0); vector<int> q = {0}; seen[0] = 1;
            for (size_t a = 0; a < q.size(); a++) {
                int c = q[a], i = c / N, j = c % N;
                if (i > 0 && h[i - 1][j] == '0' && !seen[c - N]) seen[c - N] = 1, q.push_back(c - N);
                if (i < N - 1 && h[i][j] == '0' && !seen[c + N]) seen[c + N] = 1, q.push_back(c + N);
                if (j > 0 && v[i][j - 1] == '0' && !seen[c - 1]) seen[c - 1] = 1, q.push_back(c - 1);
                if (j < N - 1 && v[i][j] == '0' && !seen[c + 1]) seen[c + 1] = 1, q.push_back(c + 1);
            }
            if ((int)q.size() == N * N) break;
        }
        // 汚れやすさ
        const int cc = ri(1, N / 2);
        vector<double> dd(N * N, 0.0);
        for (int t = 0; t < cc; t++) {
            int i = ri(0, N - 1), j = ri(0, N - 1), m = ri(N, N * N / cc);
            double b = rd(0, 2);
            vector<char> in(N * N, 0); vector<int> S = {i * N + j}; in[i * N + j] = 1;
            while ((int)S.size() < m) {
                int p = S[mt() % S.size()], dir = (int)(mt() % 4), pi = p / N, pj = p % N, q = -1;
                if (dir == 0 && pi > 0 && h[pi - 1][pj] == '0') q = p - N;
                if (dir == 1 && pi < N - 1 && h[pi][pj] == '0') q = p + N;
                if (dir == 2 && pj > 0 && v[pi][pj - 1] == '0') q = p - 1;
                if (dir == 3 && pj < N - 1 && v[pi][pj] == '0') q = p + 1;
                if (q >= 0 && !in[q]) { in[q] = 1; S.push_back(q); }
            }
            for (int p : S) dd[p] = b;
        }
        for (int p = 0; p < N * N; p++) D[p] = (int)llround(pow(10.0, dd[p] + rd(0, 1)));
    }
    C = N * N;
    for (int c = 0; c < C; c++) {
        int i = c / N, j = c % N;
        NB[c][0] = (i > 0 && h[i - 1][j] == '0') ? c - N : -1;
        NB[c][1] = (i < N - 1 && h[i][j] == '0') ? c + N : -1;
        NB[c][2] = (j > 0 && v[i][j - 1] == '0') ? c - 1 : -1;
        NB[c][3] = (j < N - 1 && v[i][j] == '0') ? c + 1 : -1;
    }
}

// 全点対の BFS（C 回 × O(C)）。親は「距離が 1 小さい隣のうち D が大きい方」
void all_pairs() {
    static int q[MAXC];
    for (int s = 0; s < C; s++) {
        uint16_t* ds = DIST[s];
        for (int c = 0; c < C; c++) ds[c] = 0xFFFF;
        int qh = 0, qt = 0; q[qt++] = s; ds[s] = 0;
        while (qh < qt) {
            int c = q[qh++];
            for (int k = 0; k < 4; k++) { int nb = NB[c][k]; if (nb >= 0 && ds[nb] == 0xFFFF) { ds[nb] = ds[c] + 1; q[qt++] = nb; } }
        }
        uint16_t* ps = PAR[s];
        ps[s] = (uint16_t)s;
        for (int c = 0; c < C; c++) if (c != s) {
            int best = -1;
            for (int k = 0; k < 4; k++) { int nb = NB[c][k]; if (nb >= 0 && ds[nb] + 1 == ds[c] && (best < 0 || D[nb] > D[best])) best = nb; }
            ps[c] = (uint16_t)best;
        }
    }
}
// s → t の最短路を out に追記（s は含めず t は含める）
inline void append_path(int s, int t, vector<int>& out) {
    static int tmp[MAXC];
    int k = 0;
    for (int c = t; c != s; c = PAR[s][c]) tmp[k++] = c;
    while (k) out.push_back(tmp[--k]);
}

// 経路（巡回する訪問マス列, 長さ L）の平均汚れ: (1/L) Σ_c D_c Σ_間隔 g(g-1)/2
double route_score(const vector<int>& R) {
    static int first[MAXC], last[MAXC];
    const int L = (int)R.size();
    for (int c = 0; c < C; c++) first[c] = -1;
    long double tot = 0;
    for (int t = 0; t < L; t++) {
        int c = R[t];
        if (first[c] < 0) first[c] = t;
        else { long long g = t - last[c]; tot += (long double)D[c] * g * (g - 1) / 2; }
        last[c] = t;
    }
    for (int c = 0; c < C; c++) {
        if (first[c] < 0) return 1e30;
        long long g = first[c] + L - last[c];
        tot += (long double)D[c] * g * (g - 1) / 2;
    }
    return (double)(tot / L);
}
// 下界（位置の制約を外して、訪問回数を √d に比例させた場合）
double lower_bound_score() {
    double s = 0, sd = 0;
    for (int c = 0; c < C; c++) s += sqrt((double)D[c]), sd += D[c];
    return s * s / 2 - sd / 2;
}

// ---------------------------------------------------------------------
//  初期解: 「段」を 1 つずつ足し、そのたびに周回を 2 倍に複製する
//    重さ w = √d。w が最大の何分の 1 かで段 k を決める（段 k のマスは周回 2^k 回に 1 回訪れる）。
//    段 0 の巡回路を作る → 周回を 2 倍に複製 → 段 1 のマスを、いずれか 1 つの周回の一番安い位置へ挿入 →
//    また 2 倍 … を段 K-1 まで。複製するので、段 k のマスは 2^k 周回ごとに等間隔に現れる。
//    訪問回数の比は段 1 つで 2 倍 = √d の比が 2 倍（下界を与える「訪問回数 ∝ √d」に近い）
// ---------------------------------------------------------------------
inline int dist(int a, int b) { return DIST[a][b]; }
// 周回（先頭が錨, 末尾から錨へ戻る巡回）の 2-opt と Or-opt（1 マス移動）で長さを縮める
void improve_round(vector<int>& r, int max_pass = 4) {
    const int n = (int)r.size();
    if (n < 4) return;
    for (int pass = 0; pass < max_pass; pass++) {
        bool upd = false;
        for (int i = 1; i < n - 1; i++) for (int j = i + 1; j < n; j++) {   // [i, j] を反転（錨 r[0] は固定）
            int a = r[i - 1], b = r[i], c = r[j], d = r[(j + 1) % n];
            int dl = dist(a, c) + dist(b, d) - dist(a, b) - dist(c, d);
            if (dl < 0) { reverse(r.begin() + i, r.begin() + j + 1); upd = true; }
        }
        for (int i = 1; i < n; i++) {   // r[i] を別の位置へ
            int p = r[i - 1], x = r[i], q = r[(i + 1) % n];
            int gain = dist(p, x) + dist(x, q) - dist(p, q);
            if (gain <= 0) continue;
            int bj = -1, bc = gain;
            for (int j = 0; j < n; j++) {
                if (j == i || j == i - 1) continue;
                int a = r[j], b = r[(j + 1) % n];
                int c = dist(a, x) + dist(x, b) - dist(a, b);
                if (c < bc) { bc = c; bj = j; }
            }
            if (bj >= 0) {
                r.erase(r.begin() + i);
                int at = bj < i ? bj + 1 : bj;   // 削除で位置がずれる
                r.insert(r.begin() + at, x);
                upd = true;
            }
        }
        if (!upd) break;
    }
}
inline int round_len(const vector<int>& r) { int s = 0; for (size_t i = 0; i < r.size(); i++) s += dist(r[i], r[(i + 1) % r.size()]); return s; }

struct BuildParam { double alpha; int K; double bal; };

vector<int> build_sequence(const BuildParam& bp) {
    double wmax = 0;
    for (int c = 0; c < C; c++) wmax = max(wmax, sqrt((double)D[c]));
    vector<int> tier(C);
    for (int c = 0; c < C; c++) tier[c] = clamp((int)floor(log2(bp.alpha * wmax / sqrt((double)D[c]))), 0, bp.K - 1);
    int anchor = 0;
    for (int c = 0; c < C; c++) if (D[c] > D[anchor]) anchor = c;
    tier[anchor] = 0;
    vector<vector<int>> rounds(1, vector<int>{anchor});
    vector<int> rlen(1, 0);
    for (int k = 0; k < bp.K; k++) {
        if (k > 0) {   // 複製（経路長の上限を超えそうなら諦める）
            long long tot = 0; for (int L : rlen) tot += L;
            if (tot * 2 > MAXL) return {};
            const int R = (int)rounds.size();
            for (int r = 0; r < R; r++) { rounds.push_back(rounds[r]); rlen.push_back(rlen[r]); }
        }
        vector<int> cells;
        for (int c = 0; c < C; c++) if (tier[c] == k && c != anchor) cells.push_back(c);
        // 錨から遠い順に挿入（遠いマスを先に置くと骨格ができ、近いマスは途中に安く入る）
        sort(cells.begin(), cells.end(), [&](int a, int b) { return dist(anchor, a) > dist(anchor, b); });
        double avg = 0;
        for (int L : rlen) avg += L;
        for (int x : cells) {
            avg = 0; for (int L : rlen) avg += L; avg /= rlen.size();
            int br = 0, bp_ = 1; double bc = 1e18;
            for (size_t r = 0; r < rounds.size(); r++) {
                const auto& rr = rounds[r];
                const int n = (int)rr.size();
                for (int i = 0; i < n; i++) {
                    int a = rr[i], b = rr[(i + 1) % n];
                    double c = dist(a, x) + dist(x, b) - dist(a, b) + bp.bal * (rlen[r] - avg);
                    if (c < bc) { bc = c; br = (int)r; bp_ = i + 1; }
                }
            }
            auto& rr = rounds[br];
            int a = rr[bp_ - 1], b = rr[bp_ % rr.size()];
            rlen[br] += dist(a, x) + dist(x, b) - dist(a, b);
            rr.insert(rr.begin() + bp_, x);
        }
        for (size_t r = 0; r < rounds.size(); r++) { improve_round(rounds[r]); rlen[r] = round_len(rounds[r]); }
    }
    long long tot = 0; for (int L : rlen) tot += L;
    if (tot > MAXL) return {};
    vector<int> P;
    for (auto& r : rounds) for (int c : r) P.push_back(c);
    return P;
}
// 訪問マス列 P を最短路でつないだ経路（巡回）。最後が (0,0) になるよう回す
vector<int> to_route(const vector<int>& P) {
    if (P.empty()) return {};
    vector<int> R;
    R.reserve(MAXL + 100);
    for (size_t i = 0; i < P.size(); i++) append_path(P[i], P[(i + 1) % P.size()], R);
    int p = -1;
    for (size_t t = 0; t < R.size(); t++) if (R[t] == 0) { p = (int)t; break; }
    if (p < 0) return {};
    rotate(R.begin(), R.begin() + p + 1, R.end());
    return R;
}

// ---------------------------------------------------------------------
//  仕上げの焼きなまし（templates/sa/3_annealing.cpp の約束）
//  手: 経路の 1 か所 R[i] = b を、R[i-1] と R[i+1] の両方に隣接する別のマス x に置き換える（経路長は不変）
//      R[i-1] == R[i+1]（行って戻る）なら x はその隣の任意のマス、斜めなら反対側の角
//  差分: マスごとに訪問時刻の昇順の列を持ち、間隔 g の寄与 D·g(g-1)/2 の変化だけを足す
//      b を時刻 i から外す: 間隔 g1, g2 が g1+g2 に繋がる → +D_b·g1·g2
//      x を時刻 i に足す : 間隔 h1+h2 が h1, h2 に割れる   → −D_x·h1·h2
//      平均汚れ = 合計 / L なので、差分も L で割る。b の訪問が 1 回しか無いなら動かさない（全マス訪問の制約）
//      経路の最後のマス R[L-1] = (0,0) は動かさない（(0,0) から出て (0,0) に戻る制約）
// ---------------------------------------------------------------------
constexpr bool MAXIMIZE = false;
vector<int> INIT_ROUTE;
struct Move { uint8_t type = 0; int i = 0, b = 0, x = 0; };
const char* MOVE_NAME[] = {"replace"};

struct State {
    static constexpr bool APPLY_THEN_UNDO = false;
    double score = 0;
    vector<int> R;
    vector<vector<int>> vis;   // マスごとの訪問時刻（昇順）
    void init(XorShift64&) { set_route(INIT_ROUTE); }   // 初期解は main で構築して INIT_ROUTE に入れておく
    void set_route(const vector<int>& route) {
        R = route; vis.assign(C, {});
        for (int t = 0; t < (int)R.size(); t++) vis[R[t]].push_back(t);
    }
    double full_score() const { return route_score(R); }
    // 時刻 i を挟む前後の訪問（巡回）までの距離 h1 = i - 前, h2 = 後 - i。v は i を含まないこと
    inline void around(const vector<int>& v, int i, long long& h1, long long& h2) const {
        const int L = (int)R.size();
        auto it = lower_bound(v.begin(), v.end(), i);
        int nx = it == v.end() ? v.front() + L : *it;
        int pv = it == v.begin() ? v.back() - L : *(it - 1);
        h1 = i - pv; h2 = nx - i;
    }
    bool propose(XorShift64& rng, Move& m, double) const {
        const int L = (int)R.size();
        const int i = rng.next_int(L);
        if (i == L - 1) return false;   // 最後は (0,0) に戻っていなければならない
        const int a = R[(i - 1 + L) % L], b = R[i], c = R[(i + 1) % L];
        if (vis[b].size() < 2) return false;
        int cand[4], k = 0;
        for (int d = 0; d < 4; d++) {
            int x = NB[a][d];
            if (x < 0 || x == b) continue;
            if (a == c) cand[k++] = x;
            else for (int e = 0; e < 4; e++) if (NB[x][e] == c) { cand[k++] = x; break; }
        }
        if (k == 0) return false;
        m.i = i; m.b = b; m.x = cand[rng.next_int(k)];
        return true;
    }
    double delta(const Move& m) const {
        const vector<int>& vb = vis[m.b];
        auto it = lower_bound(vb.begin(), vb.end(), m.i);   // *it == m.i
        const int L = (int)R.size();
        long long g1 = m.i - (it == vb.begin() ? vb.back() - L : *(it - 1));
        long long g2 = (it + 1 == vb.end() ? vb.front() + L : *(it + 1)) - m.i;
        long long h1, h2;
        around(vis[m.x], m.i, h1, h2);
        return ((double)D[m.b] * g1 * g2 - (double)D[m.x] * h1 * h2) / L;
    }
    void apply(const Move& m) {
        auto& vb = vis[m.b];
        vb.erase(lower_bound(vb.begin(), vb.end(), m.i));
        auto& vx = vis[m.x];
        vx.insert(lower_bound(vx.begin(), vx.end(), m.i), m.i);
        R[m.i] = m.x;
    }
};

// =====================================================================
//  フレームワーク共通部（通常は書き換えない）
// =====================================================================
inline double gain_of(double d) { return MAXIMIZE ? d : -d; }            // 改善量（正なら良くなる）
constexpr double GAIN_EPS = 1e-9;   // |gain| がこれ以下なら同点（浮動小数の丸めを改善と数えない）
inline bool better(double a, double b) { return MAXIMIZE ? a > b : a < b; }

// 採用判定 gain > T·log(u) 用の log(u) 表。4096 個（float 16KB）なので L1 に載る
constexpr int LOG_BITS = 12, LOG_SIZE = 1 << LOG_BITS;
const array<float, LOG_SIZE> LOG_U = [] {
    array<float, LOG_SIZE> t{};
    for (int i = 0; i < LOG_SIZE; i++) t[i] = (float)log((i + 0.5) / LOG_SIZE);
    return t;
}();

struct Stats {
    static constexpr int MT = 8;
    long long iter = 0, invalid = 0;
    array<long long, MT> tried{}, acc{}, imp{};
    void report() const {
        cerr << "[stat] iter=" << iter << " invalid=" << invalid << "\n";
        for (int t = 0; t < MT; t++) if (tried[t])
            cerr << "[stat]   " << setw(8) << (t < (int)size(MOVE_NAME) ? MOVE_NAME[t] : "?") << ": tried=" << tried[t]
                 << " acc=" << fixed << setprecision(2) << 100.0 * acc[t] / tried[t] << "%"
                 << " improve=" << 100.0 * imp[t] / tried[t] << "%\n";
    }
};

// 1 手試す。temp = 0 なら「悪化しない手だけ採用」（山登り）。採用したら true
template <class S>
inline bool step(S& s, XorShift64& rng, double temp, double progress, Stats& st) {
    Move m;
    if (!s.propose(rng, m, progress)) { st.invalid++; return false; }
    st.tried[m.type]++;
    if constexpr (S::APPLY_THEN_UNDO) {
        const double d = s.try_apply(m), g = gain_of(d);
        if (g >= 0 || g > temp * LOG_U[rng.next() & (LOG_SIZE - 1)]) {
            s.score += d; st.acc[m.type]++; st.imp[m.type] += g > GAIN_EPS; return true;
        }
        s.undo(m); return false;
    } else {
        const double d = s.delta(m), g = gain_of(d);
        if (g >= 0 || g > temp * LOG_U[rng.next() & (LOG_SIZE - 1)]) {
            s.apply(m); s.score += d; st.acc[m.type]++; st.imp[m.type] += g > GAIN_EPS; return true;
        }
        return false;
    }
}

// ★差分計算の自動検証（main の最初に呼ぶ。数 ms）
//   採用・却下に関係なく 1 手ずつ「delta の返り値」と「適用して全計算し直した変化量」を突き合わせる。
//   APPLY_THEN_UNDO の問題では undo で完全に戻るかも調べる。乱数の状態は前後で戻すので結果は変わらない
constexpr int VERIFY_MOVES = 300;
template <class S>
void verify_diff(XorShift64& rng) {
    if (VERIFY_MOVES <= 0) return;
    const XorShift64 saved = rng;
    static S w;
    w = S{}; w.init(rng); w.score = w.full_score();
    int bad = 0, tested = 0, undo_bad = 0;
    for (int k = 0; k < VERIFY_MOVES * 5 && tested < VERIFY_MOVES; k++) {
        Move m;
        if (!w.propose(rng, m, 0.0)) continue;
        const double before = w.full_score();
        double d;
        if constexpr (S::APPLY_THEN_UNDO) {
            if (tested % 2) {   // 半分は undo の検査
                d = w.try_apply(m); w.undo(m); tested++;
                if (fabs(w.full_score() - before) > 1e-6 * max(1.0, fabs(before)) && ++undo_bad <= 3)
                    cerr << "[verify] NG undo: type=" << (int)m.type << " before=" << before << " after_undo=" << w.full_score() << "\n";
                continue;
            }
            d = w.try_apply(m);
        } else {
            d = w.delta(m); w.apply(m);
        }
        w.score += d; tested++;
        const double act = w.full_score() - before;
        const double tol = 1e-7 * max(1.0, fabs(before)) + 1e-6 * max(fabs(d), fabs(act));
        if (fabs(act - d) > tol && ++bad <= 5)
            cerr << "[verify] NG type=" << (int)m.type << " delta=" << d << " actual=" << act << "\n";
    }
    if (bad || undo_bad) cerr << "[verify] ★差分がずれた手 " << bad << " / undo 不一致 " << undo_bad << " (検査 " << tested << " 手)\n";
    else cerr << "[verify] OK (" << tested << " 手を全計算と照合)\n";
    rng = saved;
}

// 温度の当たりを付ける: 現在解の周りで悪化幅 |gain| を集め、
//   T0 = 中央値の悪化が確率 p0 で、T1 = 下位 10% の悪化が確率 p1 で通る温度
template <class S>
pair<double, double> auto_temperature(S& s, XorShift64& rng, int samples = 2000, double p0 = 0.5, double p1 = 0.01) {
    const XorShift64 saved = rng;
    vector<double> worse;
    for (int k = 0; k < samples * 5 && (int)worse.size() < samples; k++) {
        Move m;
        if (!s.propose(rng, m, 0.0)) continue;
        double d;
        if constexpr (S::APPLY_THEN_UNDO) { d = s.try_apply(m); s.undo(m); }
        else d = s.delta(m);
        if (gain_of(d) < 0) worse.push_back(-gain_of(d));
    }
    rng = saved;
    if (worse.empty()) return {1.0, 1e-3};
    sort(worse.begin(), worse.end());
    double med = worse[worse.size() / 2], low = worse[worse.size() / 10];
    double T0 = med / -log(p0), T1 = max(low / -log(p1), T0 * 1e-4);
    return {T0, min(T1, T0)};
}

// 時間計測の間隔を 1 ブロック ≈ 0.2〜0.8ms に保つ（手が重い問題でも軽い問題でも時間超過しない）
inline void tune_block(int& block, double dt_ms) {
    if (dt_ms < 0.2 && block < (1 << 20)) block <<= 1;
    else if (dt_ms > 0.8 && block > 1) block >>= 1;
}

template <class S>
void final_check(const S& s, const Stats& st) {
    const double full = s.full_score();
    cerr << fixed << setprecision(4) << "[check] tracked=" << s.score << " full=" << full
         << (fabs(full - s.score) > 1e-6 * max(1.0, fabs(full)) ? "  ★ずれ: delta/apply にバグ" : "") << "\n";
    st.report();
    cerr << "[result] score=" << setprecision(4) << full << " iter=" << st.iter << " time=" << (int)timer.ms() << "ms\n";
}

// ------------------------------ 焼きなまし本体 ------------------------------
//  s を初期解として end_ms まで焼きなまし、見つけた最良解を s に残す
constexpr bool   EXP_COOLING    = true;   // false なら線形冷却
constexpr double KEEP_BEST_FROM = 0.5;    // 進捗がこれ以降だけ最良解をコピーして残す（前半のコピーを省く）

template <class S>
void anneal(S& s, XorShift64& rng, double end_ms, double T0, double T1, Stats& st, int log_lines = 10) {
    static S best;
    best = s;
    const double begin = timer.ms(), span = end_ms - begin;
    if (span <= 0) return;
    T0 = max(T0, 1e-12); T1 = min(max(T1, 1e-12), T0);
    double temp = T0, progress = 0, prev = begin, next_log = begin, last_log = begin;
    bool keeping = KEEP_BEST_FROM <= 0;
    int block = 64;
    long long win_iter = 0, win_acc = 0, last_iter = st.iter;
    if (log_lines > 0)
        cerr << fixed << "[SA] T0=" << setprecision(4) << T0 << " T1=" << T1 << " start=" << s.score << "\n"
             << "[SA]   time(ms)        iter    iter/s         temp          cur         best   acc%\n";
    while (true) {
        // 内側: 時間計測も温度更新もしない
        for (int k = 0; k < block; k++) {
            if (step(s, rng, temp, progress, st)) {
                win_acc++;
                if (keeping && better(s.score, best.score)) best = s;
            }
        }
        st.iter += block; win_iter += block;
        const double now = timer.ms();
        if (now >= end_ms) break;
        progress = (now - begin) / span;
        temp = EXP_COOLING ? T0 * pow(T1 / T0, progress) : T0 + (T1 - T0) * progress;
        if (!keeping && progress >= KEEP_BEST_FROM) { keeping = true; if (better(s.score, best.score)) best = s; }
        tune_block(block, now - prev);
        if (log_lines > 0 && now >= next_log) {
            const double ips = (st.iter - last_iter) / max(1e-9, (now - last_log) / 1000.0);
            cerr << "[SA] " << setw(10) << setprecision(0) << now << setw(12) << st.iter << setw(10) << (long long)ips
                 << setw(13) << setprecision(6) << temp << setprecision(4) << setw(13) << s.score << setw(13)
                 << (better(s.score, best.score) ? s.score : best.score) << setw(7) << setprecision(2)
                 << 100.0 * win_acc / max(1LL, win_iter) << "\n";
            next_log += span / log_lines; win_iter = win_acc = 0; last_iter = st.iter; last_log = now;
        }
        prev = now;
    }
    if (better(best.score, s.score)) s = best;
}

int main(int argc, char** argv) {
    const double TL = 1850;
    read_or_generate(argc, argv);
    all_pairs();
    const double lb = lower_bound_score();
    // 1) 初期解: 段の数 K と閾値の倍率 alpha を振って、実スコアが一番良いものを取る
    double best = 1e30; BuildParam bestp{1, 4, 0.02};
    int tried = 0;
    for (double a : {0.5, 0.6, 0.7, 0.85, 1.0, 1.2, 1.4}) {
        for (int K = 3; K <= 9; K++) {
            if (timer.ms() > TL * 0.35) break;
            auto R = to_route(build_sequence({a, K, 0.02}));
            tried++;
            if (R.empty() || (int)R.size() > MAXL) break;   // これ以上 K を増やしても長くなるだけ
            double sc = route_score(R);
            if (sc < best) { best = sc; bestp = {a, K, 0.02}; INIT_ROUTE = R; }
        }
    }
    cerr << fixed << setprecision(3) << "[build] N=" << N << " tried=" << tried << " best alpha=" << bestp.alpha << " K=" << bestp.K
         << " L=" << INIT_ROUTE.size() << " score=" << (long long)best << " ratio_to_LB=" << best / lb << " time=" << (int)timer.ms() << "ms\n";
    // 2) 仕上げの焼きなまし
    XorShift64 rng(20261206);
    verify_diff<State>(rng);
    static State s;
    s.init(rng); s.score = s.full_score();
    // 温度: 悪化幅の中央値が確率 0.2% で通る温度から始めて 1/100 まで（自動推定の既定 50% では熱すぎて経路が崩れる）
    const double T0 = auto_temperature(s, rng, 2000, 0.002).first, T1 = T0 / 100;
    Stats st;
    anneal(s, rng, TL, T0, T1, st, 5);
    // 出力
    string out;
    int cur = 0;
    for (int c : s.R) {
        int d = 0; while (d < 4 && NB[cur][d] != c) d++;
        if (d == 4) { cerr << "[check] ★隣でない移動\n"; break; }
        out += DIRC[d]; cur = c;
    }
    cout << out << "\n";
    const double fs = route_score(s.R);
    cerr << "[result] N=" << N << " L=" << s.R.size() << " end_at_origin=" << (cur == 0) << " score=" << (long long)llround(fs)
         << " LB=" << (long long)lb << " ratio=" << fs / lb << " build_ratio=" << best / lb << " iter=" << st.iter << " time=" << (int)timer.ms() << "ms\n";
}
