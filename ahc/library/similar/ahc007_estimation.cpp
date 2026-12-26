// =====================================================================
//  類題検証: AHC007 "Online MST"  [C++20 / 単一ファイル]
//  ⑤ 推定テンプレート（estimation_template.cpp）の汎用部（Interactor など）を「無改変で」貼り付け、
//     問題固有の判断（モンテカルロのシナリオ投票）だけを書いたもの。入力が空なら生成ケース＋模擬ジャッジで動く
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
    inline int range(int l, int r) { return l + (int)next_int((uint32_t)(r - l + 1)); }
    inline double next_double() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    double normal() {   // Box-Muller
        double u = max(1e-300, next_double()), v = next_double();
        return sqrt(-2 * log(u)) * cos(2 * M_PI * v);
    }
};

// ----------------------------- Interactor ----------------------------
//  本番: send() で 1 行出力して flush、recv() で読む。
//  模擬: send() の内容を judge 関数に渡し、返り値を recv() で返す。
//  → 解法側は本番か模擬かを意識せずに書ける。
struct Interactor {
    bool simulate = false;
    function<string(const string&)> judge;   // 模擬時: 出力 1 行 → 応答（空可）
    string pending;
    long long sent = 0;
    void send(const string& line) {
        sent++;
        if (simulate) pending = judge(line);
        else cout << line << '\n' << flush;   // 対話問題は flush 忘れで TLE になる
    }
    template <class T> T recv() {
        T v{};
        if (simulate) { istringstream ss(pending); ss >> v; }
        else cin >> v;
        return v;
    }
};

// ------------------------ SparseLinearEstimator ----------------------
//  未知量 x[0..N)、観測 k: y_k ≈ Σ_{i∈S_k} x_i （重み wt_k）
//  update(): Kaczmarz 法（残差を S_k に等分配）→ 事前値 prior[] へ割合 shrink だけ寄せる
//  計算量: 1 パス O(Σ|S_k|)。メモリ: 観測の添字をフラット配列で保持（ヒープ断片化なし）
struct SparseLinearEstimator {
    int n;
    vector<double> x, prior;
    vector<int> cnt, idx, off{0};
    vector<double> y;
    double lo = -1e18, hi = 1e18;   // 値の範囲（分かっていれば必ず入れる）
    XorShift64 rng{777};

    explicit SparseLinearEstimator(int n_, double init) : n(n_), x(n_, init), prior(n_, init), cnt(n_, 0) {}
    double predict(const vector<int>& S) const { double s = 0; for (int i : S) s += x[i]; return s; }
    void add(const vector<int>& S, double obs) {
        for (int i : S) { idx.push_back(i); cnt[i]++; }
        off.push_back((int)idx.size()); y.push_back(obs);
    }
    int size() const { return (int)y.size(); }
    void kaczmarz_pass(double lr) {
        int m = size();
        for (int it = 0; it < m; it++) {
            int k = rng.next_int(m), a = off[k], b = off[k + 1];
            double pr = 0;
            for (int t = a; t < b; t++) pr += x[idx[t]];          // 毎回計算し直す（キャッシュは古くなる）
            double step = lr * (y[k] - pr) / (b - a);
            for (int t = a; t < b; t++) x[idx[t]] += step;
        }
        for (auto& v : x) v = clamp(v, lo, hi);
    }
    // 事前値へ寄せる。未観測の未知量は事前値そのものにする
    void shrink_to_prior(double rate) {
        for (int i = 0; i < n; i++) x[i] += (cnt[i] ? rate : 1.0) * (prior[i] - x[i]);
    }
};

// ------------------------- PrequentialSelector -----------------------
//  各モデルの「観測前の予測」と実測の相対二乗誤差を累積し、小さいモデルを選ぶ。
//  学習データ上の当てはまりで比べると自由度の高いモデルが必ず勝つが、
//  これは未来の観測で比べるので過学習したモデルが選ばれにくい。
struct PrequentialSelector {
    vector<double> err;
    double decay;
    explicit PrequentialSelector(int k, double decay_ = 1.0) : err(k, 0.0), decay(decay_) {}
    void record(int model, double predicted, double observed) {
        double r = (predicted - observed) / max(1e-9, fabs(observed));
        err[model] = err[model] * decay + r * r;
    }
    int best() const { return (int)(min_element(err.begin(), err.end()) - err.begin()); }
};

// UCB 型の楽観ボーナス: 訪問の少ない選択肢を安く見せる。scale は序盤ほど大きく
inline double ucb_bonus(double scale, int visits) { return scale / sqrt(1.0 + visits); }

// ----------------------------- GridDijkstra --------------------------
//  H x W グリッド、辺 ID: 横 (i,j)-(i,j+1) = i*(W-1)+j、縦 (i,j)-(i+1,j) = H*(W-1) + i*W + j
struct GridDijkstra {
    int H, W;
    static constexpr int DI[4] = {-1, 1, 0, 0}, DJ[4] = {0, 0, -1, 1};
    static constexpr char DC[4] = {'U', 'D', 'L', 'R'};
    vector<double> dist; vector<int> prv;
    GridDijkstra(int h, int w) : H(h), W(w), dist(h * w), prv(h * w) {}
    int num_edges() const { return H * (W - 1) + (H - 1) * W; }
    int edge(int i, int j, int d) const {
        if (d == 0) return H * (W - 1) + (i - 1) * W + j;
        if (d == 1) return H * (W - 1) + i * W + j;
        if (d == 2) return i * (W - 1) + j - 1;
        return i * (W - 1) + j;
    }
    // 戻り値: 移動文字列。out_edges に経路の辺 ID
    string run(int s, int t, const vector<double>& cost, vector<int>& out_edges) {
        fill(dist.begin(), dist.end(), 1e18);
        priority_queue<pair<double, int>, vector<pair<double, int>>, greater<>> pq;
        dist[s] = 0; pq.push({0, s});
        while (!pq.empty()) {
            auto [dd, u] = pq.top(); pq.pop();
            if (dd > dist[u]) continue;
            if (u == t) break;
            int i = u / W, j = u % W;
            for (int d = 0; d < 4; d++) {
                int ni = i + DI[d], nj = j + DJ[d];
                if (ni < 0 || ni >= H || nj < 0 || nj >= W) continue;
                double nd = dd + cost[edge(i, j, d)];
                if (nd < dist[ni * W + nj]) { dist[ni * W + nj] = nd; prv[ni * W + nj] = d; pq.push({nd, ni * W + nj}); }
            }
        }
        string path; out_edges.clear();
        for (int v = t; v != s;) {
            int d = prv[v], i = v / W - DI[d], j = v % W - DJ[d];
            path += DC[d]; out_edges.push_back(edge(i, j, d)); v = i * W + j;
        }
        reverse(path.begin(), path.end()); reverse(out_edges.begin(), out_edges.end());
        return path;
    }
};

// ------------------------------ IDWField -----------------------------
//  推定値 = (prior·w0 + Σ w_i·v_i) / (w0 + Σ w_i)、w_i = R0² / (d_i² + R0²/4)²
//  R0 は「どのくらい離れた観測まで信じるか」。観測が無い場所は事前値に戻る。O(観測数)
struct IDWField {
    vector<array<double, 3>> pts;   // x, y, 値
    double prior, R0;
    IDWField(double prior_, double R0_) : prior(prior_), R0(R0_) {}
    void add(double x, double y, double v) { pts.push_back({x, y, v}); }
    double operator()(double x, double y) const {
        double w0 = 1.0 / (R0 * R0 * 4), ws = w0, s = prior * w0;
        for (auto& p : pts) {
            double d2 = (p[0] - x) * (p[0] - x) + (p[1] - y) * (p[1] - y) + R0 * R0 * 0.25;
            double w = R0 * R0 / (d2 * d2); ws += w; s += w * p[2];
        }
        return s / ws;
    }
};
// 1 回ごとに固定費 C がかかり、累積が未知の閾値 S を超えたら終わる操作（AHC018 の掘削など）の増分。
//   打つ回数 ≈ S/Δ、打ち過ぎ ≈ Δ/2 なので、C·S/Δ + Δ/2 を最小にする Δ = √(2·C·S)。
//   S の見込み scale が外れていたときのため、累積 × grow 以上にもする
inline double probe_step(double C, double scale, double cum, double grow = 0.15) {
    return max({1.0, sqrt(2.0 * C * max(scale, cum)), cum * grow});
}

// ------------------------------ hungarian ----------------------------
//  a[i][j] = 行 i を列 j に割り当てるコスト。戻り値 res[i] = 行 i の列。O(n^3)
vector<int> hungarian(const vector<vector<double>>& a) {
    int n = (int)a.size();
    vector<double> u(n + 1), v(n + 1); vector<int> p(n + 1), way(n + 1);
    for (int i = 1; i <= n; i++) {
        p[0] = i; int j0 = 0; vector<double> minv(n + 1, 1e300); vector<char> used(n + 1, 0);
        do {
            used[j0] = 1; int i0 = p[j0], j1 = 0; double delta = 1e300;
            for (int j = 1; j <= n; j++) if (!used[j]) {
                double cur = a[i0 - 1][j - 1] - u[i0] - v[j];
                if (cur < minv[j]) { minv[j] = cur; way[j] = j0; }
                if (minv[j] < delta) { delta = minv[j]; j1 = j; }
            }
            for (int j = 0; j <= n; j++) { if (used[j]) { u[p[j]] += delta; v[j] -= delta; } else minv[j] -= delta; }
            j0 = j1;
        } while (p[j0] != 0);
        do { int j1 = way[j0]; p[j0] = p[j1]; j0 = j1; } while (j0);
    }
    vector<int> res(n);
    for (int j = 1; j <= n; j++) res[p[j] - 1] = j - 1;
    return res;
}

// ---------------------------- ParticleFilter -------------------------
//  State は任意。predict(粒子, rng) で遷移、loglik(粒子) で観測の対数尤度を与える。
//  有効粒子数 1/Σw² が閾値を下回ったときだけ系統リサンプリング（多様性を保つ）
template <class State>
struct ParticleFilter {
    vector<State> ps; vector<double> lw;   // 粒子と対数重み
    ParticleFilter(int n, function<State(XorShift64&)> init, XorShift64& rng) { for (int i = 0; i < n; i++) ps.push_back(init(rng)); lw.assign(n, 0); }
    template <class F> void predict(F&& f, XorShift64& rng) { for (auto& p : ps) f(p, rng); }
    template <class F> void update(F&& loglik) { for (size_t i = 0; i < ps.size(); i++) lw[i] += loglik(ps[i]); normalize(); }
    void normalize() { double mx = *max_element(lw.begin(), lw.end()); for (auto& x : lw) x -= mx; }
    vector<double> weights() const {
        vector<double> w(ps.size()); double s = 0;
        for (size_t i = 0; i < ps.size(); i++) { w[i] = exp(lw[i]); s += w[i]; }
        for (auto& x : w) x /= s;
        return w;
    }
    double ess() const { auto w = weights(); double s = 0; for (double x : w) s += x * x; return 1.0 / s; }
    void resample_if_needed(XorShift64& rng, double ratio = 0.5) {
        if (ess() >= ratio * ps.size()) return;
        auto w = weights(); int n = (int)ps.size();
        vector<State> np; np.reserve(n);
        double step = 1.0 / n, u = rng.next_double() * step, c = w[0]; int k = 0;
        for (int i = 0; i < n; i++) { double t = u + i * step; while (t > c && k + 1 < n) c += w[++k]; np.push_back(ps[k]); }
        ps.swap(np); lw.assign(n, 0);
    }
    template <class F> double mean(F&& f) const { auto w = weights(); double s = 0; for (size_t i = 0; i < ps.size(); i++) s += w[i] * f(ps[i]); return s; }
};


#ifdef TUNE
inline double P(const char* k, double d) { const char* v = getenv(k); return v ? atof(v) : d; }
#else
inline double P(const char*, double d) { return d; }
#endif
const double P_SAMPLES = P("SAMPLES", 64), P_A = P("A", 0.13), P_THETA = P("THETA", 0.5);

// =====================================================================
//  問題固有部: AHC007 "Online MST"
//  辺 i（長さ l_i が判明）を採用するか:
//    両端がすでにつながっていれば不採用。そうでなければ、まだ長さの分からない後続の辺の長さを
//    [d(1+a), d(3−a)] から乱数で決めた「シナリオ」を SAMPLES 本作り、各シナリオで
//    「採用済みの辺 + l_i より短い後続の辺」だけで両端がつながるかを Union-Find で調べる。
//    つながらないシナリオの割合が θ 以上なら採用（後で高くつく可能性が高い）
//  連結性: 後続の辺を全部使ってもつながらないなら、どのシナリオでもつながらない → 必ず採用される
//  ⑤ の Interactor で本番（標準入出力）と模擬ジャッジを切り替える
// =====================================================================
constexpr int NV = 400, ME = 1995;
int VX[NV], VY[NV], EU[ME], EV[ME], ED[ME];
int TRUEL[ME];

struct SimpleUF {
    array<int, NV> p;
    void init() { iota(p.begin(), p.end(), 0); }
    int find(int x) { while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; } return x; }
    bool unite(int a, int b) { a = find(a); b = find(b); if (a == b) return false; p[a] = b; return true; }
};
// 生成: 400 点、完全グラフの MST を 5 回取って合併した辺集合をシャッフル
void generate(uint64_t seed) {
    mt19937_64 mt(seed);
    for (int i = 0; i < NV; i++) {
        while (true) {
            int x = (int)(mt() % 801), y = (int)(mt() % 801); bool ok = true;
            for (int k = 0; k < i; k++) if ((x - VX[k]) * (x - VX[k]) + (y - VY[k]) * (y - VY[k]) <= 25) { ok = false; break; }
            if (ok) { VX[i] = x; VY[i] = y; break; }
        }
    }
    vector<tuple<int, int, int>> all;
    for (int a = 0; a < NV; a++) for (int b = a + 1; b < NV; b++) all.push_back({(int)llround(hypot(VX[a] - VX[b], VY[a] - VY[b])), a, b});
    sort(all.begin(), all.end());
    vector<char> taken(all.size(), 0);
    vector<pair<int, int>> es;
    for (int r = 0; r < 5; r++) {
        SimpleUF uf; uf.init();
        for (size_t k = 0; k < all.size(); k++) if (!taken[k]) { auto [d, a, b] = all[k]; if (uf.unite(a, b)) { taken[k] = 1; es.push_back({a, b}); } }
    }
    shuffle(es.begin(), es.end(), mt);
    for (int i = 0; i < ME; i++) {
        EU[i] = es[i].first; EV[i] = es[i].second;
        int d = (int)llround(hypot(VX[EU[i]] - VX[EV[i]], VY[EU[i]] - VY[EV[i]]));
        TRUEL[i] = d + (int)(mt() % (2 * d + 1));
    }
}

int main(int argc, char** argv) {
    Timer timer;
    Interactor io;
    if (!(cin >> VX[0] >> VY[0])) {
        generate(argc >= 2 ? strtoull(argv[1], nullptr, 10) : 0);
        io.simulate = true;
        cerr << "[info] no input: generated\n";
    } else {
        for (int i = 1; i < NV; i++) cin >> VX[i] >> VY[i];
        for (int i = 0; i < ME; i++) cin >> EU[i] >> EV[i];
    }
    for (int i = 0; i < ME; i++) ED[i] = (int)llround(hypot(VX[EU[i]] - VX[EV[i]], VY[EU[i]] - VY[EV[i]]));
    vector<int> adopted;
    int cur_i = 0;
    io.judge = [&](const string& line) { if (line == "1") adopted.push_back(cur_i); return string(); };   // 模擬: 採用を記録するだけ

    XorShift64 rng(20261205);
    SimpleUF base; base.init();
    const int SAMPLES = (int)P_SAMPLES; const double A = P_A, THETA = P_THETA;
    vector<float> samp((size_t)SAMPLES * ME);   // シナリオごとの後続の辺の長さ（最初にまとめて引く）
    for (int s = 0; s < SAMPLES; s++) for (int j = 0; j < ME; j++) samp[(size_t)s * ME + j] = (float)(ED[j] * (1 + A + (2 - 2 * A) * rng.next_double()));
    long long total = 0;
    for (int i = 0; i < ME; i++) {
        cur_i = i;
        int l = io.simulate ? TRUEL[i] : io.recv<int>();
        bool adopt = false;
        if (base.find(EU[i]) != base.find(EV[i])) {
            int disconnected = 0;
            for (int s = 0; s < SAMPLES; s++) {
                SimpleUF uf = base;
                const float* sl = &samp[(size_t)s * ME];
                for (int j = i + 1; j < ME; j++) if (sl[j] < l) uf.unite(EU[j], EV[j]);
                disconnected += uf.find(EU[i]) != uf.find(EV[i]);
            }
            adopt = disconnected >= THETA * SAMPLES;
        }
        if (adopt) { base.unite(EU[i], EV[i]); total += l; }
        io.send(adopt ? "1" : "0");
    }
    if (io.simulate) {
        // 検証: 連結か、真の長さでの MST と比べた得点
        SimpleUF chk; chk.init(); int comps = NV; long long A_ = 0;
        for (int i : adopted) { if (chk.unite(EU[i], EV[i])) comps--; A_ += TRUEL[i]; }
        vector<int> ord(ME); iota(ord.begin(), ord.end(), 0); sort(ord.begin(), ord.end(), [](int a, int b) { return TRUEL[a] < TRUEL[b]; });
        SimpleUF mst; mst.init(); long long B = 0; for (int e : ord) if (mst.unite(EU[e], EV[e])) B += TRUEL[e];
        cerr << "[result] connected=" << (comps == 1) << " A=" << A_ << " B=" << B << " score=" << (comps == 1 ? llround(1e8 * B / A_) : 0)
             << " time=" << (int)timer.ms() << "ms\n";
    }
}
