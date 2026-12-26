// =====================================================================
//  ⑤ オンライン推定テンプレート（対話 + 疎線形観測の推定 + モデル選択 + 探索）
//  [C++20 / 単一ファイル]
//  ---------------------------------------------------------------------
//  想定: 「行動 → ノイズ付きの観測値」を繰り返し、隠れたパラメータを推定しながら
//        行動の質を上げていく問題（AHC003 型。観測が未知量の和で表せるもの全般）
//  部品:
//    Timer / XorShift64
//    Interactor            : 本番（標準入出力・flush）と模擬ジャッジを同じ呼び出しで切り替え
//    SparseLinearEstimator : 観測 y ≈ Σ_{i∈S} x_i を Kaczmarz 法で当てはめ、事前値へリッジで寄せる
//    PrequentialSelector   : 複数モデルを並走させ「観測前の予測誤差」の累積で選ぶ
//    ucb_bonus             : 訪問回数に応じた楽観ボーナス
//    GridDijkstra          : 辺コスト配列からの最短路（経路の辺 ID も返す）
//    IDWField              : 散らばった観測点から距離の逆数で重み付けした補間。弱い事前値つき（AHC018）
//    probe_step            : 1 回ごとに固定費 C がかかる「少しずつ叩いて閾値を探る」操作の増分の目安
//    hungarian             : 最小費用の完全割当 O(n^3)。対数事後確率の和が最大の順列を求めるのに使う（AHC022）
//    ParticleFilter        : 重み付き粒子 + 系統リサンプリング（有効粒子数が減ったときだけ）
//    KalmanFilter<NX,NZ>   : 線形ガウスの状態推定（等速運動の追跡、ドリフトする未知量）
//    ThompsonBernoulli / ThompsonGaussian : 事後分布から引いて腕を選ぶバンディット
//    mcmc                  : メトロポリス・ヘイスティングス法で事後分布から標本を引く
//  デモ: 20x20 グリッドの未知の辺コスト（行/列ごとに似た値）を経路長の観測から学習。
//        「辺ごと独立」と「行・列で共有」の 2 モデルを並走させ、良い方を自動で選ぶ。
//        入力が空ならデモ（模擬ジャッジ）として動く。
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
    inline uint64_t next() { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return x; }   // xorshift64 (13, 7, 17)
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

// ---------------------------- KalmanFilter ---------------------------
//  線形ガウスの状態推定: x' = F x + 雑音(Q)、観測 z = H x + 雑音(R)。NX, NZ は小さい（〜4）前提で素朴な行列演算。
//  粒子フィルタより軽く、モデルが線形なら最適。等速運動の追跡、ドリフトする未知量の推定など
template <int NX, int NZ>
struct KalmanFilter {
    using MX = array<array<double, NX>, NX>;
    array<double, NX> x{};
    MX P{}, F{}, Q{};
    array<array<double, NX>, NZ> Hm{};
    array<array<double, NZ>, NZ> R{};
    void predict() {
        array<double, NX> nx{}; MX FP{}, nP{};
        for (int i = 0; i < NX; i++) for (int k = 0; k < NX; k++) nx[i] += F[i][k] * x[k];
        for (int i = 0; i < NX; i++) for (int j = 0; j < NX; j++) for (int k = 0; k < NX; k++) FP[i][j] += F[i][k] * P[k][j];
        for (int i = 0; i < NX; i++) for (int j = 0; j < NX; j++) { double s = Q[i][j]; for (int k = 0; k < NX; k++) s += FP[i][k] * F[j][k]; nP[i][j] = s; }
        x = nx; P = nP;
    }
    void update(const array<double, NZ>& z) {
        // S = H P Hᵀ + R、K = P Hᵀ S⁻¹（S は NZ×NZ をガウス消去で逆行列）
        array<array<double, NZ>, NX> PHt{};
        for (int i = 0; i < NX; i++) for (int a = 0; a < NZ; a++) for (int k = 0; k < NX; k++) PHt[i][a] += P[i][k] * Hm[a][k];
        array<array<double, 2 * NZ>, NZ> S{};
        for (int a = 0; a < NZ; a++) { for (int b = 0; b < NZ; b++) { double s = R[a][b]; for (int k = 0; k < NX; k++) s += Hm[a][k] * PHt[k][b]; S[a][b] = s; } S[a][NZ + a] = 1; }
        for (int c = 0; c < NZ; c++) {
            int p = c; for (int r = c + 1; r < NZ; r++) if (fabs(S[r][c]) > fabs(S[p][c])) p = r;
            swap(S[c], S[p]);
            const double inv = 1.0 / S[c][c];
            for (auto& v : S[c]) v *= inv;
            for (int r = 0; r < NZ; r++) if (r != c) { const double f = S[r][c]; for (int k = 0; k < 2 * NZ; k++) S[r][k] -= f * S[c][k]; }
        }
        array<array<double, NZ>, NX> K{};
        for (int i = 0; i < NX; i++) for (int b = 0; b < NZ; b++) for (int a = 0; a < NZ; a++) K[i][b] += PHt[i][a] * S[a][NZ + b];
        array<double, NZ> y{};
        for (int a = 0; a < NZ; a++) { y[a] = z[a]; for (int k = 0; k < NX; k++) y[a] -= Hm[a][k] * x[k]; }
        for (int i = 0; i < NX; i++) for (int a = 0; a < NZ; a++) x[i] += K[i][a] * y[a];
        MX KH{}, nP{};   // P ← (I − K H) P
        for (int i = 0; i < NX; i++) for (int k = 0; k < NX; k++) for (int a = 0; a < NZ; a++) KH[i][k] += K[i][a] * Hm[a][k];
        for (int i = 0; i < NX; i++) for (int j = 0; j < NX; j++) { double v = P[i][j]; for (int k = 0; k < NX; k++) v -= KH[i][k] * P[k][j]; nP[i][j] = v; }
        P = nP;
    }
};

// -------------------------- Thompson サンプリング --------------------
//  多腕バンディット: 各腕の事後分布から 1 つずつ値を引き、最大の腕を選ぶ。UCB より調整が要らず、
//  「どの選択肢が当たりか分からないまま試しながら稼ぐ」場面（候補の評価、パラメータの選択）で使える
//  ・ThompsonBernoulli: 成功/失敗の観測。事後 Beta(1 + 成功, 1 + 失敗)
//  ・ThompsonGaussian : 実数の観測（雑音の分散 noise² を既知とみなす）。事後 N(平均, noise²/(n + n0))
inline double sample_gamma(XorShift64& r, double k) {   // Marsaglia–Tsang（k < 1 は k+1 から変換）
    if (k < 1) return sample_gamma(r, k + 1) * pow(max(1e-300, r.next_double()), 1.0 / k);
    const double d = k - 1.0 / 3, c = 1 / sqrt(9 * d);
    while (true) {
        double z, v;
        do { z = r.normal(); v = 1 + c * z; } while (v <= 0);
        v = v * v * v;
        const double u = r.next_double();
        if (u < 1 - 0.0331 * z * z * z * z || log(max(1e-300, u)) < 0.5 * z * z + d * (1 - v + log(v))) return d * v;
    }
}
struct ThompsonBernoulli {
    vector<double> s, f;
    explicit ThompsonBernoulli(int k) : s(k, 0), f(k, 0) {}
    int choose(XorShift64& r) const {
        int b = 0; double bv = -1;
        for (int i = 0; i < (int)s.size(); i++) { double g1 = sample_gamma(r, 1 + s[i]), g2 = sample_gamma(r, 1 + f[i]), v = g1 / (g1 + g2); if (v > bv) { bv = v; b = i; } }
        return b;
    }
    void observe(int i, bool ok) { (ok ? s : f)[i] += 1; }
};
struct ThompsonGaussian {
    vector<double> sum; vector<int> n;
    double noise, mu0, n0;   // 事前: 平均 mu0、「n0 回ぶんの観測」の重み
    ThompsonGaussian(int k, double noise_, double mu0_ = 0, double n0_ = 1) : sum(k, 0), n(k, 0), noise(noise_), mu0(mu0_), n0(n0_) {}
    int choose(XorShift64& r) const {
        int b = 0; double bv = -1e300;
        for (int i = 0; i < (int)n.size(); i++) {
            const double m = (sum[i] + mu0 * n0) / (n[i] + n0), sd = noise / sqrt(n[i] + n0), v = m + sd * r.normal();
            if (v > bv) { bv = v; b = i; }
        }
        return b;
    }
    void observe(int i, double y) { sum[i] += y; n[i]++; }
};

// ------------------------------- MCMC --------------------------------
//  メトロポリス・ヘイスティングス法: 事後分布 p(x) ∝ exp(logp(x)) から標本を引く。
//  propose は対称な提案（x の一部を少し動かす）。burn_in 回は捨て、以降 thin 回ごとに visit(x) を呼ぶ。
//  正規化できない事後分布（尤度がシミュレーションでしか書けない等）の期待値・不確かさを見積もるのに使う
template <class X, class LogP, class Prop, class Visit>
double mcmc(X x, LogP&& logp, Prop&& propose, Visit&& visit, int iters, int burn_in, int thin, XorShift64& r) {
    double lp = logp(x); long long acc = 0;
    for (int it = 0; it < iters; it++) {
        X y = x; propose(y, r);
        const double ly = logp(y);
        if (ly >= lp || log(max(1e-300, r.next_double())) < ly - lp) { x = std::move(y); lp = ly; acc++; }
        if (it >= burn_in && (it - burn_in) % thin == 0) visit(x);
    }
    return (double)acc / iters;   // 採択率（0.2〜0.5 くらいが目安。高すぎれば提案を大きく、低すぎれば小さく）
}

// =====================================================================
//  デモ: 未知の辺コストのグリッドで最短路クエリ（AHC003 の縮小版）
// =====================================================================
int main() {
    Timer timer;
    constexpr int H = 20, W = 20, Q = 500;
    constexpr double TIME_LIMIT_MS = 900;
    XorShift64 rng(2026);
    GridDijkstra gd(H, W);
    const int NE = gd.num_edges();

    // ---- 隠れた真値（行/列ごとの基準値 + 揺らぎ）と模擬ジャッジ ----
    vector<double> truth(NE);
    for (int i = 0; i < H; i++) { int base = rng.range(2000, 8000); for (int j = 0; j < W - 1; j++) truth[i * (W - 1) + j] = base + rng.range(-800, 800); }
    for (int j = 0; j < W; j++) { int base = rng.range(2000, 8000); for (int i = 0; i < H - 1; i++) truth[gd.edge(i, j, 1)] = base + rng.range(-800, 800); }
    Interactor io;
    io.simulate = true;   // 本番では false にして、クエリを cin から読む
    int cur_s = 0;
    double ratio_sum = 0, ratio_win = 0;
    io.judge = [&](const string& path) {     // 経路 → 真の長さ × U[0.9,1.1]
        int i = cur_s / W, j = cur_s % W; double len = 0;
        static const char* MV = "UDLR";
        for (char c : path) { int d = (int)(strchr(MV, c) - MV); len += truth[gd.edge(i, j, d)]; i += gd.DI[d]; j += gd.DJ[d]; }
        return to_string(llround(len * (0.9 + 0.2 * rng.next_double())));
    };

    // ---- モデル 0: 辺ごと独立（事前値 = 全体平均）/ モデル 1: 行・列で共有（事前値 = その線の平均）----
    vector<SparseLinearEstimator> est(2, SparseLinearEstimator(NE, 5000));
    for (auto& e : est) { e.lo = 1000; e.hi = 9000; }
    auto line_of = [&](int e) { return e < H * (W - 1) ? e / (W - 1) : H + (e - H * (W - 1)) % W; };
    auto refresh_prior = [&](int m) {
        auto& E = est[m];
        if (m == 0) { double s = 0; for (double v : E.x) s += v; fill(E.prior.begin(), E.prior.end(), s / NE); return; }
        vector<double> sw(H + W, 0.5), sx(H + W, 0.5 * 5000);   // 訪問回数で重み付けした線平均（弱い事前 5000）
        for (int e = 0; e < NE; e++) { sw[line_of(e)] += E.cnt[e]; sx[line_of(e)] += E.cnt[e] * E.x[e]; }
        for (int e = 0; e < NE; e++) E.prior[e] = sx[line_of(e)] / sw[line_of(e)];
    };
    PrequentialSelector sel(2);
    vector<double> cost(NE), dummy(NE);
    vector<int> pe, true_pe;

    for (int k = 0; k < Q; k++) {
        int s, t;
        do { s = rng.next_int(H * W); t = rng.next_int(H * W); } while (abs(s / W - t / W) + abs(s % W - t % W) < 8);
        int m = k < 20 ? 1 : sel.best();
        double scale = 600.0 * (1.0 - (double)k / Q);
        for (int e = 0; e < NE; e++) cost[e] = max(1.0, est[m].x[e] - ucb_bonus(scale, est[m].cnt[e]));
        string path = gd.run(s, t, cost, pe);
        cur_s = s;
        io.send(path);
        double obs = io.recv<double>();
        for (int mm = 0; mm < 2; mm++) { sel.record(mm, est[mm].predict(pe), obs); est[mm].add(pe, obs); }

        // 評価（模擬時のみ真値が分かる）
        double best = 0, got = 0;
        gd.run(s, t, truth, true_pe); for (int e : true_pe) best += truth[e];
        for (int e : pe) got += truth[e];
        ratio_sum += best / got; ratio_win += best / got;

        // 残り時間を残りクエリで等分して学習
        double until = timer.ms() + (TIME_LIMIT_MS - timer.ms()) / (Q - k);
        int rounds = 0;
        do {
            for (int mm = 0; mm < 2; mm++) { est[mm].kaczmarz_pass(0.25); refresh_prior(mm); est[mm].shrink_to_prior(0.3); }
            rounds++;
        } while (timer.ms() < until && rounds < 10);

        if ((k + 1) % 100 == 0) {
            double err[2] = {0, 0};
            for (int mm = 0; mm < 2; mm++) for (int e = 0; e < NE; e++) err[mm] += fabs(est[mm].x[e] - truth[e]) / NE;
            cerr << fixed << setprecision(4) << "[k=" << setw(3) << k + 1 << "] opt/got(win)=" << ratio_win / 100
                 << " model=" << m << " preq_err(indep/line)=" << setprecision(3) << sel.err[0] << "/" << sel.err[1]
                 << setprecision(0) << " |x-true|(indep/line)=" << err[0] << "/" << err[1] << " time=" << timer.ms() << "ms\n";
            ratio_win = 0;
        }
    }
    cerr << "[result] avg opt/got=" << setprecision(4) << ratio_sum / Q << " selected=" << sel.best() << "\n";

    // ---- 追加部品の確認: IDWField で滑らかな場の補間、probe_step の刻み ----
    {
        IDWField f(0.0, 10.0);
        auto truth2 = [](double x, double y) { return 100 * sin(x / 15) + 100 * cos(y / 20); };
        for (int k = 0; k < 200; k++) { double x = rng.next_double() * 100, y = rng.next_double() * 100; f.add(x, y, truth2(x, y)); }
        double err = 0;
        for (int k = 0; k < 100; k++) { double x = rng.next_double() * 100, y = rng.next_double() * 100; err += fabs(f(x, y) - truth2(x, y)); }
        cerr << "[idw] 200 points, mean |error| on a field of amplitude 200 = " << setprecision(1) << err / 100 << "\n";
        // ハンガリアン: 総当たりと一致するか
        int bad = 0;
        for (int t = 0; t < 300; t++) {
            int n = 1 + rng.next_int(6); vector<vector<double>> a(n, vector<double>(n));
            for (auto& r : a) for (auto& x : r) x = rng.next_int(100);
            auto res = hungarian(a); double c = 0; for (int i = 0; i < n; i++) c += a[i][res[i]];
            vector<int> pm(n); iota(pm.begin(), pm.end(), 0); double best = 1e18;
            do { double sm = 0; for (int i = 0; i < n; i++) sm += a[i][pm[i]]; best = min(best, sm); } while (next_permutation(pm.begin(), pm.end()));
            bad += fabs(c - best) > 1e-9;
        }
        cerr << "[hungarian] 300 random cases vs brute force: mismatches=" << bad << "\n";
        // 粒子フィルタ: 1 次元の等速運動 x' = x + v + 雑音、観測 = x + N(0, 5²) を 1000 粒子で追跡
        struct PS { double x, v; };
        ParticleFilter<PS> pf(1000, [](XorShift64& r) { return PS{r.next_double() * 100, r.normal() * 2}; }, rng);
        double tx = 50, tv = 1.3, se = 0, so = 0;
        for (int t = 0; t < 100; t++) {
            tx += tv + rng.normal() * 0.3;
            double z = tx + rng.normal() * 5;
            pf.predict([](PS& p, XorShift64& r) { p.x += p.v + r.normal() * 0.3; p.v += r.normal() * 0.05; }, rng);
            pf.update([&](const PS& p) { double d = (z - p.x) / 5; return -0.5 * d * d; });
            pf.resample_if_needed(rng);
            double est = pf.mean([](const PS& p) { return p.x; });
            if (t >= 20) { se += (est - tx) * (est - tx); so += (z - tx) * (z - tx); }
        }
        cerr << "[particle] RMSE filter=" << setprecision(2) << sqrt(se / 80) << " vs raw observation=" << sqrt(so / 80) << "\n";
        cerr << "[probe_step] C=1,S~200 -> " << setprecision(0) << probe_step(1, 200, 0) << "  C=128,S~1000 -> " << probe_step(128, 1000, 0) << "\n";
        // カルマンフィルタ: 粒子フィルタと同じ等速運動を状態 (x, v) で追跡
        {
            KalmanFilter<2, 1> kf;
            kf.x = {50, 0}; kf.P[0][0] = 1e4; kf.P[1][1] = 4;
            kf.F[0][0] = 1; kf.F[0][1] = 1; kf.F[1][1] = 1;
            kf.Q[0][0] = 0.09; kf.Q[1][1] = 0.0025;
            kf.Hm[0][0] = 1; kf.R[0][0] = 25;
            double kx = 50, kv = 1.3, ke = 0, ko = 0;
            for (int t = 0; t < 100; t++) {
                kx += kv + rng.normal() * 0.3;
                const double z = kx + rng.normal() * 5;
                kf.predict(); kf.update({z});
                if (t >= 20) { ke += (kf.x[0] - kx) * (kf.x[0] - kx); ko += (z - kx) * (z - kx); }
            }
            cerr << "[kalman] RMSE filter=" << setprecision(2) << sqrt(ke / 80) << " vs raw observation=" << sqrt(ko / 80) << " (estimated v=" << kf.x[1] << ", true 1.3)\n";
        }
        // Thompson サンプリング: 当たり確率が未知の 10 本の腕を 3000 回引く。一様に引く場合との後悔（取り逃した期待値）を比べる
        {
            vector<double> pr(10); for (auto& v : pr) v = rng.next_double() * 0.6;
            const double pbest = *max_element(pr.begin(), pr.end());
            ThompsonBernoulli tb(10);
            double regret_ts = 0, regret_uni = 0;
            for (int t = 0; t < 3000; t++) {
                const int a = tb.choose(rng); tb.observe(a, rng.next_double() < pr[a]); regret_ts += pbest - pr[a];
                regret_uni += pbest - pr[rng.next_int(10)];
            }
            cerr << "[thompson] regret over 3000 pulls: thompson=" << setprecision(1) << regret_ts << " uniform=" << regret_uni << "\n";
        }
        // MCMC: 観測 20 個 ~ N(mu, 3²)、事前 mu ~ N(0, 10²) の事後平均を標本で求め、解析解と比べる
        {
            vector<double> obs(20); const double mu_true = 7.3;
            for (auto& v : obs) v = mu_true + 3 * rng.normal();
            auto logp = [&](double mu) { double l = -mu * mu / 200; for (double v : obs) l -= (v - mu) * (v - mu) / 18; return l; };
            double sum = 0; int cnt = 0;
            const double acc = mcmc(0.0, logp, [](double& m, XorShift64& r) { m += r.normal() * 1.0; }, [&](double m) { sum += m; cnt++; }, 60000, 5000, 10, rng);
            double so = 0; for (double v : obs) so += v;
            const double post = (so / 9) / (20.0 / 9 + 1.0 / 100);
            cerr << "[mcmc] posterior mean: samples=" << setprecision(3) << sum / cnt << " exact=" << post << " acceptance=" << setprecision(2) << acc << "\n";
        }
    }
}
