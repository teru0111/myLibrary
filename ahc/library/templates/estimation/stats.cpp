// =====================================================================
//  統計の小道具（推定・オンライン問題の下ごしらえ）     [C++20 / 単一ファイル / 入力不要で自己検査]
//  ---------------------------------------------------------------------
//  estimation.cpp（対話・疎な線形観測・フィルタ・バンディット）と組み合わせて使う、軽い部品集。
//    normal_pdf / normal_cdf / normal_quantile : 正規分布の密度・分布関数・分位点（Acklam 近似 + Newton 1 回）
//        ・「観測が区間 [a, b] に入る確率」= cdf(b) − cdf(a)（丸められた観測の尤度。AHC022 の温度、AHC016 の辺数）
//        ・「上側 5% の値」などの安全余裕の計算
//    RunningStat     : 平均・分散を 1 パスで更新（Welford 法）。merge で 2 つを合算。打ち切り判定の信頼区間に
//    RidgeLS         : 密な小さい最小二乗（特徴 d ≤ 数十）+ リッジ正則化。正規方程式をコレスキー分解で解く
//        ・観測を足すたびに O(d²)、解くのは O(d³)。パラメータの当てはめ、評価関数の重みの回帰
//    DiscreteBayes   : 候補が有限個の仮説の事後確率を対数で持つ。update(対数尤度) → MAP・事後確率・エントロピー
//        ・「隠れた値が K 通りのどれか」（AHC022 の出口の番号、AHC016 のグラフの番号、ノイズの大きさの推定）
//        ・entropy() で「次の質問でどれだけ不確かさが減るか」を比べて問い方を選べる
//    kmeans          : k-means++ で初期化して Lloyd 法。点群のクラスタリング（AHC018 の水源・家の束ね方、配送のまとめ）
//  cerr:
//    [check] 名前 ok=1 … 解析解・素朴な計算との比較
//    [result] all_checks_passed=1 なら全部 OK
// =====================================================================
#include <bits/stdc++.h>
using namespace std;

struct Timer {
    chrono::steady_clock::time_point st = chrono::steady_clock::now();
    double ms() const { return chrono::duration<double, milli>(chrono::steady_clock::now() - st).count(); }
};
struct XorShift64 {
    uint64_t x;
    explicit XorShift64(uint64_t seed = 88172645463325252ULL) {
        uint64_t z = seed + 0x9E3779B97F4A7C15ULL;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        x = (z ^ (z >> 31)) | 1;
    }
    inline uint64_t next() { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return x; }   // xorshift64 (13, 7, 17)
    inline uint32_t next_int(uint32_t n) { return (uint32_t)(((next() >> 32) * (uint64_t)n) >> 32); }
    inline double next_double() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    double normal() {   // 極座標法
        while (true) { double u = 2 * next_double() - 1, v = 2 * next_double() - 1, s = u * u + v * v; if (s > 0 && s < 1) return u * sqrt(-2 * log(s) / s); }
    }
};

// --------------------------- 正規分布の関数 --------------------------
inline double normal_pdf(double x, double mu = 0, double sd = 1) { const double z = (x - mu) / sd; return exp(-0.5 * z * z) / (sd * 2.5066282746310002); }
inline double normal_cdf(double x, double mu = 0, double sd = 1) { return 0.5 * erfc(-(x - mu) / (sd * M_SQRT2)); }
// 区間 [a, b] の確率の対数。裾で cdf(b) − cdf(a) が桁落ちするので、上側にあるときは上側確率どうしで引く
inline double normal_log_interval(double a, double b, double mu, double sd) {
    double za = (a - mu) / sd, zb = (b - mu) / sd, p;
    if (za > 0) p = 0.5 * (erfc(za / M_SQRT2) - erfc(zb / M_SQRT2));
    else p = 0.5 * (erfc(-zb / M_SQRT2) - erfc(-za / M_SQRT2));
    return log(max(p, 1e-300));
}
// 分位点: Acklam の有理近似（相対誤差 1e-9 程度）→ Newton 法 1 回で倍精度近くまで
inline double normal_quantile(double p, double mu = 0, double sd = 1) {
    static const double a[6] = {-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00};
    static const double b[5] = {-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01};
    static const double c[6] = {-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00};
    static const double d[4] = {7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00};
    p = clamp(p, 1e-300, 1 - 1e-16);
    double x;
    if (p < 0.02425) { double q = sqrt(-2 * log(p)); x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
    else if (p > 1 - 0.02425) { double q = sqrt(-2 * log(1 - p)); x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
    else { double q = p - 0.5, r = q * q; x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1); }
    const double e = normal_cdf(x) - p; x -= e / max(1e-300, normal_pdf(x));   // Newton 1 回
    return mu + sd * x;
}

// ----------------------------- RunningStat ---------------------------
struct RunningStat {
    long long n = 0; double mean = 0, m2 = 0, mn = 1e300, mx = -1e300;
    void add(double x) { n++; const double d = x - mean; mean += d / n; m2 += d * (x - mean); mn = min(mn, x); mx = max(mx, x); }
    double var() const { return n > 1 ? m2 / (n - 1) : 0; }   // 不偏分散
    double sd() const { return sqrt(var()); }
    double se() const { return n > 0 ? sd() / sqrt((double)n) : 1e300; }   // 平均の標準誤差
    void merge(const RunningStat& o) {   // Chan らの合算式
        if (o.n == 0) return;
        if (n == 0) { *this = o; return; }
        const double d = o.mean - mean; const long long t = n + o.n;
        mean += d * o.n / t; m2 += o.m2 + d * d * (double)n * o.n / t; n = t; mn = min(mn, o.mn); mx = max(mx, o.mx);
    }
};

// ------------------------------- RidgeLS -----------------------------
//  min Σ w_i (y_i − x_i·β)² + λ|β|²。add(x, y, w) で XᵀX と Xᵀy を足し込み、solve() で β を返す
struct RidgeLS {
    int d; vector<double> A, b;   // A = XᵀWX（d×d）、b = XᵀWy
    explicit RidgeLS(int d_) : d(d_), A(d_ * d_, 0), b(d_, 0) {}
    void add(const vector<double>& x, double y, double w = 1) {
        for (int i = 0; i < d; i++) { b[i] += w * x[i] * y; for (int j = 0; j < d; j++) A[i * d + j] += w * x[i] * x[j]; }
    }
    vector<double> solve(double lambda = 1e-9) const {
        vector<double> L(A);
        for (int i = 0; i < d; i++) L[i * d + i] += lambda;
        for (int j = 0; j < d; j++) {   // コレスキー分解 L Lᵀ（下三角に上書き）
            double s = L[j * d + j]; for (int k = 0; k < j; k++) s -= L[j * d + k] * L[j * d + k];
            L[j * d + j] = sqrt(max(s, 1e-300));
            for (int i = j + 1; i < d; i++) { double t = L[i * d + j]; for (int k = 0; k < j; k++) t -= L[i * d + k] * L[j * d + k]; L[i * d + j] = t / L[j * d + j]; }
        }
        vector<double> z(d), beta(d);
        for (int i = 0; i < d; i++) { double t = b[i]; for (int k = 0; k < i; k++) t -= L[i * d + k] * z[k]; z[i] = t / L[i * d + i]; }
        for (int i = d - 1; i >= 0; i--) { double t = z[i]; for (int k = i + 1; k < d; k++) t -= L[k * d + i] * beta[k]; beta[i] = t / L[i * d + i]; }
        return beta;
    }
};

// ----------------------------- DiscreteBayes -------------------------
struct DiscreteBayes {
    vector<double> lw;   // 対数の重み（正規化しない）
    explicit DiscreteBayes(int k) : lw(k, 0.0) {}
    explicit DiscreteBayes(const vector<double>& prior) : lw(prior.size()) { for (size_t i = 0; i < prior.size(); i++) lw[i] = log(max(prior[i], 1e-300)); }
    // loglik(k) = 仮説 k のもとでの今回の観測の対数尤度
    template <class F> void update(F&& loglik) {
        double mx = -1e300;
        for (size_t k = 0; k < lw.size(); k++) { lw[k] += loglik((int)k); mx = max(mx, lw[k]); }
        for (auto& v : lw) v -= mx;   // 桁あふれ防止
    }
    vector<double> posterior() const {
        vector<double> p(lw.size()); double s = 0;
        for (size_t k = 0; k < lw.size(); k++) { p[k] = exp(lw[k]); s += p[k]; }
        for (auto& v : p) v /= s;
        return p;
    }
    int map() const { return (int)(max_element(lw.begin(), lw.end()) - lw.begin()); }
    double entropy() const { double h = 0; for (double p : posterior()) if (p > 0) h -= p * log(p); return h; }   // nat
};

// -------------------------------- kmeans -----------------------------
//  pts: n 点 × dim 次元（行優先でフラット）。戻り値: 各点の所属。centers に中心、戻り値の inertia に二乗距離の和
struct KMeansResult { vector<int> label; vector<double> centers; double inertia; int iters; };
KMeansResult kmeans(const vector<double>& pts, int dim, int k, XorShift64& rng, int max_iter = 100) {
    const int n = (int)pts.size() / dim;
    auto d2 = [&](int i, const double* c) { double s = 0; for (int t = 0; t < dim; t++) { double v = pts[i * dim + t] - c[t]; s += v * v; } return s; };
    KMeansResult R; R.centers.assign((size_t)k * dim, 0); R.label.assign(n, 0);
    // k-means++: 既存の中心から遠い点ほど選ばれやすく
    vector<double> best(n, 1e300);
    int first = rng.next_int(n); copy(&pts[first * dim], &pts[first * dim] + dim, &R.centers[0]);
    for (int c = 1; c < k; c++) {
        double tot = 0;
        for (int i = 0; i < n; i++) { best[i] = min(best[i], d2(i, &R.centers[(c - 1) * dim])); tot += best[i]; }
        double u = rng.next_double() * tot; int pick = n - 1;
        for (int i = 0; i < n; i++) { u -= best[i]; if (u <= 0) { pick = i; break; } }
        copy(&pts[pick * dim], &pts[pick * dim] + dim, &R.centers[c * dim]);
    }
    // Lloyd 法
    vector<double> sum((size_t)k * dim); vector<int> cnt(k);
    for (R.iters = 1; R.iters <= max_iter; R.iters++) {
        bool changed = false; R.inertia = 0;
        for (int i = 0; i < n; i++) {
            int bc = 0; double bd = 1e300;
            for (int c = 0; c < k; c++) { double v = d2(i, &R.centers[c * dim]); if (v < bd) { bd = v; bc = c; } }
            if (R.label[i] != bc || R.iters == 1) { changed |= R.label[i] != bc; R.label[i] = bc; }
            R.inertia += bd;
        }
        if (!changed && R.iters > 1) break;
        fill(sum.begin(), sum.end(), 0); fill(cnt.begin(), cnt.end(), 0);
        for (int i = 0; i < n; i++) { cnt[R.label[i]]++; for (int t = 0; t < dim; t++) sum[R.label[i] * dim + t] += pts[i * dim + t]; }
        for (int c = 0; c < k; c++) {
            if (cnt[c] == 0) { int i = rng.next_int(n); copy(&pts[i * dim], &pts[i * dim] + dim, &R.centers[c * dim]); continue; }   // 空のクラスタは点を 1 つ取り直す
            for (int t = 0; t < dim; t++) R.centers[c * dim + t] = sum[c * dim + t] / cnt[c];
        }
    }
    return R;
}

// =====================================================================
int main() {
    Timer timer; XorShift64 rng(31); bool all_ok = true;
    auto report = [&](const char* name, bool ok, const string& extra = "") {
        all_ok &= ok; cerr << "[check] " << left << setw(14) << name << " ok=" << ok << (extra.empty() ? "" : "  " + extra) << "\n";
    };
    {   // 正規分布: 既知の値、quantile(cdf(x)) = x、区間確率の裾
        double e = 0;
        for (int t = 0; t < 10000; t++) { double p = 1e-12 + (1 - 2e-12) * rng.next_double(); e = max(e, fabs(normal_cdf(normal_quantile(p)) - p) / min(p, 1 - p)); }
        const bool known = fabs(normal_cdf(1.959963984540054) - 0.975) < 1e-12 && fabs(normal_quantile(0.975) - 1.959963984540054) < 1e-9;
        const double tail = normal_log_interval(8, 9, 0, 1), tail_ref = log(0.5 * (erfc(8 / M_SQRT2) - erfc(9 / M_SQRT2)));
        ostringstream os; os << scientific << setprecision(1) << "max rel err of cdf(quantile(p))=" << e << " log P(8<Z<9)=" << fixed << setprecision(3) << tail;
        report("normal", known && e < 1e-9 && fabs(tail - tail_ref) < 1e-9, os.str());
    }
    {   // RunningStat: 2 パスの計算と、分割して merge したものが一致
        vector<double> v(100000); for (auto& x : v) x = 1e6 + rng.normal() * 3;   // 平均が大きくても桁落ちしない
        RunningStat a, b, all; for (size_t i = 0; i < v.size(); i++) { all.add(v[i]); (i < 30000 ? a : b).add(v[i]); }
        a.merge(b);
        double m = accumulate(v.begin(), v.end(), 0.0) / v.size(), s2 = 0; for (double x : v) s2 += (x - m) * (x - m); s2 /= v.size() - 1;
        ostringstream os; os << fixed << setprecision(4) << "var=" << all.var() << " (two-pass " << s2 << ")";
        report("RunningStat", fabs(all.mean - m) < 1e-6 && fabs(all.var() - s2) < 1e-6 && fabs(a.var() - s2) < 1e-6 && a.n == all.n, os.str());
    }
    {   // RidgeLS: y = 3 + 2x1 − x2 + 0.5x3 + ノイズ から係数を復元
        RidgeLS ls(4); const vector<double> truth = {3, 2, -1, 0.5};
        for (int t = 0; t < 5000; t++) {
            vector<double> x = {1, rng.normal(), rng.normal(), rng.normal()};
            double y = 0; for (int i = 0; i < 4; i++) y += truth[i] * x[i];
            ls.add(x, y + 0.1 * rng.normal());
        }
        auto beta = ls.solve(1e-6); double e = 0; for (int i = 0; i < 4; i++) e = max(e, fabs(beta[i] - truth[i]));
        ostringstream os; os << fixed << setprecision(4) << "beta=" << beta[0] << "," << beta[1] << "," << beta[2] << "," << beta[3] << " max_err=" << e;
        report("RidgeLS", e < 0.01, os.str());
    }
    {   // DiscreteBayes: 隠れた番号 k（10 通り）の値 μ_k = 10k に N(0, 15²) のノイズが乗った観測。素朴な正規化と一致し、当たるか
        int correct = 0; double max_diff = 0;
        for (int trial = 0; trial < 200; trial++) {
            const int K = 10, truth = rng.next_int(K); DiscreteBayes db(K); vector<double> naive(K, 1.0);
            for (int t = 0; t < 30; t++) {
                const double z = 10 * truth + 15 * rng.normal();
                db.update([&](int k) { double d = (z - 10 * k) / 15; return -0.5 * d * d; });
                double s = 0; for (int k = 0; k < K; k++) { naive[k] *= normal_pdf(z, 10 * k, 15); s += naive[k]; } for (auto& v : naive) v /= s;
            }
            auto p = db.posterior(); for (int k = 0; k < K; k++) max_diff = max(max_diff, fabs(p[k] - naive[k]));
            correct += db.map() == truth;
        }
        ostringstream os; os << "MAP correct " << correct << "/200, max |posterior - naive|=" << scientific << setprecision(1) << max_diff;
        report("DiscreteBayes", correct > 150 && max_diff < 1e-9, os.str());   // 30 回の観測で平均の標準誤差 2.7 → 隣との距離 10 なので 9 割以上当たる
    }
    {   // kmeans: 5 つの塊（中心がはっきり離れている）を正しく分けられるか。ラベルの対応は多数決で取る
        const int K = 5, PER = 400; vector<double> pts; vector<int> truth;
        const double cx[K] = {10, 80, 50, 20, 85}, cy[K] = {10, 15, 50, 85, 80};
        for (int c = 0; c < K; c++) for (int i = 0; i < PER; i++) { pts.push_back(cx[c] + 4 * rng.normal()); pts.push_back(cy[c] + 4 * rng.normal()); truth.push_back(c); }
        double best_acc = 0; int iters = 0;
        for (int rep = 0; rep < 3; rep++) {   // k-means++ でも稀に悪い初期値になるので、数回やって inertia 最小を採るのが普通
            auto R = kmeans(pts, 2, K, rng);
            vector<vector<int>> m(K, vector<int>(K, 0)); for (size_t i = 0; i < truth.size(); i++) m[R.label[i]][truth[i]]++;
            int ok = 0; for (int c = 0; c < K; c++) ok += *max_element(m[c].begin(), m[c].end());
            best_acc = max(best_acc, (double)ok / truth.size()); iters = R.iters;
        }
        ostringstream os; os << fixed << setprecision(3) << "best accuracy=" << best_acc << " iters=" << iters;
        report("kmeans", best_acc > 0.99, os.str());
    }
    cerr << "[result] all_checks_passed=" << all_ok << " time=" << fixed << setprecision(0) << timer.ms() << "ms\n";
}
