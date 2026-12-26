// =====================================================================
//  AHC022 "Exploring Another Space"  [C++20 / 単一ファイル]
//  ⑤ 推定テンプレート（ベイズ更新・対話ラッパー・ハンガリアン法）を適用
//  ---------------------------------------------------------------------
//  配置: 型 0 = 出口セルに q 段階の符号値 (0, a, 2a, ...) を置き、残りを調和平滑化
//        型 1 = 1 点を高温 A、その対蹠点を 0 に固定して調和平滑化（なだらかな山）
//        型 2 = 低周波のなめらかな場（トーラス上の正弦波 q 個の和を [0, A] に正規化）。配置コストが L に依らず小さい
//        調和平滑化 = 固定セル以外を 4 近傍の平均で反復更新（配置コスト Σ差² を最小にする）
//  計測: ワームホール i ごとに出口 j の対数事後確率を持つ。
//        候補オフセット d のうち「重み上位の候補ペアを見分ける度合い ÷ 計測コスト」最大で計測し、
//        ガウス尤度（0 と 1000 の打ち切りは累積分布で）で更新。最大事後確率 ≥ 1-δ で次へ。
//        確定した出口は以降のワームホールの事前確率を下げる（順列なので）
//  回答: 対数事後確率の和が最大の順列をハンガリアン法で求める
//  設定選択: 型・段階数・振幅・δ の候補ごとに、実行時に模擬計測して期待評価値が最大のものを使う
//  モード: 入力が空 → 内部生成ケース＋模擬ジャッジ（seed=引数）。入力あり → 本番の対話（flush）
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
    double normal() { double u = max(1e-300, next_double()), v = next_double(); return sqrt(-2 * log(u)) * cos(2 * M_PI * v); }
};
#ifdef TUNE
inline double P(const char* k, double d) { const char* v = getenv(k); return v ? atof(v) : d; }
#else
inline double P(const char*, double d) { return d; }
#endif

// ----------------------------- ハンガリアン法 ------------------------
//  最小費用の完全割当（n×n）。O(n^3)。戻り値 res[i] = 行 i に割り当てる列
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

// =====================================================================
int L, N, S;
vector<int> EY, EX;   // 出口セル
inline int wrap(int x) { x %= L; return x < 0 ? x + L : x; }

// ------------------------------ 配置 ----------------------------------
struct Config { int type; int q; int amp; double delta; int nb = 0; };   // nb=1: 型 0 で出口の上下左右も符号にする
vector<int> build_field(const Config& c, XorShift64& rng) {
    vector<double> f(L * L, 0); vector<char> fixed(L * L, 0);
    if (c.type == 0) {
        for (int j = 0; j < N; j++) {
            for (int k = 0; k < (c.nb ? 5 : 1); k++) {
                const int OY[5] = {0, -1, 1, 0, 0}, OX[5] = {0, 0, 0, -1, 1};
                int v = wrap(EY[j] + OY[k]) * L + wrap(EX[j] + OX[k]);
                if (fixed[v]) continue;
                int lv = c.q <= 1 ? 0 : (int)rng.next_int(c.q);
                f[v] = c.q <= 1 ? 0 : (double)c.amp * lv / (c.q - 1); fixed[v] = 1;
            }
        }
    } else if (c.type == 2) {
        // 低周波のなめらかな場: トーラス上の正弦波 q 個（周波数 1〜2）をランダムな位相で重ね、[0, amp] に正規化
        vector<array<double, 4>> modes;   // ky, kx, 位相, 重み
        const int KS[6][2] = {{1, 0}, {0, 1}, {1, 1}, {1, -1}, {2, 0}, {0, 2}};
        for (int m = 0; m < max(1, c.q); m++) modes.push_back({(double)KS[m % 6][0], (double)KS[m % 6][1], rng.next_double() * 2 * M_PI, 1.0 / (1 + m / 2)});
        double lo = 1e18, hi = -1e18;
        for (int i = 0; i < L; i++) for (int j = 0; j < L; j++) {
            double v = 0;
            for (auto& md : modes) v += md[3] * sin(2 * M_PI * (md[0] * i + md[1] * j) / L + md[2]);
            f[i * L + j] = v; lo = min(lo, v); hi = max(hi, v);
        }
        for (auto& v : f) v = (v - lo) / (hi - lo) * c.amp;
        vector<int> p(L * L);
        for (int v = 0; v < L * L; v++) p[v] = clamp((int)llround(f[v]), 0, 1000);
        return p;
    } else {
        int h = (L / 2) * L + L / 2, cold = 0;
        f[h] = c.amp; fixed[h] = 1; f[cold] = 0; fixed[cold] = 1;
        for (int v = 0; v < L * L; v++) if (!fixed[v]) f[v] = c.amp * 0.5;
    }
    // 調和平滑化（Gauss-Seidel）。L ≤ 50 なので 2500 マス × 反復
    int iters = (int)P("SMOOTH", 600);
    for (int it = 0; it < iters; it++)
        for (int i = 0; i < L; i++) for (int j = 0; j < L; j++) {
            int v = i * L + j; if (fixed[v]) continue;
            f[v] = 0.25 * (f[wrap(i - 1) * L + j] + f[wrap(i + 1) * L + j] + f[i * L + wrap(j - 1)] + f[i * L + wrap(j + 1)]);
        }
    vector<int> p(L * L);
    for (int v = 0; v < L * L; v++) p[v] = clamp((int)llround(f[v]), 0, 1000);
    return p;
}
long long placement_cost(const vector<int>& p) {
    long long c = 0;
    for (int i = 0; i < L; i++) for (int j = 0; j < L; j++) {
        long long a = p[i * L + j], b = p[wrap(i + 1) * L + j], d = p[i * L + wrap(j + 1)];
        c += (a - b) * (a - b) + (a - d) * (a - d);
    }
    return c;
}

// ------------------------------ 尤度 ----------------------------------
inline double norm_cdf(double z) { return 0.5 * erfc(-z * M_SQRT1_2); }
// 観測 v（0〜1000 に打ち切り・丸め）が平均 mu から出る対数尤度
inline double loglik(int v, double mu) {
    double s = sqrt((double)S * S + 1.0 / 12);   // 整数への丸めの分散も足す（S が小さいときに効く）
    if (v <= 0) return log(max(1e-300, norm_cdf((0.5 - mu) / s)));
    if (v >= 1000) return log(max(1e-300, 1 - norm_cdf((999.5 - mu) / s)));
    double z = (v - mu) / s; return -0.5 * z * z;
}

// ------------------------------ 計測エンジン --------------------------
//  measure(i, dy, dx) → 観測値。戻り値: 回答と計測コスト
struct Outcome { vector<int> E; long long mcost = 0; int nmeas = 0; };
template <class Measure>
Outcome run_measurement(const vector<int>& p, const Config& c, Measure&& measure, int budget = 10000) {
    Outcome out;
    vector<vector<double>> lp(N, vector<double>(N, 0));   // 対数尤度の和（最終割当に使う）
    vector<double> lprior(N, 0);                          // 確定済み出口のペナルティ（計測の判断だけに使う）
    vector<char> taken(N, 0);
    // 候補オフセット: 小さい菱形（型 0）/ 高温点を指すオフセット（型 1、出口候補ごとに計算）
    vector<pair<int, int>> diamond;
    int R = (int)P("RADIUS", 2);
    for (int dy = -R; dy <= R; dy++) for (int dx = -R; dx <= R; dx++) if (abs(dy) + abs(dx) <= R) diamond.push_back({dy, dx});
    int hy = L / 2, hx = L / 2;
    auto toff = [&](int d) { d = wrap(d); return d > L / 2 ? d - L : d; };   // (-L/2, L/2] に
    int remaining = budget;
    vector<double> w(N);
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) lprior[j] = taken[j] ? log(P("TAKENW", 1e-3)) : 0;
        int cap = max(1, (int)(remaining / (N - i) * P("CAPMUL", 3.0)));
        for (int m = 0; m < cap && remaining > 0; m++) {
            double mx = -1e300, sum = 0;
            for (int j = 0; j < N; j++) mx = max(mx, lp[i][j] + lprior[j]);
            for (int j = 0; j < N; j++) { w[j] = exp(lp[i][j] + lprior[j] - mx); sum += w[j]; }
            for (int j = 0; j < N; j++) w[j] /= sum;
            if (*max_element(w.begin(), w.end()) >= 1 - c.delta) break;
            // 候補オフセットを集める
            vector<pair<int, int>> cand = diamond;
            if (c.type == 2) {   // 低周波の場は近くを測っても同じ情報 → 周期の 1/8〜1/4 離れた位置も候補に
                for (int r : {max(1, L / 8), max(2, L / 4)})
                    for (auto [uy, ux] : {pair{1, 0}, {0, 1}, {-1, 0}, {0, -1}, {1, 1}, {1, -1}, {-1, 1}, {-1, -1}})
                        cand.push_back({uy * r, ux * r});
            }
            if (c.type == 1) {
                vector<int> idx(N); iota(idx.begin(), idx.end(), 0);
                partial_sort(idx.begin(), idx.begin() + min(N, 8), idx.end(), [&](int a, int b) { return w[a] > w[b]; });
                for (int k = 0; k < min(N, 8); k++) {
                    int j = idx[k];
                    for (auto [ey, ex] : diamond) cand.push_back({toff(hy - EY[j] + ey), toff(hx - EX[j] + ex)});
                }
            }
            // 評価: 重み上位 K 候補のペアをどれだけ見分けられるか（Bhattacharyya 型）÷ 計測コスト
            //   gain(d) = Σ_{j<k} w_j w_k (1 − exp(−(μ_j(d) − μ_k(d))² / (8 S²)))
            //   同じ位置を測り続けても値が近い候補同士は分かれないので、別の位置を選ぶようになる
            const int TOPK = min(N, (int)P("TOPK", 16));
            vector<int> top(N); iota(top.begin(), top.end(), 0);
            partial_sort(top.begin(), top.begin() + TOPK, top.end(), [&](int a, int b) { return w[a] > w[b]; });
            double best = -1; int by = 0, bx = 0;
            const double inv8s2 = 1.0 / (8.0 * S * S);
            double mu[64];
            for (auto [dy, dx] : cand) {
                for (int k = 0; k < TOPK; k++) { int j = top[k]; mu[k] = p[wrap(EY[j] + dy) * L + wrap(EX[j] + dx)]; }
                double g = 0;
                for (int a = 0; a < TOPK; a++) for (int b = a + 1; b < TOPK; b++) {
                    double d = mu[a] - mu[b];
                    g += w[top[a]] * w[top[b]] * (1 - exp(-d * d * inv8s2));
                }
                g /= (10 + abs(dy) + abs(dx));
                if (g > best) { best = g; by = dy; bx = dx; }
            }
            if (best <= 1e-12) break;   // どこを測っても区別できない
            int v = measure(i, by, bx);
            out.mcost += 100LL * (10 + abs(by) + abs(bx)); out.nmeas++; remaining--;
            for (int j = 0; j < N; j++) lp[i][j] += loglik(v, p[wrap(EY[j] + by) * L + wrap(EX[j] + bx)]);
        }
        int bj = 0;
        for (int j = 1; j < N; j++) if (lp[i][j] + lprior[j] > lp[i][bj] + lprior[bj]) bj = j;
        taken[bj] = 1;
    }
    // ハンガリアン: 各行を正規化した対数事後確率の和を最大化
    vector<vector<double>> cost(N, vector<double>(N));
    for (int i = 0; i < N; i++) {
        double mx = *max_element(lp[i].begin(), lp[i].end()), s = 0;
        for (int j = 0; j < N; j++) s += exp(lp[i][j] - mx);
        for (int j = 0; j < N; j++) cost[i][j] = -(lp[i][j] - mx - log(s));
    }
    out.E = hungarian(cost);
    return out;
}
inline double eval_value(long long pc, long long mc, int wrong) { return 1e14 * pow(0.8, wrong) / (pc + mc + 1e5); }

// ------------------------------ 模擬 ----------------------------------
struct SimResult { double value; int wrong; long long pc, mc; int nmeas; };
SimResult simulate(const vector<int>& p, const Config& c, XorShift64& rng) {
    vector<int> A(N); iota(A.begin(), A.end(), 0);
    for (int i = N - 1; i > 0; i--) swap(A[i], A[rng.next_int(i + 1)]);
    auto meas = [&](int i, int dy, int dx) {
        double val = p[wrap(EY[A[i]] + dy) * L + wrap(EX[A[i]] + dx)] + rng.normal() * S;
        return clamp((int)llround(val), 0, 1000);
    };
    Outcome o = run_measurement(p, c, meas);
    int wrong = 0; for (int i = 0; i < N; i++) wrong += o.E[i] != A[i];
    long long pc = placement_cost(p);
    return {eval_value(pc, o.mcost, wrong), wrong, pc, o.mcost, o.nmeas};
}

int main(int argc, char** argv) {
    Timer timer;
    bool local = false;
    vector<int> trueA;
    uint64_t seed = argc >= 2 ? strtoull(argv[1], nullptr, 10) : 0;
    if (!(cin >> L >> N >> S)) {
        local = true;
        mt19937_64 mt(seed);
        L = 10 + (int)(mt() % 41); N = 60 + (int)(mt() % 41); int s = 1 + (int)(mt() % 30); S = s * s;
        set<pair<int, int>> used;
        while ((int)used.size() < N) used.insert({(int)(mt() % L), (int)(mt() % L)});
        for (auto [y, x] : used) { EY.push_back(y); EX.push_back(x); }
        trueA.resize(N); iota(trueA.begin(), trueA.end(), 0); shuffle(trueA.begin(), trueA.end(), mt);
        cerr << "[info] no input: generated\n";
    } else {
        EY.resize(N); EX.resize(N);
        for (int j = 0; j < N; j++) cin >> EY[j] >> EX[j];
    }
    cerr << "[info] L=" << L << " N=" << N << " S=" << S << "\n";

    // ---- 設定の候補を模擬計測で比べる ----
    XorShift64 rng(20261205);
    vector<Config> cands;
    const double DELTA = P("DELTA", 0.003);
    // S に合いそうな順に並べる（選択の時間が足りなくなっても有望なものは評価済みになるように）
    vector<Config> small_s, large_s;
    for (double k : {3.0, 1.5, 6.0, 10.0}) for (int q : {2, 3, 5})
        small_s.push_back({0, q, (int)min(1000.0, max(4.0, k * S * (q - 1))), DELTA, 0});
    for (int amp : {1000, 700}) large_s.push_back({0, 2, amp, DELTA, 1});         // 出口＋上下左右に 0/A の符号
    for (int amp : {1000}) large_s.push_back({0, 2, amp, DELTA, 0});
    for (int q : {3, 4}) large_s.push_back({2, q, 1000, DELTA, 0});               // 低周波の場
    large_s.push_back({1, 0, 1000, DELTA, 0});                                     // 高温点
    if (S >= (int)P("LARGE_S", 100)) { cands = large_s; cands.insert(cands.end(), small_s.begin(), small_s.end()); }
    else { cands = small_s; cands.insert(cands.end(), large_s.begin(), large_s.end()); }
    const double CHOOSE_MS = P("CHOOSE_MS", 1800);   // 制限 4 秒。本番の計測にも時間を残す
    Config best_c = cands[0]; double best_v = -1; vector<int> best_p;
    int sims = (int)P("SIMS", 2);
    for (auto& c : cands) {
        if (timer.ms() > CHOOSE_MS) break;
        XorShift64 frng(777);   // 本番と同じ配置を使うため、配置の乱数は固定
        vector<int> p = build_field(c, frng);
        double lv = 0; SimResult last{};
        int done = 0;
        for (int t = 0; t < sims && (t == 0 || timer.ms() < CHOOSE_MS); t++) { last = simulate(p, c, rng); lv += log(max(1e-300, last.value)); done++; }
        lv /= done;
        if (lv > best_v) { best_v = lv; best_c = c; best_p = p; }
        cerr << "[choose] type=" << c.type << " q=" << c.q << " amp=" << c.amp << " nb=" << c.nb << " -> value=" << (long long)exp(lv)
             << " (wrong=" << last.wrong << " pc=" << last.pc << " mc=" << last.mc << " meas=" << last.nmeas << ")\n";
    }
    cerr << "[info] chosen type=" << best_c.type << " q=" << best_c.q << " amp=" << best_c.amp << " nb=" << best_c.nb << " time=" << (int)timer.ms() << "ms\n";

    // ---- 本番（または模擬ジャッジ） ----
    const vector<int>& p = best_p;
    long long pc = placement_cost(p);
    if (!local) {
        for (int i = 0; i < L; i++) for (int j = 0; j < L; j++) cout << p[i * L + j] << (j + 1 < L ? ' ' : '\n');
        cout << flush;
    }
    XorShift64 jrng(seed * 31 + 7);
    auto meas = [&](int i, int dy, int dx) {
        if (local) {
            double val = p[wrap(EY[trueA[i]] + dy) * L + wrap(EX[trueA[i]] + dx)] + jrng.normal() * S;
            return clamp((int)llround(val), 0, 1000);
        }
        cout << i << ' ' << dy << ' ' << dx << '\n' << flush;
        int v; cin >> v;
        if (v < 0) exit(0);
        return v;
    };
    Outcome o = run_measurement(p, best_c, meas);
    if (!local) {
        cout << "-1 -1 -1\n";
        for (int i = 0; i < N; i++) cout << o.E[i] << '\n';
        cout << flush;
    } else {
        int wrong = 0; for (int i = 0; i < N; i++) wrong += o.E[i] != trueA[i];
#ifdef TUNE
        if (getenv("DEBUGW")) for (int i = 0; i < N; i++) if (o.E[i] != trueA[i]) {
            int a = trueA[i], e = o.E[i];
            cerr << "  [wrong] i=" << i << " true=" << a << " (" << EY[a] << "," << EX[a] << ") val=" << p[EY[a] * L + EX[a]]
                 << " answered=" << e << " (" << EY[e] << "," << EX[e] << ") val=" << p[EY[e] * L + EX[e]] << "\n";
        }
#endif
        cerr << "[result] L=" << L << " N=" << N << " S=" << S << " type=" << best_c.type << " nb=" << best_c.nb << " wrong=" << wrong << " pc=" << pc
             << " mc=" << o.mcost << " meas=" << o.nmeas << " value=" << (long long)ceil(eval_value(pc, o.mcost, wrong))
             << " time=" << (int)timer.ms() << "ms\n";
    }
}
