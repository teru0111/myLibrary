// =====================================================================
//  AHC003 "Shortest Path Queries"  [C++20 / 単一ファイル]
//  ⑤ 推定テンプレート（対話ラッパー + 疎線形観測の推定器 + UCB探索）を適用
//  ---------------------------------------------------------------------
//  モデル : 辺 = 「線」(30行+30列) × 位置(0..28)。辺ID = line*29 + pos
//           各線は 1 区間 or 2 区間の区分定数 + 辺ごとの揺らぎ（問題の生成方法そのもの）
//  推定   : 過去の全クエリ「Σ_{e∈P_k} w_e ≈ b_k」を当てはめる
//           w_e = 線の区分定数 (A_L, B_L, 境界 X_L) + 辺ごとの揺らぎ δ_e
//           線の値は観測に直接回帰（他の線を固定した座標降下）、δ は Kaczmarz 法＋リッジ
//           M(1区間/2区間) は M=1 用・M=2 用の推定器を並走させ、
//           「観測が来る前の予測誤差」の累積が小さい方を採用（過学習した側が勝たない）
//  探索   : 計画コスト = w_e − B·(1−k/1000) / sqrt(1+訪問回数)（UCB 型の楽観）
//  経路   : ダイクストラ（900 頂点）
//  モード : 入力が空 → 内部生成ケースで模擬ジャッジ（コードテスト用）
//           1 行目が 29 個の数 → 公式 tools の入力ファイルで模擬ジャッジ
//           1 行目が 4 個の数  → 本番の対話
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

// ----------------------------- パラメータ ----------------------------
#ifdef TUNE
inline double P(const char* k, double d) { const char* v = getenv(k); return v ? atof(v) : d; }
#else
inline double P(const char*, double d) { return d; }
#endif
const double LR       = P("LR", 0.25);     // δ の Kaczmarz 緩和係数
const double SHRINK   = P("SHRINK", 0.3);  // δ を毎ラウンド 0 方向へ縮める割合（リッジ）
const double LAM      = P("LAM", 10.0);     // 線の値 A,B を全体平均へ寄せるリッジ係数
const int    MAX_ROUNDS = (int)P("ROUNDS", 10);
const double PREQ_DECAY = P("PDECAY", 1.0);    // 予測誤差の累積の減衰（1 = 減衰なし）
const double BONUS    = P("BONUS", 800);  // 探索ボーナス（距離の単位）
const double TIME_LIMIT_MS = 1750;

// =====================================================================
//  グリッドと辺
// =====================================================================
constexpr int G = 30, NV = G * G, NL = 2 * G, LP = G - 1, NE = NL * LP;  // NE = 1740
inline int h_edge(int i, int j) { return i * LP + j; }            // (i,j)-(i,j+1)
inline int v_edge(int i, int j) { return (G + j) * LP + i; }      // (i,j)-(i+1,j)

// 隣接: 頂点 u から方向 d(0:U,1:D,2:L,3:R) の辺と行き先
const int DI[4] = {-1, 1, 0, 0}, DJ[4] = {0, 0, -1, 1};
const char DC[4] = {'U', 'D', 'L', 'R'};
inline int edge_of(int i, int j, int d) {
    if (d == 0) return v_edge(i - 1, j);
    if (d == 1) return v_edge(i, j);
    if (d == 2) return h_edge(i, j - 1);
    return h_edge(i, j);
}

// =====================================================================
//  ジャッジ（本番の対話 / 模擬）
// =====================================================================
struct Judge {
    bool simulate = false;
    // 模擬用の真値
    array<int, NE> truth{};
    array<int, 1000> qs{}, qt{};
    array<double, 1000> qe{};
    int k = 0;
    double score_acc = 0, sum_ratio = 0;
    array<double, 1000> ratio{};
    int trueM = 0; array<int, NL> trueX{};

    void generate(uint64_t seed) {
        mt19937_64 mt(seed);
        auto rnd = [&](int l, int u) { return l + (int)(mt() % (uint64_t)(u - l + 1)); };
        int D = rnd(100, 2000), M = rnd(1, 2);
        for (int line = 0; line < NL; line++) {
            int base[2] = {rnd(1000 + D, 9000 - D), 0};
            if (M == 2) base[1] = rnd(1000 + D, 9000 - D);
            int x = (M == 2) ? rnd(1, 28) : 99;
            trueM = M; trueX[line] = x;
            for (int p = 0; p < LP; p++) truth[line * LP + p] = base[p < x ? 0 : 1] + rnd(-D, D);
        }
        // 注: 公式は行の辺を全行分→列…の順で乱数を引くので数値列は一致しない（分布は同じ）
        for (int q = 0; q < 1000; q++) {
            int s, t;
            do { s = rnd(0, NV - 1); t = rnd(0, NV - 1); } while (abs(s / G - t / G) + abs(s % G - t % G) < 10);
            qs[q] = s; qt[q] = t;
            qe[q] = 0.9 + 0.2 * uniform_real_distribution<double>(0, 1)(mt);
#ifdef TUNE
            if (getenv("NONOISE")) qe[q] = 1.0;
#endif
        }
        cerr << "[judge] generated: D=" << D << " M=" << M << "\n";
    }
    void load_file(const vector<long long>& h0, istream& in) {   // 公式 tools の入力
        for (int j = 0; j < LP; j++) truth[h_edge(0, j)] = (int)h0[j];
        for (int i = 1; i < G; i++) for (int j = 0; j < LP; j++) in >> truth[h_edge(i, j)];
        for (int i = 0; i < LP; i++) for (int j = 0; j < G; j++) in >> truth[v_edge(i, j)];
        for (int q = 0; q < 1000; q++) {
            int si, sj, ti, tj; long long a; in >> si >> sj >> ti >> tj >> a >> qe[q];
            qs[q] = si * G + sj; qt[q] = ti * G + tj;
        }
    }
    // 本番の 1 クエリ目は main で読んでしまうので保持
    int first_s = -1, first_t = -1;

    bool read_query(int& s, int& t) {
        if (simulate) { if (k >= 1000) return false; s = qs[k]; t = qt[k]; return true; }
        if (first_s >= 0) { s = first_s; t = first_t; first_s = -1; return true; }
        int si, sj, ti, tj;
        if (!(cin >> si >> sj >> ti >> tj)) return false;
        s = si * G + sj; t = ti * G + tj; return true;
    }
    long long true_len(int s, const string& path) const {
        int i = s / G, j = s % G; long long len = 0;
        for (char c : path) {
            int d = (int)(find(DC, DC + 4, c) - DC);
            len += truth[edge_of(i, j, d)]; i += DI[d]; j += DJ[d];
        }
        return len;
    }
    long long shortest(int s, int t) const {
        static array<long long, NV> dist;
        dist.fill(LLONG_MAX);
        priority_queue<pair<long long, int>, vector<pair<long long, int>>, greater<>> pq;
        dist[s] = 0; pq.push({0, s});
        while (!pq.empty()) {
            auto [dd, u] = pq.top(); pq.pop();
            if (dd > dist[u]) continue;
            if (u == t) return dd;
            int i = u / G, j = u % G;
            for (int d = 0; d < 4; d++) {
                int ni = i + DI[d], nj = j + DJ[d];
                if (ni < 0 || ni >= G || nj < 0 || nj >= G) continue;
                long long nd = dd + truth[edge_of(i, j, d)];
                if (nd < dist[ni * G + nj]) { dist[ni * G + nj] = nd; pq.push({nd, ni * G + nj}); }
            }
        }
        return dist[t];
    }
    // 経路を提出して観測値を受け取る
    long long answer(int s, int t, const string& path) {
        if (!simulate) {
            cout << path << '\n' << flush;
            long long b; cin >> b; k++; return b;
        }
        long long b = true_len(s, path), a = shortest(s, t);
        ratio[k] = (double)a / b;
        score_acc = score_acc * 0.998 + ratio[k];
        k++;
        return llround(b * qe[k - 1]);
    }
};

// =====================================================================
//  推定器: 経路長の観測 b_k ≈ Σ_{e∈P_k} w_e に対し
//    w_e = base_L(pos) + δ_e,  base_L(pos) = (pos < X_L ? A_L : B_L)
//  を当てはめる。
//   (1) 線ステップ: 他の線を固定し、線 L の (A_L, B_L, X_L) を観測に直接回帰する。
//       クエリ k が線 L のどの位置を通ったかを 29bit マスクで持つので、
//       境界 X の候補ごとの通過数は popcount で O(1)。重みは 1/b_k^2（ノイズが乗法的なため）
//   (2) 揺らぎステップ: 残差を Kaczmarz 法で δ に配り、0 方向へ縮める（リッジ）
//   M は外側で 2 つの推定器の予測誤差を比べて決める（この推定器の M は固定）
// =====================================================================
struct Estimator {
    static constexpr int MAXQ = 1000;
    int nq = 0;
    array<double, MAXQ> obs{}, wt{}, pred{};
    vector<int> edges;                          // 全クエリの辺を連結（δ ステップ用）
    array<int, MAXQ + 1> off{};
    array<vector<pair<int, uint32_t>>, NL> lq;  // 線ごと: (クエリ番号, 通過位置マスク)
    array<double, NL> A{}, B{};
    array<int, NL> X{};                         // X = 29 なら 1 区間
    array<double, NE> delta{};
    array<int, NE> cnt{};
    int M_est = 1;                              // この推定器が仮定する M（固定）
    double preq_err = 0;                        // 観測前の予測の二乗相対誤差の累積
    XorShift64 rng{12345};
    long long rounds_total = 0;

    explicit Estimator(int M = 1) : M_est(M) { A.fill(5000); B.fill(5000); X.fill(LP); edges.reserve(MAXQ * 64); }
    double predict(const vector<int>& path_edges) const { double s = 0; for (int e : path_edges) s += w(e); return s; }

    inline double w(int e) const { int L = e / LP, p = e % LP; return (p < X[L] ? A[L] : B[L]) + delta[e]; }

    void add(const vector<int>& path_edges, double b) {
        static array<uint32_t, NL> mask;
        mask.fill(0);
        double pr = 0;
        for (int e : path_edges) { edges.push_back(e); cnt[e]++; mask[e / LP] |= 1u << (e % LP); pr += w(e); }
        for (int L = 0; L < NL; L++) if (mask[L]) lq[L].push_back({nq, mask[L]});
        off[nq + 1] = (int)edges.size(); obs[nq] = b; wt[nq] = 1e10 / (b * b); pred[nq] = pr; nq++;
    }
    double delta_sum(int L, uint32_t m) const {
        double s = 0;
        while (m) { int p = __builtin_ctz(m); m &= m - 1; s += delta[L * LP + p]; }
        return s;
    }
    // 線 L の (A, B, X) を回帰で更新。計算量 O(28 × この線を通ったクエリ数)
    void line_step(int L, double mu) {
        auto& v = lq[L];
        if (v.empty()) { A[L] = B[L] = mu; return; }
        const double lam = LAM;
        // y_k = この線の base 部分が説明すべき量
        static vector<double> y; y.resize(v.size());
        uint32_t lowX = X[L] >= 32 ? ~0u : ((1u << X[L]) - 1);
        for (size_t i = 0; i < v.size(); i++) {
            auto [k, m] = v[i];
            double ds = delta_sum(L, m);
            double cur = A[L] * __builtin_popcount(m & lowX) + B[L] * __builtin_popcount(m & ~lowX) + ds;
            y[i] = obs[k] - (pred[k] - cur) - ds;
        }
        // x ごとに 2 変数リッジ回帰: min Σ wt (y - A cA - B cB)^2 + lam((A-mu)^2 + (B-mu)^2)
        auto solve = [&](const vector<double>& y, int x, double& a, double& b) {
            uint32_t lo = x >= 32 ? ~0u : ((1u << x) - 1);
            double Saa = lam, Sbb = lam, Sab = 0, Say = lam * mu, Sby = lam * mu, Syy = 2 * lam * mu * mu;
            for (size_t i = 0; i < v.size(); i++) {
                auto [k, m] = v[i];
                double ca = __builtin_popcount(m & lo), cb = __builtin_popcount(m & ~lo), ww = wt[k];
                Saa += ww * ca * ca; Sbb += ww * cb * cb; Sab += ww * ca * cb;
                Say += ww * ca * y[i]; Sby += ww * cb * y[i]; Syy += ww * y[i] * y[i];
            }
            double det = Saa * Sbb - Sab * Sab;
            a = (Say * Sbb - Sby * Sab) / det; b = (Sby * Saa - Say * Sab) / det;
            a = clamp(a, 1000.0, 9000.0); b = clamp(b, 1000.0, 9000.0);
            return Syy - 2 * (a * Say + b * Sby) + a * a * Saa + 2 * a * b * Sab + b * b * Sbb;
        };
        double a1, b1, best = solve(y, LP, a1, b1);    // 1 区間（b1 は使われない）
        double ba = a1, bb = a1; int bx = LP;
        if (M_est == 2) {
            for (int x = 1; x < LP; x++) {
                double a, b, e = solve(y, x, a, b);
                if (e < best) { best = e; ba = a; bb = b; bx = x; }
            }
        }
        double oldA = A[L], oldB = B[L]; int oldX = X[L];
        if (M_est == 1) { A[L] = B[L] = a1; X[L] = LP; } else { A[L] = ba; B[L] = bb; X[L] = bx; }
        // pred を差分更新
        uint32_t oLo = oldX >= 32 ? ~0u : ((1u << oldX) - 1), nLo = X[L] >= 32 ? ~0u : ((1u << X[L]) - 1);
        for (auto [k, m] : v) {
            pred[k] += A[L] * __builtin_popcount(m & nLo) + B[L] * __builtin_popcount(m & ~nLo)
                     - oldA * __builtin_popcount(m & oLo) - oldB * __builtin_popcount(m & ~oLo);
        }
    }
    void delta_step() {
        for (int it = 0; it < nq; it++) {
            int q = rng.next_int(nq);
            int a = off[q], b = off[q + 1];
            double pr = 0;                              // 他クエリの更新を反映するため毎回計算し直す
            for (int x = a; x < b; x++) pr += w(edges[x]);
            double step = LR * (obs[q] - pr) / (b - a);
            for (int x = a; x < b; x++) delta[edges[x]] += step;
        }
        for (auto& d : delta) d = clamp(d * (1 - SHRINK), -2000.0, 2000.0);
        recompute_pred();
    }
    void recompute_pred() {
        for (int q = 0; q < nq; q++) {
            double s = 0;
            for (int x = off[q]; x < off[q + 1]; x++) s += w(edges[x]);
            pred[q] = s;
        }
    }
    void round() {
        double mu = 0; for (int L = 0; L < NL; L++) mu += A[L] + B[L]; mu /= 2 * NL;
        static array<int, NL> order;
        iota(order.begin(), order.end(), 0);
        for (int i = NL - 1; i > 0; i--) swap(order[i], order[rng.next_int(i + 1)]);
        for (int L : order) line_step(L, mu);
        delta_step();
        rounds_total++;
    }
    void update(const Timer& timer, double until_ms) {
        // 時間が無ければ学習を飛ばす（遅い環境でも TLE しない）。1 ラウンドは最大 ~1ms
        for (int r = 0; r < MAX_ROUNDS && timer.ms() < until_ms; r++) round();
    }
};

// =====================================================================
//  経路計画: 計画コストでダイクストラ
// =====================================================================
string plan(int s, int t, const array<double, NE>& cost, vector<int>& out_edges) {
    static array<double, NV> dist;
    static array<int, NV> prev_d;
    dist.fill(1e18);
    priority_queue<pair<double, int>, vector<pair<double, int>>, greater<>> pq;
    dist[s] = 0; pq.push({0, s});
    while (!pq.empty()) {
        auto [dd, u] = pq.top(); pq.pop();
        if (dd > dist[u]) continue;
        if (u == t) break;
        int i = u / G, j = u % G;
        for (int d = 0; d < 4; d++) {
            int ni = i + DI[d], nj = j + DJ[d];
            if (ni < 0 || ni >= G || nj < 0 || nj >= G) continue;
            double nd = dd + cost[edge_of(i, j, d)];
            int v = ni * G + nj;
            if (nd < dist[v]) { dist[v] = nd; prev_d[v] = d; pq.push({nd, v}); }
        }
    }
    string path; out_edges.clear();
    for (int v = t; v != s;) {
        int d = prev_d[v], i = v / G - DI[d], j = v % G - DJ[d];
        path += DC[d]; out_edges.push_back(edge_of(i, j, d));
        v = i * G + j;
    }
    reverse(path.begin(), path.end());
    return path;
}

int main(int argc, char** argv) {
    Timer timer;
    ios::sync_with_stdio(false);
    static Judge judge;
    // ---- モード判定 ----
    string first;
    if (!getline(cin, first) || first.find_first_not_of(" \r\n\t") == string::npos) {
        judge.simulate = true;
        judge.generate(argc >= 2 ? strtoull(argv[1], nullptr, 10) : 0);
#ifdef TUNE
        if (getenv("DUMP")) {   // 公式 tools と同じ形式で書き出す（a は真の最短路長）
            for (int i = 0; i < G; i++) for (int j = 0; j < LP; j++) cout << judge.truth[h_edge(i, j)] << (j + 1 < LP ? ' ' : '\n');
            for (int i = 0; i < LP; i++) for (int j = 0; j < G; j++) cout << judge.truth[v_edge(i, j)] << (j + 1 < G ? ' ' : '\n');
            for (int q = 0; q < 1000; q++)
                cout << judge.qs[q] / G << ' ' << judge.qs[q] % G << ' ' << judge.qt[q] / G << ' ' << judge.qt[q] % G << ' '
                     << judge.shortest(judge.qs[q], judge.qt[q]) << ' ' << setprecision(10) << judge.qe[q] << '\n';
            return 0;
        }
#endif
    } else {
        istringstream ss(first); vector<long long> v; long long x;
        while (ss >> x) v.push_back(x);
        if (v.size() == 4) { judge.first_s = (int)(v[0] * G + v[1]); judge.first_t = (int)(v[2] * G + v[3]); }
        else { judge.simulate = true; judge.load_file(v, cin); }
    }

    // M=1 と M=2 の推定器を並走させ、観測前の予測誤差（prequential）が小さい方を使う
    static Estimator est1(1), est2(2);
    auto cur = [&]() -> Estimator& { return (est2.preq_err < est1.preq_err) ? est2 : est1; };
    static array<double, NE> cost;
    vector<int> pe;
    int s, t, k = 0;
    double win_ratio = 0;
    while (judge.read_query(s, t)) {
        // 探索ボーナス: 序盤ほど大きく、終盤は 0 へ（序盤のクエリはスコアの重みが小さい）
        double bonus = BONUS * max(0.0, 1.0 - k / 1000.0);
        Estimator& est = cur();
        for (int e = 0; e < NE; e++) cost[e] = max(1.0, est.w(e) - bonus / sqrt(1.0 + est.cnt[e]));
        string path = plan(s, t, cost, pe);
        long long b = judge.answer(s, t, path);
        for (Estimator* E : {&est1, &est2}) {
            double r = (E->predict(pe) - b) / b;
            E->preq_err = E->preq_err * PREQ_DECAY + r * r;
            E->add(pe, (double)b);
        }
        // 残り時間を残りクエリで等分し、2 つの推定器で半分ずつ使う
        double now = timer.ms();
        double slot = max(0.0, (TIME_LIMIT_MS - now) / (1000 - k));
        est1.update(timer, now + slot / 2);
        est2.update(timer, now + slot);
        k++;

        if (judge.simulate) {
            win_ratio += judge.ratio[k - 1];
            if (k % 100 == 0) {
                double err_vis = 0, err_all = 0; int nvis = 0;
                Estimator& est = cur();
                for (int e = 0; e < NE; e++) {
                    double d = fabs(est.w(e) - judge.truth[e]);
                    err_all += d; if (est.cnt[e]) err_vis += d, nvis++;
                }
                cerr << "[k=" << setw(4) << k << "] a/b(win)=" << fixed << setprecision(4) << win_ratio / 100
                     << " |w-true| all=" << setprecision(0) << err_all / NE << " visited=" << err_vis / max(1, nvis)
                     << " M_use=" << est.M_est << " preq(M1/M2)=" << setprecision(3) << est1.preq_err / est2.preq_err << setprecision(0) << " rounds=" << est1.rounds_total << "/" << est2.rounds_total << " time=" << timer.ms() << "ms\n";
                win_ratio = 0;
            }
        }
    }
    if (judge.simulate) {
        double avg = 0; for (int q = 0; q < 1000; q++) avg += judge.ratio[q];
        Estimator& est = est2;   // M=2 推定器の境界の当たり具合（参考）
        if (judge.trueM) {
            int ok = 0; double sd = 0;
            for (int L = 0; L < NL; L++) { ok += abs(est.X[L] - judge.trueX[L]) <= 1; sd += abs(est.X[L] - judge.trueX[L]); }
            int big = 0, bigok = 0;
            for (int L = 0; L < NL; L++) if (judge.trueM == 2) {
                int x = judge.trueX[L]; double sa = 0, sb = 0;
                for (int p = 0; p < LP; p++) (p < x ? sa : sb) += judge.truth[L * LP + p];
                if (fabs(sa / x - sb / (LP - x)) > 1500) { big++; bigok += abs(est.X[L] - x) <= 1; }
            }
            cerr << "[diag] bigdiff_ok=" << bigok << "/" << big << " ";
            cerr << "[diag] trueM=" << judge.trueM << " M_est=" << est.M_est << " split_ok(+-1)=" << ok << "/60 mean|dx|=" << setprecision(1) << sd / NL << "\n";
        }
        cerr << "[result] score=" << llround(2312311.0 * judge.score_acc) << " avg(a/b)=" << setprecision(4)
             << avg / 1000 << " time=" << setprecision(0) << timer.ms() << "ms\n";
    }
}
