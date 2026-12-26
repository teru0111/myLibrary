// =====================================================================
//  小道具集（AHC でよく使う下ごしらえ）                [C++20 / 単一ファイル]
// ---------------------------------------------------------------------
//  必要な部品だけを解法のファイルへ写して使う。どれも外部依存なし。
//    Prefix2D        : 2 次元累積和。長方形の和を O(1)（長方形の全探索、格子の重みの集計。AHC039 の基準解）
//    Compressor      : 座標圧縮（値 → 番号, 番号 → 値）
//    rot45           : マンハッタン距離 ↔ チェビシェフ距離の変換（u = x + y, v = x − y で |dx|+|dy| = max(|du|,|dv|)）
//    AliasTable      : 重みが固定の離散分布から O(1) で引く（Walker のエイリアス法）。近傍の種類の選択など
//    FenwickSampler  : 重みが変わる離散分布から O(log n) で引く（Fenwick 木の二分探索）。「悪いところを優先して直す」選択に
//    TimeBudget      : 段階ごとの時間配分（全体の何割をどの段階に使うか）と進捗率
//    Xoshiro256      : 周期 2^256 − 1 の乱数（xoshiro256**）。XorShift64 と同じ使い方。長いシミュレーションや並走する乱数列に
//    分布            : normal（正規）・exponential（指数）・geometric（幾何）・poisson（ポアソン）・gumbel
//                      どの乱数（next_double() を持つもの）からでも引ける
//                      ・正規: 観測ノイズの模擬ジャッジ、ノイズ付き貪欲
//                      ・指数・幾何: 「次に起きるまでの間隔」を飛ばして引く（ノイズの模擬で O(起きる回数) にする。AHC016）
//                      ・ポアソン: 単位時間あたりの到着数の模擬
//                      ・gumbel: argmax(log w_i + G_i) が重み w に比例した抽選になる（候補を列挙しながら 1 パスで引く）
//    Profiler / PROF : 区間ごとの所要時間（呼び出し回数・合計・割合・平均 ± 標準偏差・最大）を最後に cerr へ表にする
//                      ・PROF("名前"); と書いた行からそのブロックの終わりまでを測る（RAII）
//                      ・1 回の計測に時計 2 回ぶん（数十 ns）かかるので、1 億回回る最内ループには置かない
//    AdaptiveSelector: 近傍の種類ごとの「成功率 / コスト」を見て選ぶ確率を自動で配分する。古い成績は半減期で忘れる
//                      （焼きなましの温度が下がると効く手が変わるので、初期の成績に引きずられない）
//  動作確認: 入力なしで実行すると、各部品を総当たり・理論値（平均・分散）と照合して cerr に結果を出す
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
    inline uint64_t next() { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return x; }   // xorshift64 (13, 7, 17)
    inline uint32_t next_int(uint32_t n) { return (uint32_t)(((next() >> 32) * (uint64_t)n) >> 32); }
    inline int range(int l, int r) { return l + (int)next_int((uint32_t)(r - l + 1)); }
    inline double next_double() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};

// ------------------------------ Prefix2D ------------------------------
//  sum(x0, y0, x1, y1) = 半開区間 [x0, x1) × [y0, y1) の和
struct Prefix2D {
    int H = 0, W = 0; vector<long long> s;
    template <class F> void build(int h, int w, F&& val) {   // val(i, j) で元の値
        H = h; W = w; s.assign((size_t)(H + 1) * (W + 1), 0);
        for (int i = 0; i < H; i++) for (int j = 0; j < W; j++) at(i + 1, j + 1) = val(i, j) + at(i, j + 1) + at(i + 1, j) - at(i, j);
    }
    inline long long& at(int i, int j) { return s[(size_t)i * (W + 1) + j]; }
    inline long long sum(int x0, int y0, int x1, int y1) const {
        auto g = [&](int i, int j) { return s[(size_t)i * (W + 1) + j]; };
        return g(x1, y1) - g(x0, y1) - g(x1, y0) + g(x0, y0);
    }
};

// ----------------------------- Compressor -----------------------------
template <class T>
struct Compressor {
    vector<T> v;
    void add(const T& x) { v.push_back(x); }
    void build() { sort(v.begin(), v.end()); v.erase(unique(v.begin(), v.end()), v.end()); }
    int id(const T& x) const { return (int)(lower_bound(v.begin(), v.end(), x) - v.begin()); }   // x 以上の最小の番号
    const T& val(int i) const { return v[i]; }
    int size() const { return (int)v.size(); }
};

// ------------------------------- rot45 --------------------------------
inline pair<long long, long long> rot45(long long x, long long y) { return {x + y, x - y}; }

// ----------------------------- AliasTable -----------------------------
//  構築 O(n)、1 回 O(1)。重みが変わらない分布向け
struct AliasTable {
    vector<double> prob; vector<int> alias;
    explicit AliasTable(const vector<double>& w) {
        const int n = (int)w.size();
        prob.assign(n, 0); alias.assign(n, 0);
        const double tot = accumulate(w.begin(), w.end(), 0.0);
        vector<double> p(n); vector<int> small, large;
        for (int i = 0; i < n; i++) { p[i] = w[i] * n / tot; (p[i] < 1 ? small : large).push_back(i); }
        while (!small.empty() && !large.empty()) {
            int s = small.back(), l = large.back(); small.pop_back();
            prob[s] = p[s]; alias[s] = l;
            p[l] -= 1 - p[s];
            if (p[l] < 1) { large.pop_back(); small.push_back(l); }
        }
        for (int i : large) prob[i] = 1;
        for (int i : small) prob[i] = 1;
    }
    inline int sample(XorShift64& r) const { int i = r.next_int((uint32_t)prob.size()); return r.next_double() < prob[i] ? i : alias[i]; }
};

// --------------------------- FenwickSampler ---------------------------
//  重みの更新 O(log n)、1 回 O(log n)。重み 0 の要素は引かれない
struct FenwickSampler {
    int n, lg; vector<double> t, w;
    explicit FenwickSampler(int n_) : n(n_), t(n_ + 1, 0), w(n_, 0) { lg = 1; while ((1 << lg) <= n) lg++; }
    void set(int i, double v) { double d = v - w[i]; w[i] = v; for (int k = i + 1; k <= n; k += k & -k) t[k] += d; }
    double total() const { double s = 0; for (int k = n; k > 0; k -= k & -k) s += t[k]; return s; }
    int sample(XorShift64& r) const {
        double x = r.next_double() * total();
        int pos = 0;
        for (int b = lg; b >= 0; b--) { int nx = pos + (1 << b); if (nx <= n && t[nx] <= x) { pos = nx; x -= t[nx]; } }
        return min(pos, n - 1);
    }
};

// ------------------------------ TimeBudget ----------------------------
//  例: TimeBudget tb(1900, {0.1, 0.6, 0.3});  段階 k の終了時刻 tb.end(k)、段階内の進捗 tb.progress(k)
struct TimeBudget {
    double limit; vector<double> ends;
    TimeBudget(double limit_ms, const vector<double>& share) : limit(limit_ms) {
        double acc = 0, tot = accumulate(share.begin(), share.end(), 0.0);
        for (double s : share) { acc += s / tot; ends.push_back(acc * limit); }
    }
    double begin(int k) const { return k ? ends[k - 1] : 0; }
    double end(int k) const { return ends[k]; }
    double progress(int k) const { return clamp((timer.ms() - begin(k)) / max(1e-9, end(k) - begin(k)), 0.0, 1.0); }
};

// ------------------------------ Xoshiro256 ----------------------------
//  xoshiro256**。状態 256 ビット、周期 2^256 − 1。種は splitmix64 で 4 語に広げる
//  jump() で 2^128 個先へ飛べるので、並走させる乱数列（レプリカ・スレッド・シナリオごと）を重ならずに作れる
struct Xoshiro256 {
    uint64_t s[4];
    explicit Xoshiro256(uint64_t seed = 1) {
        uint64_t z = seed;
        for (auto& w : s) {
            z += 0x9E3779B97F4A7C15ULL;
            uint64_t t = z; t = (t ^ (t >> 30)) * 0xBF58476D1CE4E5B9ULL; t = (t ^ (t >> 27)) * 0x94D049BB133111EBULL;
            w = t ^ (t >> 31);
        }
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next() {
        const uint64_t r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
        return r;
    }
    inline uint32_t next_int(uint32_t n) { return (uint32_t)(((next() >> 32) * (uint64_t)n) >> 32); }
    inline int range(int l, int r) { return l + (int)next_int((uint32_t)(r - l + 1)); }
    inline double next_double() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    void jump() {   // 2^128 回 next() を呼んだのと同じ状態へ
        static const uint64_t J[] = {0x180ec6d33cfd0abaULL, 0xd5a61266f0c9392cULL, 0xa9582618e03fc9aaULL, 0x39abdc4529b1661cULL};
        uint64_t t[4] = {0, 0, 0, 0};
        for (uint64_t j : J) for (int b = 0; b < 64; b++) {
            if (j >> b & 1) for (int k = 0; k < 4; k++) t[k] ^= s[k];
            next();
        }
        for (int k = 0; k < 4; k++) s[k] = t[k];
    }
};

// -------------------------------- 分布 --------------------------------
//  R は next_double() を持つ乱数（XorShift64・Xoshiro256 のどちらでもよい）
//  (0, 1] の一様乱数（log(0) を避ける）
template <class R> inline double uniform_open0(R& r) { return 1.0 - r.next_double(); }
//  正規分布 N(mu, sigma²)。極座標法（Marsaglia）。2 個ずつ作れるので 1 個を取っておく
template <class R> double normal(R& r, double mu = 0, double sigma = 1) {
    static thread_local bool has = false; static thread_local double keep = 0;
    if (has) { has = false; return mu + sigma * keep; }
    double u, v, s;
    do { u = 2 * r.next_double() - 1; v = 2 * r.next_double() - 1; s = u * u + v * v; } while (s >= 1 || s == 0);
    const double f = sqrt(-2 * log(s) / s);
    keep = v * f; has = true;
    return mu + sigma * u * f;
}
//  指数分布（平均 1/lambda）
template <class R> inline double exponential(R& r, double lambda) { return -log(uniform_open0(r)) / lambda; }
//  幾何分布: 確率 p の試行で、最初に成功するまでの失敗の回数（0, 1, 2, …）。平均 (1 − p) / p
//    「確率 p で起きることが次に起きるまで何回飛ばせるか」を 1 回で引ける（N 個の辺を確率 p で反転する模擬なら O(N·p)）
template <class R> inline long long geometric(R& r, double p) {
    if (p >= 1) return 0;
    return (long long)floor(log(uniform_open0(r)) / log1p(-p));
}
//  ポアソン分布（平均 lambda）。lambda < 30 は掛け算法、それ以上は正規近似（連続補正つき）
template <class R> long long poisson(R& r, double lambda) {
    if (lambda < 30) {
        const double L = exp(-lambda); long long k = 0; double p = 1;
        do { k++; p *= r.next_double(); } while (p > L);
        return k - 1;
    }
    return max(0LL, (long long)floor(normal(r, lambda, sqrt(lambda)) + 0.5));
}
//  Gumbel 分布（標準）。argmax_i (log w_i + gumbel) が、確率 w_i / Σw の抽選と同じ分布になる
template <class R> inline double gumbel(R& r) { return -log(-log(uniform_open0(r))); }

// ------------------------------ Profiler -----------------------------
//  使い方: { PROF("eval"); ...評価... }  →  最後に Profiler::report(timer.ms());
//  PROFILE を 0 にすると PROF は何もしない（提出用）
#define PROFILE 1
struct ProfSec { const char* name = ""; double sum = 0, sum2 = 0, mx = 0; long long n = 0; };
struct Profiler {
    using Sec = ProfSec;
    static inline array<Sec, 64> secs{};
    static inline int nsec = 0;
    static int id(const char* name) {   // 同じ名前は同じ区間（static 変数で 1 回だけ呼ばれる）
        for (int i = 0; i < nsec; i++) if (strcmp(secs[i].name, name) == 0) return i;
        assert(nsec < 64); secs[nsec].name = name; return nsec++;
    }
    struct Scope {
        int i; chrono::steady_clock::time_point st;
        explicit Scope(int id_) : i(id_), st(chrono::steady_clock::now()) {}
        ~Scope() {
            const double d = chrono::duration<double, milli>(chrono::steady_clock::now() - st).count();
            Sec& s = secs[i]; s.sum += d; s.sum2 += d * d; s.n++; s.mx = max(s.mx, d);
        }
    };
    // total_ms: 全体の経過時間（割合の分母）。区間が入れ子なら割合の合計は 100% を超える
    static void report(double total_ms) {
        vector<int> ord(nsec); iota(ord.begin(), ord.end(), 0);
        sort(ord.begin(), ord.end(), [](int a, int b) { return secs[a].sum > secs[b].sum; });
        cerr << "[prof] " << left << setw(16) << "section" << right << setw(10) << "calls" << setw(10) << "total_ms" << setw(7) << "share"
             << setw(11) << "mean_us" << setw(10) << "sd_us" << setw(10) << "max_us" << "\n";
        for (int i : ord) {
            const Sec& s = secs[i]; const double m = s.sum / max(1LL, s.n), sd = sqrt(max(0.0, s.sum2 / max(1LL, s.n) - m * m));
            cerr << "[prof] " << left << setw(16) << s.name << right << setw(10) << s.n << fixed << setprecision(1) << setw(10) << s.sum
                 << setw(6) << 100.0 * s.sum / max(1e-9, total_ms) << "%" << setprecision(2) << setw(11) << m * 1000 << setw(10) << sd * 1000
                 << setw(10) << s.mx * 1000 << "\n";
        }
    }
};
#define PROF_CAT2(a, b) a##b
#define PROF_CAT(a, b) PROF_CAT2(a, b)
#if PROFILE
#define PROF(name) static const int PROF_CAT(prof_id_, __LINE__) = Profiler::id(name); Profiler::Scope PROF_CAT(prof_scope_, __LINE__)(PROF_CAT(prof_id_, __LINE__))
#else
#define PROF(name)
#endif

// --------------------------- AdaptiveSelector ------------------------
//  K 種類の手から 1 つ選ぶ。種類 k の成績 = (成功の重み付き回数 + 事前) / (使ったコストの合計 + 事前)。
//  UPDATE 回ごとに確率を作り直し、成績は decay 倍して古い分を忘れる。どの種類も floor 以上の確率で選ぶ
//  （一度悪かった手が後で効き始めても気づけるように）。
//  成功の定義は問題に合わせる: 「採用された」「ベストを更新した」「改善した」など。
//  手ごとに時間が大きく違うなら cost に所要時間（または評価の回数）を渡すと「時間あたりの成功」で配分される
struct AdaptiveSelector {
    int K, cnt = 0, UPDATE; double floor_p, decay;
    vector<double> succ, cost, prob, cum;
    AdaptiveSelector(int k, int update = 2000, double floor_ = 0.02, double decay_ = 0.5)
        : K(k), UPDATE(update), floor_p(floor_), decay(decay_), succ(k, 0), cost(k, 0), prob(k, 1.0 / k), cum(k) { rebuild(); }
    template <class R> int choose(R& r) {
        const double u = r.next_double(); int k = 0;
        while (k + 1 < K && u >= cum[k]) k++;
        return k;
    }
    void record(int k, double success, double c = 1.0) {
        succ[k] += success; cost[k] += c;
        if (++cnt % UPDATE == 0) { update(); }
    }
    void update() {
        vector<double> rate(K); double tot = 0;
        const double avg_cost = accumulate(cost.begin(), cost.end(), 0.0) / K + 1e-12;
        for (int k = 0; k < K; k++) { rate[k] = (succ[k] + 0.5) / (cost[k] + avg_cost); tot += rate[k]; }   // 事前 = 平均コストぶんで 0.5 回成功
        for (int k = 0; k < K; k++) prob[k] = floor_p + (1 - floor_p * K) * rate[k] / tot;
        for (int k = 0; k < K; k++) { succ[k] *= decay; cost[k] *= decay; }
        rebuild();
    }
    void rebuild() { double s = 0; for (int k = 0; k < K; k++) { s += prob[k]; cum[k] = s; } cum[K - 1] = 1.0 + 1e-12; }
    void dump(const char* tag) const {
        cerr << "[adaptive] " << tag << " prob=";
        for (int k = 0; k < K; k++) cerr << fixed << setprecision(3) << prob[k] << (k + 1 < K ? "," : "\n");
    }
};

int main() {
    XorShift64 rng(7);
    bool ok = true;
    {   // Prefix2D: ランダムな長方形の和を素朴な和と照合
        const int H = 37, W = 53; vector<vector<int>> a(H, vector<int>(W));
        for (auto& r : a) for (auto& x : r) x = rng.range(-5, 9);
        Prefix2D P; P.build(H, W, [&](int i, int j) { return a[i][j]; });
        int bad = 0;
        for (int t = 0; t < 2000; t++) {
            int x0 = rng.next_int(H + 1), x1 = rng.next_int(H + 1), y0 = rng.next_int(W + 1), y1 = rng.next_int(W + 1);
            if (x0 > x1) swap(x0, x1);
            if (y0 > y1) swap(y0, y1);
            long long s = 0; for (int i = x0; i < x1; i++) for (int j = y0; j < y1; j++) s += a[i][j];
            bad += s != P.sum(x0, y0, x1, y1);
        }
        cerr << "[prefix2d] 2000 random rectangles: mismatches=" << bad << "\n"; ok &= bad == 0;
    }
    {   // Compressor
        Compressor<int> c; for (int x : {50, 10, 30, 10, 70}) c.add(x); c.build();
        bool g = c.size() == 4 && c.id(30) == 1 && c.val(c.id(70)) == 70 && c.id(31) == 2;
        cerr << "[compress] " << (g ? "ok" : "NG") << "\n"; ok &= g;
    }
    {   // rot45: マンハッタン距離 = 回転後のチェビシェフ距離
        int bad = 0;
        for (int t = 0; t < 1000; t++) {
            long long x1 = rng.range(-100, 100), y1 = rng.range(-100, 100), x2 = rng.range(-100, 100), y2 = rng.range(-100, 100);
            auto [u1, v1] = rot45(x1, y1); auto [u2, v2] = rot45(x2, y2);
            bad += llabs(x1 - x2) + llabs(y1 - y2) != max(llabs(u1 - u2), llabs(v1 - v2));
        }
        cerr << "[rot45] 1000 pairs: mismatches=" << bad << "\n"; ok &= bad == 0;
    }
    {   // AliasTable / FenwickSampler: 引いた頻度が重みに比例するか（最大のずれ）
        vector<double> w = {1, 5, 0, 2, 8, 4};
        AliasTable at(w); FenwickSampler fs((int)w.size());
        for (int i = 0; i < (int)w.size(); i++) fs.set(i, w[i]);
        vector<int> ca(w.size()), cf(w.size());
        const int S = 400000;
        for (int t = 0; t < S; t++) { ca[at.sample(rng)]++; cf[fs.sample(rng)]++; }
        double tot = accumulate(w.begin(), w.end(), 0.0), ea = 0, ef = 0;
        for (size_t i = 0; i < w.size(); i++) { ea = max(ea, fabs((double)ca[i] / S - w[i] / tot)); ef = max(ef, fabs((double)cf[i] / S - w[i] / tot)); }
        fs.set(4, 0);   // 重みを変える
        int hit = 0; for (int t = 0; t < 10000; t++) hit += fs.sample(rng) == 4;
        cerr << fixed << setprecision(4) << "[sampling] max |freq - p|: alias=" << ea << " fenwick=" << ef << "  (after set(4,0), draws of 4 = " << hit << ")\n";
        ok &= ea < 0.005 && ef < 0.005 && hit == 0 && ca[2] == 0 && cf[2] == 0;
    }
    {   // TimeBudget
        TimeBudget tb(1000, {1, 3, 1});
        bool g = fabs(tb.end(0) - 200) < 1e-9 && fabs(tb.end(1) - 800) < 1e-9 && fabs(tb.end(2) - 1000) < 1e-9;
        cerr << "[time_budget] ends=" << tb.end(0) << "," << tb.end(1) << "," << tb.end(2) << " " << (g ? "ok" : "NG") << "\n"; ok &= g;
    }
    {   // Xoshiro256: 一様性（10 区間の度数の χ²）と jump 後の列が元の列と重ならないこと
        Xoshiro256 a(12345), b = a; b.jump();
        vector<int> cnt(10, 0); const int S = 1000000;
        for (int t = 0; t < S; t++) cnt[a.next_int(10)]++;
        double chi = 0; for (int c : cnt) chi += (c - S / 10.0) * (c - S / 10.0) / (S / 10.0);
        Xoshiro256 c(12345); set<uint64_t> head; for (int t = 0; t < 1000; t++) head.insert(c.next());
        int overlap = 0; for (int t = 0; t < 1000; t++) overlap += head.count(b.next());
        // 自由度 9 の χ² の 99.9% 点は約 27.9
        cerr << "[xoshiro256] chi2(df=9)=" << setprecision(2) << chi << " overlap_after_jump=" << overlap << "\n";
        ok &= chi < 27.9 && overlap == 0;
    }
    {   // 分布: 平均と分散を理論値と比べる（標本 40 万、許容は標準誤差の 5 倍程度）
        const int S = 400000;
        auto check = [&](const char* name, auto&& draw, double mean, double var) {
            double s = 0, s2 = 0;
            for (int t = 0; t < S; t++) { double x = draw(); s += x; s2 += x * x; }
            const double m = s / S, v = s2 / S - m * m;
            const double tol_m = 5 * sqrt(var / S) + 1e-12, tol_v = 0.03 * var + 1e-12;
            const bool g = fabs(m - mean) < tol_m && fabs(v - var) < tol_v;
            cerr << "[dist] " << setw(10) << name << " mean=" << setprecision(4) << m << " (" << mean << ")  var=" << v << " (" << var << ") " << (g ? "ok" : "NG") << "\n";
            ok &= g;
        };
        check("normal", [&] { return normal(rng, 3.0, 2.0); }, 3.0, 4.0);
        check("exp", [&] { return exponential(rng, 0.5); }, 2.0, 4.0);
        check("geometric", [&] { return (double)geometric(rng, 0.2); }, 4.0, 0.8 / 0.04);
        check("poisson4", [&] { return (double)poisson(rng, 4.0); }, 4.0, 4.0);
        check("poisson100", [&] { return (double)poisson(rng, 100.0); }, 100.0, 100.0);
        check("gumbel", [&] { return gumbel(rng); }, 0.5772156649, M_PI * M_PI / 6);
        // Gumbel-max: argmax(log w + G) の頻度が w に比例するか
        vector<double> w = {1, 3, 6}; vector<int> cnt(3, 0);
        for (int t = 0; t < S; t++) { int bi = 0; double bv = -1e300; for (int i = 0; i < 3; i++) { double v = log(w[i]) + gumbel(rng); if (v > bv) { bv = v; bi = i; } } cnt[bi]++; }
        double e = 0; for (int i = 0; i < 3; i++) e = max(e, fabs((double)cnt[i] / S - w[i] / 10));
        cerr << "[dist] gumbel-max max |freq - p| = " << e << "\n";
        ok &= e < 0.005;
    }
    {   // Profiler: 区間の合計が実測（区間ごとに既知の重さ）と整合するか
        volatile double sink = 0;
        auto work = [&](int n) { for (int i = 0; i < n; i++) sink = sink + sqrt((double)i); };
        Timer tp;
        for (int t = 0; t < 2000; t++) {
            { PROF("heavy x4"); work(4000); }
            { PROF("light x1"); work(1000); }
        }
        Profiler::report(tp.ms());
        const auto& h = Profiler::secs[Profiler::id("heavy x4")]; const auto& l = Profiler::secs[Profiler::id("light x1")];
        const double ratio = h.sum / max(1e-9, l.sum);
        const bool g = h.n == 2000 && l.n == 2000 && ratio > 2.5 && ratio < 6 && h.sum + l.sum <= tp.ms() * 1.01;
        cerr << "[prof] heavy/light time ratio=" << setprecision(2) << ratio << " (work ratio 4) " << (g ? "ok" : "NG") << "\n"; ok &= g;
    }
    {   // AdaptiveSelector: 途中で当たりの手が入れ替わる 4 種類の手。均等に選ぶ場合と成功数を比べる
        const int T = 200000;
        auto p_of = [&](int t, int k) { static const double A[4] = {0.30, 0.05, 0.10, 0.01}, B[4] = {0.01, 0.05, 0.10, 0.30}; return t < T / 2 ? A[k] : B[k]; };
        AdaptiveSelector sel(4);
        long long s_ad = 0, s_uni = 0;
        for (int t = 0; t < T; t++) {
            const int k = sel.choose(rng); const bool hit = rng.next_double() < p_of(t, k); sel.record(k, hit); s_ad += hit;
            s_uni += rng.next_double() < p_of(t, rng.next_int(4));
            if (t == T / 2 - 1) sel.dump("end of phase 1 (best = kind 0)");
        }
        sel.dump("end of phase 2 (best = kind 3)");
        const bool g = s_ad > 1.4 * s_uni && sel.prob[3] > 0.5;
        cerr << "[adaptive] successes: adaptive=" << s_ad << " uniform=" << s_uni << " " << (g ? "ok" : "NG") << "\n"; ok &= g;
    }
    cerr << "[result] all_checks_passed=" << ok << " time=" << (int)timer.ms() << "ms\n";
}
