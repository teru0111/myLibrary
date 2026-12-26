// =====================================================================
//  AHC001 "AtCoder Ad"  焼きなまし解法  [C++20 / 単一ファイル]
//  ① SA テンプレート（Timer / XorShift64 / AnnealingManager / run_sa）を適用
//  ---------------------------------------------------------------------
//  状態   : 各社の長方形 [a,c) x [b,d)。初期解は希望点の 1x1。
//  近傍   : move0 辺を ±δ 動かす
//           move1 辺を「面積が r_i にちょうど合う位置」へ動かす
//           move2 長方形を平行移動
//           move3 縦横比を選び直して置き直す（細長い帯で詰まる局所解の脱出用）
//           どの近傍でも、重なった相手は「点を含んだまま縮められる4方向」の
//           うち満足度が最大の向きへ押し縮める（不可能なら近傍ごと棄却）
//  選択   : 1/2 の確率で 2 社を引き、満足度の低い方を動かす
//  評価   : Σ p_i を差分計算。変更矩形だけ記録して rollback。
//  入力なし → 公式と同じ手順でランダム生成（コードテストでそのまま動く）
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
    inline bool coin(double p) { return next_double() < p; }
};
// -------------------------- AnnealingManager -------------------------
enum class Cooling { Linear, Exponential };
struct AnnealingManager {
    static constexpr int LOG_SIZE = 1 << 16;
    inline static array<double, LOG_SIZE> log_table = [] {
        array<double, LOG_SIZE> t{};
        for (int i = 0; i < LOG_SIZE; i++) t[i] = log((i + 0.5) / LOG_SIZE);
        return t;
    }();
    double t0 = 1, t1 = 1e-3, start_ms = 0, end_ms = 1000, temp = 1, progress = 0;
    Cooling cooling = Cooling::Exponential;
    void set(double T0, double T1, double s, double e, Cooling c = Cooling::Exponential) {
        t0 = T0; t1 = T1; start_ms = s; end_ms = e; cooling = c; temp = t0; progress = 0;
    }
    inline bool update(double now) {
        progress = (now - start_ms) / (end_ms - start_ms);
        if (progress >= 1.0) return false;
        temp = (cooling == Cooling::Linear) ? t0 + (t1 - t0) * progress : t0 * pow(t1 / t0, progress);
        return true;
    }
    inline bool accept(double d, XorShift64& rng) const {
        return d >= 0 || d > temp * log_table[rng.next() & (LOG_SIZE - 1)];
    }
};
// ------------------------------ SA ドライバ ---------------------------
struct SAStats {
    long long iter = 0, invalid = 0;
    static constexpr int MAXM = 8;
    array<long long, MAXM> tried{}, accepted{}, improved{};
};
template <class S>
SAStats run_sa(S& s, AnnealingManager& am, XorShift64& rng, Timer& timer, int log_count = 10, int check_mask = 127) {
    SAStats st;
    double best = s.score(), next_log = am.start_ms, step = (am.end_ms - am.start_ms) / log_count;
    long long win_iter = 0, win_acc = 0, last_iter = 0; double last_ms = timer.ms();
    cerr << fixed << "[SA] T0=" << am.t0 << " T1=" << am.t1 << "\n"
         << "[SA]   time(ms)       iter   iter/s       temp        cur       best acc%(win)\n";
    while (true) {
        if ((st.iter & check_mask) == 0) {
            double now = timer.ms();
            if (!am.update(now)) break;
            if (now >= next_log) {
                cerr << "[SA] " << setw(10) << setprecision(0) << now << setw(11) << st.iter << setw(9)
                     << (long long)((st.iter - last_iter) / max(1e-9, (now - last_ms) / 1000)) << setprecision(6)
                     << setw(11) << am.temp << setprecision(3) << setw(11) << s.score() << setw(11) << best
                     << setw(9) << setprecision(2) << (win_iter ? 100.0 * win_acc / win_iter : 0.0) << "\n";
                next_log += step; win_iter = win_acc = 0; last_iter = st.iter; last_ms = now;
            }
        }
        st.iter++;
        double d = s.propose_apply(rng, am.progress);
        int m = s.last_move;
        if (!isfinite(d)) { st.invalid++; continue; }
        st.tried[m]++; win_iter++;
        if (am.accept(d, rng)) {
            s.commit(); st.accepted[m]++; win_acc++;
            if (d > 0) st.improved[m]++;
            if (s.score() > best + 1e-12) { best = s.score(); s.save_best(); }
        } else s.rollback();
    }
    cerr << "[SA] done: iter=" << st.iter << " invalid=" << st.invalid << "\n";
    for (int m = 0; m < SAStats::MAXM; m++) if (st.tried[m])
        cerr << "[SA]   move" << m << ": tried=" << st.tried[m] << " acc=" << setprecision(2)
             << 100.0 * st.accepted[m] / st.tried[m] << "% improve=" << 100.0 * st.improved[m] / st.tried[m] << "%\n";
    return st;
}

// =====================================================================
//  問題固有部: AHC001
// =====================================================================
constexpr int L = 10000, MAXN = 200;
// ---- チューニング用パラメータ（ローカル 30 ケースで調整済み）----
constexpr double T_START = 0.1, T_END = 2e-5;   // Δ の単位は「満足度 1 社分」
constexpr double D_START = 1500;                 // 近傍幅: D_START → 1 へ指数で縮める
constexpr double P_RESHAPE = 0.05;               // move3 の確率
constexpr double P_BIAS = 0.5;                   // 低満足度優先の確率

int N;
array<int, MAXN> X, Y;
array<long long, MAXN> R;

struct Rect { int a, b, c, d; };  // [a,c) x [b,d)
inline long long area(const Rect& q) { return (long long)(q.c - q.a) * (q.d - q.b); }
inline bool overlap(const Rect& p, const Rect& q) {
    return p.a < q.c && q.a < p.c && p.b < q.d && q.b < p.d;
}
inline double sat(int i, const Rect& q) {   // 満足度 p_i（点を含むことは呼び出し側で保証）
    double s = (double)area(q), r = (double)R[i];
    double t = 1.0 - min(s, r) / max(s, r);
    return 1.0 - t * t;
}
inline bool valid_rect(int i, const Rect& q) {
    return 0 <= q.a && q.c <= L && 0 <= q.b && q.d <= L && q.a <= X[i] && X[i] < q.c && q.b <= Y[i] && Y[i] < q.d;
}

struct State {
    array<Rect, MAXN> rc{}, best_rc{};
    array<double, MAXN> p{};
    double total = 0, best_total = -1;
    int last_move = 0;
    // rollback 用の変更ログ（固定長）
    int nchg = 0;
    array<int, MAXN> chg_id{};
    array<Rect, MAXN> chg_old{};
    array<double, MAXN> chg_p{};
    double old_total = 0;

    void init() {
        total = 0;
        for (int i = 0; i < N; i++) { rc[i] = {X[i], Y[i], X[i] + 1, Y[i] + 1}; p[i] = sat(i, rc[i]); total += p[i]; }
        save_best();
    }
    double score() const { return total; }
    void save_best() { best_rc = rc; best_total = total; }

    inline void record(int j) { chg_id[nchg] = j; chg_old[nchg] = rc[j]; chg_p[nchg] = p[j]; nchg++; }

    // 長方形 i を nr に変える。重なった各 j は 4 方向の縮め方のうち p_j が最大のものを選ぶ。
    // 戻り値: Δ（不正なら NAN、状態は元のまま）。計算量 O(N)
    double change(int i, const Rect& nr) {
        if (!valid_rect(i, nr)) return NAN;
        nchg = 0; old_total = total;
        double delta = 0;
        for (int j = 0; j < N; j++) {
            if (j == i || !overlap(nr, rc[j])) continue;
            const Rect& o = rc[j];
            Rect cand[4] = {o, o, o, o}, bestq{};
            cand[0].a = nr.c; cand[1].c = nr.a; cand[2].b = nr.d; cand[3].d = nr.b;
            double bp = -1;
            for (const Rect& q : cand) {
                if (q.a >= q.c || q.b >= q.d || !valid_rect(j, q)) continue;
                double v = sat(j, q);
                if (v > bp) { bp = v; bestq = q; }
            }
            if (bp < 0) { undo_partial(); return NAN; }
            record(j);
            delta += bp - p[j]; rc[j] = bestq; p[j] = bp;
        }
        record(i);
        double np = sat(i, nr);
        delta += np - p[i]; rc[i] = nr; p[i] = np;
        total += delta;
        return delta;
    }
    void undo_partial() {
        for (int k = nchg - 1; k >= 0; k--) { rc[chg_id[k]] = chg_old[k]; p[chg_id[k]] = chg_p[k]; }
        nchg = 0;
    }

    double propose_apply(XorShift64& rng, double progress) {
        int i = rng.next_int(N);
        if (rng.coin(P_BIAS)) { int k = rng.next_int(N); if (p[k] < p[i]) i = k; }
        Rect nr = rc[i];
        int w = nr.c - nr.a, h = nr.d - nr.b;
        // 近傍の大きさ: 序盤は大きく、終盤は 1 刻みまで細かく
        int maxD = max(1, (int)(D_START * pow(1.0 / D_START, progress)));
        if (rng.coin(P_RESHAPE)) {                      // move3: 縦横比を選び直して置き直す
            last_move = 3;
            double ar = exp((rng.next_double() * 2 - 1) * 1.2);  // 縦横比 e^[-1.2, 1.2]
            double sc = 0.6 + 0.4 * rng.next_double();           // 面積は r_i の 0.6〜1.0 倍
            int nw = max(1, min(L, (int)llround(sqrt(R[i] * sc * ar))));
            int nh = max(1, min(L, (int)(R[i] * sc / nw)));
            int lo = max(0, X[i] - nw + 1), hi = min(X[i], L - nw);
            int lo2 = max(0, Y[i] - nh + 1), hi2 = min(Y[i], L - nh);
            if (lo > hi || lo2 > hi2) return NAN;
            nr.a = rng.range(lo, hi); nr.c = nr.a + nw;
            nr.b = rng.range(lo2, hi2); nr.d = nr.b + nh;
            return change(i, nr);
        }
        double r = rng.next_double();
        if (r < 0.55) {                                 // move0: 辺 ±δ
            last_move = 0;
            int side = rng.next_int(4);
            int dlt = rng.range(1, maxD) * (rng.coin(0.5) ? 1 : -1);
            if (side == 0) nr.c += dlt; else if (side == 1) nr.a -= dlt; else if (side == 2) nr.d += dlt; else nr.b -= dlt;
            return change(i, nr);
        } else if (r < 0.80) {                          // move1: 面積を r_i に合わせる
            last_move = 1;
            int side = rng.next_int(4);
            if (side < 2) {                              // 横方向を調整
                int nw = (int)((R[i] + h - 1) / h);       // ceil
                if (rng.coin(0.5)) nw = max(1, nw - 1);   // floor 側も試す
                int dlt = nw - w;
                if (dlt == 0) return NAN;
                if (side == 0) nr.c += dlt; else nr.a -= dlt;
            } else {
                int nh = (int)((R[i] + w - 1) / w);
                if (rng.coin(0.5)) nh = max(1, nh - 1);
                int dlt = nh - h;
                if (dlt == 0) return NAN;
                if (side == 2) nr.d += dlt; else nr.b -= dlt;
            }
            return change(i, nr);
        } else {                                        // move2: 平行移動
            last_move = 2;
            int dir = rng.next_int(4);
            int dlt = rng.range(1, maxD);
            if (dir == 0) nr.a += dlt, nr.c += dlt; else if (dir == 1) nr.a -= dlt, nr.c -= dlt;
            else if (dir == 2) nr.b += dlt, nr.d += dlt; else nr.b -= dlt, nr.d -= dlt;
            return change(i, nr);
        }
    }
    void rollback() { undo_partial(); total = old_total; }
    void commit() { nchg = 0; }
};

// 公式と同じ生成手順（n = round(50 * 4^U[0,1])、面積の総和 = 10^8）
void generate(uint64_t seed) {
    mt19937_64 mt(seed);
    N = (int)llround(50.0 * pow(4.0, uniform_real_distribution<double>(0, 1)(mt)));
    set<pair<int, int>> used;
    for (int i = 0; i < N; i++) {
        while (true) {
            int x = (int)(mt() % L), y = (int)(mt() % L);
            if (used.insert({x, y}).second) { X[i] = x; Y[i] = y; break; }
        }
    }
    set<long long> qs;
    while ((int)qs.size() < N - 1) qs.insert(1 + (long long)(mt() % (100000000LL - 1)));
    vector<long long> q(qs.begin(), qs.end());
    q.insert(q.begin(), 0); q.push_back(100000000LL);
    vector<long long> rs(N);
    for (int i = 0; i < N; i++) rs[i] = q[i + 1] - q[i];
    shuffle(rs.begin(), rs.end(), mt);
    for (int i = 0; i < N; i++) R[i] = rs[i];
}

// 出力の正当性を独立に検証してスコアを返す（差分更新バグの検出用）
long long verify(const array<Rect, MAXN>& out) {
    double sum = 0;
    for (int i = 0; i < N; i++) {
        if (!valid_rect(i, out[i]) || out[i].a >= out[i].c || out[i].b >= out[i].d) { cerr << "[ERR] invalid rect " << i << "\n"; return -1; }
        for (int j = 0; j < i; j++) if (overlap(out[i], out[j])) { cerr << "[ERR] overlap " << i << "," << j << "\n"; return -1; }
        sum += sat(i, out[i]);
    }
    return llround(1e9 * sum / N);
}

int main(int argc, char** argv) {
    Timer timer;
    double TIME_LIMIT_MS = 4850;                       // 制限 5 秒
    if (argc >= 2) TIME_LIMIT_MS = atof(argv[1]);      // ローカル検証用
    if (!(cin >> N)) {
        generate(argc >= 3 ? strtoull(argv[2], nullptr, 10) : 0);
        cerr << "[info] no input: generated N=" << N << "\n";
    } else {
        for (int i = 0; i < N; i++) cin >> X[i] >> Y[i] >> R[i];
    }
    XorShift64 rng(1234567);
    static State s;
    s.init();

    // Δ の単位は「満足度 1 社分（0〜1）」なので N に依らず同じ温度でよい。
    // 初期解(1x1)では悪化幅がほぼ 0 になり自動推定が効かないため手調整値を使う。
    AnnealingManager am;
    am.set(T_START, T_END, timer.ms(), TIME_LIMIT_MS, Cooling::Exponential);
    run_sa(s, am, rng, timer);

    long long sc = verify(s.best_rc);
    cerr << "[info] N=" << N << " score=" << sc << " (avg p=" << setprecision(5) << s.best_total / N
         << ") time=" << setprecision(0) << timer.ms() << "ms\n";
    for (int i = 0; i < N; i++) {
        const Rect& q = s.best_rc[i];
        cout << q.a << ' ' << q.b << ' ' << q.c << ' ' << q.d << '\n';
    }
}
