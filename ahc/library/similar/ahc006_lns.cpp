// =====================================================================
//  類題検証: AHC006 "Food Delivery"  [C++20 / 単一ファイル]
//  ③ 局所探索テンプレート（local_search_template.cpp）の汎用部（multi_start / ruin_recreate）を
//     「無改変で」貼り付け、問題固有の生成・破壊・再構築だけを書いたもの。入力が空なら生成ケースで動く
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

// ------------------------------ ArrayTabu ----------------------------
struct ArrayTabu {
    vector<long long> until;
    explicit ArrayTabu(size_t keys = 0) : until(keys, -1) {}
    void reset(size_t keys) { until.assign(keys, -1); }
    inline bool is_tabu(size_t key, long long iter) const { return iter < until[key]; }
    inline void add(size_t key, long long iter, int tenure) { until[key] = iter + tenure; }
};
// ------------------------------ HashTabu -----------------------------
struct HashTabu {
    vector<uint64_t> ring; size_t head = 0; unordered_set<uint64_t> set;
    explicit HashTabu(size_t len = 1024) : ring(len, 0) { set.reserve(len * 2); }
    bool contains(uint64_t h) const { return set.count(h) > 0; }
    void push(uint64_t h) {
        if (ring[head]) set.erase(ring[head]);
        ring[head] = h; set.insert(h); head = (head + 1) % ring.size();
    }
};

// ------------------------------ multi_start --------------------------
//  gen(rng) -> State, improve(State&, rng, end_ms), cost(const State&) -> double
template <class State, class Gen, class Improve, class Cost>
State multi_start(Gen&& gen, Improve&& improve, Cost&& cost, XorShift64& rng, const Timer& timer,
                  double end_ms, double slice_ms, int& starts, double target = -1e300) {
    State best; double bc = 1e300; starts = 0;
    while (timer.ms() + slice_ms * 0.2 < end_ms) {
        State s = gen(rng);
        improve(s, rng, min(end_ms, timer.ms() + slice_ms));
        double c = cost(s);
        starts++;
        if (c < bc) {
            cerr << "[multi] start=" << starts << " cost=" << c << " *best time=" << (int)timer.ms() << "ms\n";
            bc = c; best = std::move(s);
        }
        if (bc <= target) break;   // これ以上良くならない（例: 衝突 0）
    }
    return best;
}

// ----------------------------- ruin_recreate -------------------------
//  ruin(State&, rng) で一部を壊し、recreate(State&, rng) で作り直す（必要なら improve も中で呼ぶ）。
//  受理: 新コスト ≤ 現在コスト + slack（slack > 0 で少し悪い解も受理し、局所解を抜ける）
template <class State, class Ruin, class Recreate, class Cost>
State ruin_recreate(State cur, Ruin&& ruin, Recreate&& recreate, Cost&& cost, XorShift64& rng,
                    const Timer& timer, double end_ms, double slack, long long& iters, long long& accepted,
                    double target = -1e300) {
    State best = cur; double cc = cost(cur), bc = cc, last_log = -1e18;
    iters = accepted = 0;
    while (timer.ms() < end_ms) {
        State s = cur;
        ruin(s, rng); recreate(s, rng);
        double c = cost(s); iters++;
        if (bc <= target) break;
        if (c <= cc + slack) {
            cur = std::move(s); cc = c; accepted++;
            if (c < bc) {
                bc = c; best = cur;
                if (timer.ms() - last_log >= 100) {
                    last_log = timer.ms();
                    cerr << "[lns] iter=" << iters << " best=" << bc << " time=" << (int)last_log << "ms\n";
                }
            }
        }
    }
    return best;
}


#ifdef TUNE
inline double P(const char* k, double d) { const char* v = getenv(k); return v ? atof(v) : d; }
#else
inline double P(const char*, double d) { return d; }
#endif
const double P_POOL = P("POOL", 200), P_RUINMAX = P("RUINMAX", 8), P_SLACK = P("SLACK", 10), P_TL = P("TL", 1850), P_STARTS = P("STARTS", 4);
const int P_NOISE = (int)P("NOISE", 3);

// =====================================================================
//  問題固有部: AHC006 "Food Delivery"
//  状態  : 経路（オフィス → … → オフィス）。各点は (注文, 集荷か配達か)。選ぶ注文はちょうど 50 件
//  評価  : 経路長 T（マンハッタン距離、最小化）
//  生成  : 候補（オフィスに近い 200 件）から乱択で 1 件ずつ最安挿入して 50 件に
//  改善  : 破壊と再構築（③ テンプレートの ruin_recreate）
//          破壊 = 経路から k 件の注文を抜く（ランダム / 近い注文の塊）
//          再構築 = 抜いた分を候補から最安挿入で 50 件に戻す。集荷 i ≤ 配達 j の最安位置を O(経路長) で求める
//  多点  : 最初に multi_start で数本作り、最良から破壊と再構築を続ける
// =====================================================================
constexpr int NO = 1000, PICK = 50, OX = 400, OY = 400;
int A_[NO], B_[NO], C_[NO], D_[NO];
inline int md(int x1, int y1, int x2, int y2) { return abs(x1 - x2) + abs(y1 - y2); }
vector<int> pool_cand;   // 候補の注文

struct Route {
    vector<int> pt;          // 点: order*2 + (0 集荷 / 1 配達)。両端のオフィスは含めない
    vector<char> used;       // 注文が選ばれているか
    int len = 0;
    int cnt() const { return (int)pt.size() / 2; }
};
inline void coord(int p, int& x, int& y) { int o = p >> 1; if (p & 1) { x = C_[o]; y = D_[o]; } else { x = A_[o]; y = B_[o]; } }
int route_len(const Route& r) {
    int x = OX, y = OY, s = 0;
    for (int p : r.pt) { int nx, ny; coord(p, nx, ny); s += md(x, y, nx, ny); x = nx; y = ny; }
    return s + md(x, y, OX, OY);
}
// 注文 o の最安挿入（集荷を隙間 i、配達を隙間 j ≥ i）。戻り値: 増分。ii, jj に位置
int best_insert(const Route& r, int o, int& ii, int& jj) {
    int n = (int)r.pt.size();
    static vector<int> X, Y; X.resize(n + 2); Y.resize(n + 2);
    X[0] = OX; Y[0] = OY;
    for (int k = 0; k < n; k++) coord(r.pt[k], X[k + 1], Y[k + 1]);
    X[n + 1] = OX; Y[n + 1] = OY;
    // 隙間 g は点 g と点 g+1 の間（0..n）
    int bestv = INT_MAX, bpi = -1, bp = 0;
    for (int g = 0; g <= n; g++) {
        int base = md(X[g], Y[g], X[g + 1], Y[g + 1]);
        // 同じ隙間に 集荷→配達
        int same = md(X[g], Y[g], A_[o], B_[o]) + md(A_[o], B_[o], C_[o], D_[o]) + md(C_[o], D_[o], X[g + 1], Y[g + 1]) - base;
        if (same < bestv) { bestv = same; ii = g; jj = g; }
        // 配達をこの隙間に、集荷はそれより前の隙間の最安
        if (bpi >= 0) {
            int dc = md(X[g], Y[g], C_[o], D_[o]) + md(C_[o], D_[o], X[g + 1], Y[g + 1]) - base;
            if (bp + dc < bestv) { bestv = bp + dc; ii = bpi; jj = g; }
        }
        int pc = md(X[g], Y[g], A_[o], B_[o]) + md(A_[o], B_[o], X[g + 1], Y[g + 1]) - base;
        if (bpi < 0 || pc < bp) { bp = pc; bpi = g; }
    }
    return bestv;
}
void insert_at(Route& r, int o, int i, int j, int inc) {
    // 先に配達（後ろ）を入れてから集荷を入れる。同じ隙間なら 集荷, 配達 の順
    if (i == j) { r.pt.insert(r.pt.begin() + i, {o * 2, o * 2 + 1}); }
    else { r.pt.insert(r.pt.begin() + j, o * 2 + 1); r.pt.insert(r.pt.begin() + i, o * 2); }
    r.used[o] = 1; r.len += inc;
}
// 50 件になるまで候補から最安挿入（上位 TOPC 件から乱択で多様性を出す）
void fill(Route& r, XorShift64& rng) {
    while (r.cnt() < PICK) {
        int bo = -1, bi = 0, bj = 0, bv = INT_MAX;
        for (int o : pool_cand) {
            if (r.used[o]) continue;
            int i, j, v = best_insert(r, o, i, j);
            v += (int)(rng.next_int(P_NOISE + 1));   // 小さなノイズで同点・僅差をばらす
            if (v < bv) { bv = v; bo = o; bi = i; bj = j; }
        }
        int i, j, v = best_insert(r, bo, i, j);
        insert_at(r, bo, i, j, v);
        (void)bi; (void)bj;
    }
}
void remove_order(Route& r, int o) {
    vector<int> np; np.reserve(r.pt.size());
    for (int p : r.pt) if ((p >> 1) != o) np.push_back(p);
    r.pt.swap(np); r.used[o] = 0; r.len = route_len(r);
}

int main(int argc, char** argv) {
    Timer timer;
    if (!(cin >> A_[0])) {
        uint64_t seed = argc >= 2 ? strtoull(argv[1], nullptr, 10) : 0;
        mt19937_64 mt(seed);
        for (int i = 0; i < NO; i++) {
            do { A_[i] = (int)(mt() % 801); B_[i] = (int)(mt() % 801); C_[i] = (int)(mt() % 801); D_[i] = (int)(mt() % 801); }
            while (md(A_[i], B_[i], C_[i], D_[i]) < 100);
        }
        cerr << "[info] no input: generated seed=" << seed << "\n";
    } else {
        cin >> B_[0] >> C_[0] >> D_[0];
        for (int i = 1; i < NO; i++) cin >> A_[i] >> B_[i] >> C_[i] >> D_[i];
    }
    // 候補: 集荷・配達ともオフィスに近い注文
    vector<pair<int, int>> byd;
    for (int o = 0; o < NO; o++) byd.push_back({md(A_[o], B_[o], OX, OY) + md(C_[o], D_[o], OX, OY), o});
    sort(byd.begin(), byd.end());
    for (int k = 0; k < (int)P_POOL; k++) pool_cand.push_back(byd[k].second);

    XorShift64 rng(20261205);
    auto cost = [](const Route& r) { return (double)r.len; };
    auto gen = [&](XorShift64& g) { Route r; r.used.assign(NO, 0); r.len = 0; fill(r, g); return r; };
    // 破壊: k 件を抜く（半分は「ランダムに選んだ点に近い注文」の塊、半分は一様）
    auto ruin = [&](Route& r, XorShift64& g) {
        int k = 2 + (int)g.next_int((int)P_RUINMAX - 1);
        vector<int> chosen; for (int p : r.pt) if (!(p & 1)) chosen.push_back(p >> 1);
        if (g.next_double() < 0.5) {
            int cx = (int)g.next_int(801), cy = (int)g.next_int(801);
            sort(chosen.begin(), chosen.end(), [&](int a, int b) {
                return md(A_[a], B_[a], cx, cy) + md(C_[a], D_[a], cx, cy) < md(A_[b], B_[b], cx, cy) + md(C_[b], D_[b], cx, cy); });
        } else {
            for (int i = (int)chosen.size() - 1; i > 0; i--) swap(chosen[i], chosen[g.next_int(i + 1)]);
        }
        for (int t = 0; t < k && t < (int)chosen.size(); t++) remove_order(r, chosen[t]);
    };
    auto recreate = [&](Route& r, XorShift64& g) { fill(r, g); };
    auto improve = [&](Route& r, XorShift64& g, double end_ms) {
        long long it, acc;
        r = ruin_recreate(r, ruin, recreate, cost, g, timer, end_ms, P_SLACK, it, acc);
    };
    const double TL = P_TL;
    int starts = 0;
    Route best = multi_start<Route>(gen, improve, cost, rng, timer, TL * 0.4, TL * 0.4 / P_STARTS, starts);
    long long it = 0, acc = 0;
    best = ruin_recreate(best, ruin, recreate, cost, rng, timer, TL, P_SLACK, it, acc);
    cerr << "[lns] final phase iters=" << it << " accepted=" << acc << "\n";

    // 検証と出力
    int T = route_len(best);
    bool ok = best.cnt() == PICK;
    vector<int> seen(NO, 0);
    for (int p : best.pt) { int o = p >> 1; if (p & 1) ok &= seen[o] == 1; else ok &= seen[o] == 0; seen[o]++; }
    cout << PICK; for (int p : best.pt) if (!(p & 1)) cout << ' ' << (p >> 1) + 1; cout << '\n';
    cout << best.pt.size() + 2 << ' ' << OX << ' ' << OY;
    for (int p : best.pt) { int x, y; coord(p, x, y); cout << ' ' << x << ' ' << y; }
    cout << ' ' << OX << ' ' << OY << '\n';
    cerr << "[result] T=" << T << " valid=" << ok << " score=" << llround(1e8 / (1000.0 + T)) << " starts=" << starts
         << " time=" << (int)timer.ms() << "ms\n";
}
