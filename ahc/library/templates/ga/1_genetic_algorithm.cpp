// =====================================================================
//  遺伝的アルゴリズム（メメティック + 島モデル）       [C++20 / 単一ファイル]
// ---------------------------------------------------------------------
//  考え方:
//    解の集団を持ち、2 つの親を選んで交叉 → 突然変異 → 局所探索（山登り）で子を作り、
//    子が集団の最悪より良く、同じ解（ハッシュ）が無ければ入れ替える（定常状態型）。
//    集団を ISLANDS 個の島に分けて別々に進化させ、MIGRATE_EVERY 世代ごとに各島の最良を隣の島へ送る
//    （島ごとに違う谷を探すので、集団全体が 1 つの解に収束しにくい）。
//    局所探索を挟む GA は「メメティック」と呼ばれ、AHC で GA を使うならほぼこの形。
//  使いどころ: 良い解どうしの「部分」を組み合わせると良くなる問題（巡回路・割り当て・順列）。
//    焼きなましで十分な問題の方が多い。焼きなましが同じような局所解ばかりに行くときに試す
//
//  書き換えるのは「問題ごとに書き換える部分」:
//    struct Indiv { cost（小さいほど良い）, hash, random_init, crossover(a, b), mutate, local_search, full_cost }
//    交叉は「親の良い部分を壊さずに受け継ぐ」ものを選ぶ（順列なら順序交叉 OX、辺を受け継ぐ EAX など）
//
//  デモ: ランダム点の巡回セールスマン。交叉 = 順序交叉（OX）、突然変異 = double-bridge、局所探索 = 2-opt（近傍リスト）
//
//  cerr の見方:
//    [ga]  世代ごとの最良・集団の平均・異なる解の割合・作り直し回数。平均が最良にすぐ張り付くなら多様性が
//          足りない（POP を増やす、突然変異を強く、島を増やす）。作り直しても最良が動かないなら局所探索か交叉を見直す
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

// #####################################################################
// #  ■ 問題ごとに書き換える部分（ここから）
// #####################################################################
constexpr double TIME_LIMIT_MS = 1900;
constexpr int MAXN = 1000, KNN = 8;
int N;
double PX[MAXN], PY[MAXN];
int NEAR[MAXN][KNN];
inline double dist(int a, int b) { return hypot(PX[a] - PX[b], PY[a] - PY[b]); }

void read_input(XorShift64& rng) {
    if (!(cin >> N)) { N = 300; for (int i = 0; i < N; i++) PX[i] = rng.range(0, 1000), PY[i] = rng.range(0, 1000); cerr << "[info] no input: generated N=" << N << "\n"; }
    else for (int i = 0; i < N; i++) cin >> PX[i] >> PY[i];
    for (int i = 0; i < N; i++) {   // 近傍リスト（近い順に KNN 点）
        vector<pair<double, int>> v;
        for (int j = 0; j < N; j++) if (j != i) v.push_back({dist(i, j), j});
        partial_sort(v.begin(), v.begin() + KNN, v.end());
        for (int k = 0; k < KNN; k++) NEAR[i][k] = v[k].second;
    }
}

struct Indiv {
    vector<int> tour;
    double cost = 0;
    uint64_t hash = 0;
    double full_cost() const { double s = 0; for (int i = 0; i < N; i++) s += dist(tour[i], tour[(i + 1) % N]); return s; }
    // 向きと始点によらないハッシュ（辺の集合の XOR）
    void rehash() {
        hash = 0;
        for (int i = 0; i < N; i++) {
            uint64_t a = min(tour[i], tour[(i + 1) % N]), b = max(tour[i], tour[(i + 1) % N]);
            uint64_t z = (a << 32 | b) * 0x9E3779B97F4A7C15ULL; z ^= z >> 29; z *= 0xBF58476D1CE4E5B9ULL; z ^= z >> 32;
            hash ^= z;
        }
    }
    void random_init(XorShift64& rng) {
        tour.resize(N); iota(tour.begin(), tour.end(), 0);
        for (int i = N - 1; i > 0; i--) swap(tour[i], tour[rng.next_int(i + 1)]);
    }
    // 順序交叉（OX）: a の区間 [l, r] をそのまま写し、残りを b の並び順で埋める
    void crossover(const Indiv& a, const Indiv& b, XorShift64& rng) {
        tour.assign(N, -1);
        int l = rng.next_int(N), r = rng.next_int(N);
        if (l > r) swap(l, r);
        static vector<char> used; used.assign(N, 0);
        for (int i = l; i <= r; i++) { tour[i] = a.tour[i]; used[a.tour[i]] = 1; }
        int k = (r + 1) % N;
        for (int t = 0; t < N; t++) { int c = b.tour[(r + 1 + t) % N]; if (!used[c]) { tour[k] = c; k = (k + 1) % N; } }
    }
    void mutate(XorShift64& rng) {   // double-bridge（2-opt では戻せない大きな変形）
        int c[3];
        do { for (int& v : c) v = rng.range(1, N - 1); sort(c, c + 3); } while (c[0] == c[1] || c[1] == c[2]);
        vector<int> t; t.reserve(N);
        t.insert(t.end(), tour.begin(), tour.begin() + c[0]);
        t.insert(t.end(), tour.begin() + c[1], tour.begin() + c[2]);
        t.insert(t.end(), tour.begin() + c[0], tour.begin() + c[1]);
        t.insert(t.end(), tour.begin() + c[2], tour.end());
        tour = t;
    }
    // 2-opt の山登り（近傍リストで候補を絞る）
    void local_search() {
        static vector<int> pos; pos.assign(N, 0);
        for (int i = 0; i < N; i++) pos[tour[i]] = i;
        bool upd = true;
        while (upd) {
            upd = false;
            for (int i = 0; i < N; i++) {
                const int a = tour[i], b = tour[(i + 1) % N];
                const double dab = dist(a, b);
                for (int k = 0; k < KNN; k++) {
                    const int c = NEAR[a][k];
                    if (dist(a, c) >= dab) break;
                    int j = pos[c];
                    const int d = tour[(j + 1) % N];
                    if (c == b || d == a) continue;
                    const double dl = dist(a, c) + dist(b, d) - dab - dist(c, d);
                    if (dl < -1e-9) {   // 辺 (a,b),(c,d) → (a,c),(b,d): [i+1, j] を反転
                        int x = (i + 1) % N, y = j;
                        int len = ((y - x) % N + N) % N + 1;
                        for (int s = 0; s < len / 2; s++) {
                            int p = (x + s) % N, q = ((y - s) % N + N) % N;
                            swap(tour[p], tour[q]); pos[tour[p]] = p; pos[tour[q]] = q;
                        }
                        upd = true;
                        break;
                    }
                }
            }
        }
    }
};
// #####################################################################
// #  ■ 問題ごとに書き換える部分（ここまで）
// #####################################################################

// =====================================================================
//  フレームワーク（通常は書き換えない）
// =====================================================================
constexpr int ISLANDS = 4, POP = 16, MIGRATE_EVERY = 50;
constexpr double MUTATE_P = 0.3;
constexpr int STAGNATION = 300;   // この世代数だけ 1 つも子が入らなければ、各島の最良以外を作り直す（多様性の回復）

struct Island {
    vector<Indiv> pop;
    unordered_set<uint64_t> seen;
    int worst() const { int w = 0; for (int i = 1; i < (int)pop.size(); i++) if (pop[i].cost > pop[w].cost) w = i; return w; }
    int best() const { int b = 0; for (int i = 1; i < (int)pop.size(); i++) if (pop[i].cost < pop[b].cost) b = i; return b; }
    // 子を入れる: 最悪より良く、同じ解が無ければ最悪と入れ替える
    bool offer(Indiv&& c) {
        if (seen.count(c.hash)) return false;
        int w = worst();
        if (c.cost >= pop[w].cost) return false;
        seen.erase(pop[w].hash); seen.insert(c.hash);
        pop[w] = std::move(c);
        return true;
    }
    int tournament(XorShift64& rng) const {   // 2 人から良い方
        int a = rng.next_int(pop.size()), b = rng.next_int(pop.size());
        return pop[a].cost < pop[b].cost ? a : b;
    }
};

inline void finish(Indiv& c) { c.local_search(); c.cost = c.full_cost(); c.rehash(); }

int main() {
    XorShift64 rng(20261206);
    read_input(rng);
    vector<Island> isl(ISLANDS);
    for (auto& is : isl) for (int k = 0; k < POP; k++) {
        Indiv c; c.random_init(rng); finish(c);
        if (is.seen.insert(c.hash).second) is.pop.push_back(std::move(c)); else k--;
    }
    long long gen = 0, accepted = 0, last_accept = 0, restarts = 0;
    double next_log = 0;
    while (timer.ms() < TIME_LIMIT_MS) {
        for (auto& is : isl) {
            const Indiv& a = is.pop[is.tournament(rng)];
            const Indiv& b = is.pop[is.tournament(rng)];
            Indiv c;
            c.crossover(a, b, rng);
            if (rng.next_double() < MUTATE_P) c.mutate(rng);
            finish(c);
            if (is.offer(std::move(c))) { accepted++; last_accept = gen; }
        }
        gen++;
        if (gen - last_accept > STAGNATION) {   // 停滞: 最良だけ残して作り直す
            for (auto& is : isl) {
                const int b = is.best();
                Indiv keep = is.pop[b];
                is.pop.clear(); is.seen.clear(); is.pop.push_back(keep); is.seen.insert(keep.hash);
                while ((int)is.pop.size() < POP) { Indiv c; c.random_init(rng); finish(c); if (is.seen.insert(c.hash).second) is.pop.push_back(std::move(c)); }
            }
            restarts++; last_accept = gen;
        }
        if (gen % MIGRATE_EVERY == 0)   // 移住: 各島の最良を隣の島へ
            for (int i = 0; i < ISLANDS; i++) { Indiv m = isl[i].pop[isl[i].best()]; isl[(i + 1) % ISLANDS].offer(std::move(m)); }
        if (timer.ms() >= next_log) {
            double bst = 1e18, avg = 0; int cnt = 0; unordered_set<uint64_t> all;
            for (auto& is : isl) for (auto& p : is.pop) { bst = min(bst, p.cost); avg += p.cost; cnt++; all.insert(p.hash); }
            cerr << fixed << setprecision(1) << "[ga] gen=" << setw(6) << gen << " best=" << bst << " avg=" << avg / cnt
                 << " distinct=" << setprecision(0) << 100.0 * all.size() / cnt << "% accepted=" << accepted << " restarts=" << restarts << " time=" << (int)timer.ms() << "ms\n";
            next_log += TIME_LIMIT_MS / 8;
        }
    }
    const Indiv* best = nullptr;
    for (auto& is : isl) for (auto& p : is.pop) if (!best || p.cost < best->cost) best = &p;
    for (int i = 0; i < N; i++) cout << best->tour[i] << (i + 1 < N ? ' ' : '\n');
    vector<char> chk(N, 0); bool perm = (int)best->tour.size() == N;
    for (int v : best->tour) { if (v < 0 || v >= N || chk[v]) perm = false; else chk[v] = 1; }
    cerr << "[check] permutation=" << perm << " cost tracked=" << best->cost << " full=" << best->full_cost() << "\n";
    cerr << "[result] score=" << fixed << setprecision(1) << best->full_cost() << " generations=" << gen << " restarts=" << restarts << " time=" << (int)timer.ms() << "ms\n";
}
