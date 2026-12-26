// =====================================================================
//  巡回路の局所探索（2-opt / Or-opt + 近傍リスト + don't-look bits + 反復局所探索）   [C++20 / 単一ファイル]
// ---------------------------------------------------------------------
//  点が数千ある巡回・経路の問題で、焼きなまし（sa/3 のデモ）より速く良い巡回路を作るための部品。
//  ランダムに手を引く焼きなましと違い、「改善しうる点」だけを待ち行列で回すので、N が大きくても速い。
//
//  部品:
//    build_neighbors   : 各点の近い順 K 点（バケット格子で O(N·K)。K = 8〜12 が目安）
//    Tour              : 配列 + 位置の逆引き。2-opt の区間反転は短い側を反転する（平均 O(N/4) より小さい）
//    two_opt_move      : 近傍リストの点 c について「a–b, c–d を a–c, b–d に」の改善を探す（両方向）
//    or_opt_move       : 長さ 1〜3 の区間を、近傍の点の隣へ（反転も試す）移す
//    local_search      : don't-look bits の待ち行列。改善した手の端点だけを待ち行列に戻す
//    double_bridge     : 近い範囲（WINDOW 個以内）の 3 か所で切ってつなぎ替える（2-opt では戻せない変形）
//    ils               : キック → 局所探索 → 良くなれば採用、だめなら元に戻す（反復局所探索）
//  経路（巡回しない）にしたいとき: 距離 0 のダミー点を 1 つ足して巡回路を作り、ダミーで切る。
//    始点を固定するなら、ダミーと始点の距離を 0、ダミーとほかの点の距離を大きくする（dist を書き換える）
//
//  計算量: 初期の局所探索は O(N·K) 回の候補評価 + 反転。ILS 1 回は O(WINDOW·K) 程度 + 元に戻すコピー O(N)
//  入力（任意）: N / x y を N 行。空なら一様ランダム 2000 点（座標 0〜1000）で動かす
//  cerr: [nn] 最近傍法の長さ、[ls] 局所探索後、[ils] 反復回数・採用数・長さ、
//        [ratio] 一様ランダム点の最適長の目安 0.7124·√(N·面積) との比（1.05 前後なら良い）、[check] 追跡値と全計算の一致、
//        [selftest] 小さい n で全順列の最適値と一致した数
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
    inline double next_double() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};

// #####################################################################
// #  ■ 問題ごとに書き換える部分: 点と距離
// #####################################################################
constexpr double TIME_LIMIT_MS = 1900;
constexpr int K_NEI = 10;      // 近傍リストの長さ
constexpr int WINDOW = 50;     // double-bridge で切る 3 か所を選ぶ範囲（位置の差）
int N;
vector<double> X, Y;
inline double dist(int a, int b) { double dx = X[a] - X[b], dy = Y[a] - Y[b]; return sqrt(dx * dx + dy * dy); }
// #####################################################################

constexpr double EPS = 1e-9;
vector<array<int, K_NEI>> nei;
vector<int> nei_cnt;

// 近い順 K 点。点をバケット格子に入れ、自分の周りのバケットから広げて集める
void build_neighbors() {
    nei.assign(N, {}); nei_cnt.assign(N, 0);
    const int K = min(K_NEI, N - 1);
    if (K <= 0) return;
    double minx = *min_element(X.begin(), X.end()), maxx = *max_element(X.begin(), X.end());
    double miny = *min_element(Y.begin(), Y.end()), maxy = *max_element(Y.begin(), Y.end());
    int G = max(1, (int)sqrt(N / 2.0));
    double cw = max(maxx - minx, 1e-9) / G, ch = max(maxy - miny, 1e-9) / G;
    vector<vector<int>> bucket(G * G);
    auto bx = [&](int p) { return min(G - 1, (int)((X[p] - minx) / cw)); };
    auto by = [&](int p) { return min(G - 1, (int)((Y[p] - miny) / ch)); };
    for (int p = 0; p < N; p++) bucket[bx(p) * G + by(p)].push_back(p);
    vector<pair<double, int>> cand;
    for (int p = 0; p < N; p++) {
        int r = 1;
        while (true) {
            cand.clear();
            for (int i = max(0, bx(p) - r); i <= min(G - 1, bx(p) + r); i++)
                for (int j = max(0, by(p) - r); j <= min(G - 1, by(p) + r); j++)
                    for (int q : bucket[i * G + j]) if (q != p) cand.push_back({dist(p, q), q});
            // r 個先のバケットまで見たとき、K 番目が r·min(cw,ch) 以内なら確定（それより外の点は必ず遠い）
            if ((int)cand.size() >= K) {
                nth_element(cand.begin(), cand.begin() + K - 1, cand.end());
                if (cand[K - 1].first <= r * min(cw, ch) || r >= G) break;
            } else if (r >= G) break;
            r++;
        }
        sort(cand.begin(), cand.end());
        nei_cnt[p] = min<int>(K, cand.size());
        for (int k = 0; k < nei_cnt[p]; k++) nei[p][k] = cand[k].second;
    }
}

struct Tour {
    vector<int> t, pos;
    double len = 0;
    inline int succ(int a) const { int i = pos[a] + 1; return t[i == N ? 0 : i]; }
    inline int pred(int a) const { int i = pos[a] - 1; return t[i < 0 ? N - 1 : i]; }
    double full_length() const { double s = 0; for (int i = 0; i < N; i++) s += dist(t[i], t[(i + 1) % N]); return s; }
    void set(const vector<int>& order) { t = order; pos.assign(N, 0); for (int i = 0; i < N; i++) pos[t[i]] = i; len = full_length(); }
    // 位置 i から j まで（前向き・巡回）を反転。短い側を反転する（向きの違う同じ巡回路になる）
    void reverse_path(int i, int j) {
        int L = (j - i + N) % N + 1;
        if (2 * L > N) { int ni = (j + 1) % N, nj = (i - 1 + N) % N; i = ni; j = nj; L = N - L; }
        for (int k = 0; k < L / 2; k++) {
            int a = t[i], b = t[j];
            t[i] = b; pos[b] = i; t[j] = a; pos[a] = j;
            if (++i == N) i = 0;
            if (--j < 0) j = N - 1;
        }
    }
};

// ------------------------------- 局所探索 -------------------------------
Tour T;
deque<int> que; vector<char> inq;
inline void push(int a) { if (!inq[a]) { inq[a] = 1; que.push_back(a); } }

// 2-opt: a の隣の辺 (a, b) を、近傍 c の辺 (c, d) とつなぎ替える。改善したら true
bool two_opt_move(int a) {
    for (int dir = 0; dir < 2; dir++) {
        const int b = dir == 0 ? T.succ(a) : T.pred(a);
        const double dab = dist(a, b);
        for (int k = 0; k < nei_cnt[a]; k++) {
            const int c = nei[a][k];
            const double g1 = dab - dist(a, c);
            if (g1 <= EPS) break;   // 近い順なので、ここから先は改善しない
            const int d = dir == 0 ? T.succ(c) : T.pred(c);
            if (c == b || d == a) continue;
            const double gain = g1 + dist(c, d) - dist(b, d);
            if (gain > EPS) {
                if (dir == 0) T.reverse_path(T.pos[b], T.pos[c]);   // a b … c d → a c … b d
                else T.reverse_path(T.pos[c], T.pos[b]);            // d c … b a → d b … c a
                T.len -= gain;
                push(a); push(b); push(c); push(d);
                return true;
            }
        }
    }
    return false;
}
// 区間 [s1 … s2]（前向き L 個）を、辺 (u, v=succ(u)) の間へ移す（rev なら反転して）。O(N) で作り直す
vector<int> buf;
void move_segment(int s1, int L, int u, bool rev) {
    vector<int> seg(L);
    for (int k = 0, x = s1; k < L; k++, x = T.succ(x)) seg[k] = x;
    if (rev) reverse(seg.begin(), seg.end());
    const int nx = T.succ(seg[rev ? 0 : L - 1]);   // 区間の次
    buf.clear();
    for (int x = nx, c = 0; c < N - L; c++, x = T.succ(x)) {
        buf.push_back(x);
        if (x == u) buf.insert(buf.end(), seg.begin(), seg.end());
    }
    T.t.swap(buf);
    for (int i = 0; i < N; i++) T.pos[T.t[i]] = i;
}
// Or-opt: a から始まる長さ 1〜3 の区間を、区間の端の近傍の隣へ移す
bool or_opt_move(int a) {
    for (int L = 1; L <= 3 && L <= N - 3; L++) {
        int s1 = a, s2 = a;
        for (int k = 1; k < L; k++) s2 = T.succ(s2);
        const int p = T.pred(s1), nx = T.succ(s2);
        const double rem = dist(p, s1) + dist(s2, nx) - dist(p, nx);
        if (rem <= EPS) continue;
        auto in_seg = [&](int x) { int d = (T.pos[x] - T.pos[s1] + N) % N; return d < L; };
        for (int e = 0; e < 2; e++) {
            const int end = e == 0 ? s1 : s2;
            for (int k = 0; k < nei_cnt[end]; k++) {
                const int c = nei[end][k];
                if (dist(end, c) >= rem) break;
                if (in_seg(c)) continue;
                for (int side = 0; side < 2; side++) {   // 辺 (c, succ c) と (pred c, c)
                    const int u = side == 0 ? c : T.pred(c), v = T.succ(u);
                    if (in_seg(u) || in_seg(v)) continue;
                    const double duv = dist(u, v);
                    const double add_f = dist(u, s1) + dist(s2, v) - duv, add_r = dist(u, s2) + dist(s1, v) - duv;
                    const bool rev = add_r < add_f;
                    const double gain = rem - min(add_f, add_r);
                    if (gain > EPS) {
                        move_segment(s1, L, u, rev);
                        T.len -= gain;
                        push(p); push(nx); push(s1); push(s2); push(u); push(v);
                        return true;
                    }
                }
            }
        }
    }
    return false;
}
long long ls_moves = 0;
void local_search() {
    while (!que.empty()) {
        int a = que.front(); que.pop_front(); inq[a] = 0;
        if (two_opt_move(a) || or_opt_move(a)) ls_moves++;
    }
}
// 近い範囲の double-bridge: 位置 i < j < k（i から WINDOW 以内）で切り、A B C D → A C B D
void double_bridge(XorShift64& rng) {
    if (N < 8) return;
    const int w = min(WINDOW, N - 2);
    const int s = (int)rng.next_int(N);
    // s を先頭に回した並びで考える（巡回なので回転しても同じ）
    int o[3];
    while (true) {
        for (int q = 0; q < 3; q++) o[q] = 1 + (int)rng.next_int(w - 1);
        sort(o, o + 3);
        if (o[0] < o[1] && o[1] < o[2]) break;
    }
    auto at = [&](int off) { return T.t[(s + off) % N]; };
    const int a1 = at(0), a2 = at(1), b1 = at(o[0]), b2 = at(o[0] + 1), c1 = at(o[1]), c2 = at(o[1] + 1), d1 = at(o[2]), d2 = at(o[2] + 1);
    (void)a2;
    // 区間 B = (0, o0], C = (o0, o1], D' = (o1, o2] の並びを B C D' → C B D' … ではなく、標準形 A C B D に:
    // ここでは A = [.., 0]、B = [1, o0]、C = [o0+1, o1]、残りは o1+1 以降（o2 は 3 本目の切れ目として使う: A D C B）
    const double before = dist(a1, at(1)) + dist(b1, b2) + dist(c1, c2) + dist(d1, d2);
    // A | B | C | D | E  →  A | D | C | B | E  （B=[1,o0], C=[o0+1,o1], D=[o1+1,o2]）
    const double after = dist(a1, c2) + dist(d1, b2) + dist(c1, at(1)) + dist(b1, d2);
    vector<int> seg;
    seg.reserve(o[2]);
    for (int off = o[1] + 1; off <= o[2]; off++) seg.push_back(at(off));   // D
    for (int off = o[0] + 1; off <= o[1]; off++) seg.push_back(at(off));   // C
    for (int off = 1; off <= o[0]; off++) seg.push_back(at(off));          // B
    for (int off = 1; off <= o[2]; off++) { int idx = (s + off) % N; T.t[idx] = seg[off - 1]; T.pos[seg[off - 1]] = idx; }
    T.len += after - before;
    for (int off : {0, 1, o[0], o[0] + 1, o[1], o[1] + 1, o[2], o[2] + 1}) push(at(off % N));
}
// 反復局所探索。良くなれば採用、悪ければ元に戻す（同じ長さは採用して横に動く）
long long ils_iter = 0, ils_acc = 0;
void ils(XorShift64& rng, double time_limit) {
    vector<int> save_t, save_pos;
    while (timer.ms() < time_limit) {
        for (int rep = 0; rep < 16; rep++) {
            save_t = T.t; save_pos = T.pos;
            const double before = T.len;
            double_bridge(rng);
            local_search();
            ils_iter++;
            if (T.len <= before + EPS) ils_acc++;
            else { T.t.swap(save_t); T.pos.swap(save_pos); T.len = before; }
        }
    }
}

// 最近傍法の初期解
vector<int> nearest_neighbor_tour() {
    vector<char> used(N, 0); vector<int> order{0}; used[0] = 1;
    // 近傍リストを先に見て、なければ全探索
    for (int step = 1; step < N; step++) {
        int cur = order.back(), nxt = -1;
        for (int k = 0; k < nei_cnt[cur]; k++) if (!used[nei[cur][k]]) { nxt = nei[cur][k]; break; }
        if (nxt < 0) { double bd = 1e300; for (int q = 0; q < N; q++) if (!used[q] && dist(cur, q) < bd) { bd = dist(cur, q); nxt = q; } }
        used[nxt] = 1; order.push_back(nxt);
    }
    return order;
}
// 全体: 近傍リスト → 最近傍法 → 局所探索 → 残り時間で ILS
void solve(XorShift64& rng, double time_limit, bool quiet = false) {
    build_neighbors();
    T.set(nearest_neighbor_tour());
    if (!quiet) cerr << "[nn] len=" << fixed << setprecision(1) << T.len << " time=" << (int)timer.ms() << "ms\n";
    inq.assign(N, 0); que.clear();
    for (int a = 0; a < N; a++) push(a);
    local_search();
    if (!quiet) cerr << "[ls] len=" << T.len << " moves=" << ls_moves << " time=" << (int)timer.ms() << "ms\n";
    if (N >= 8) ils(rng, time_limit);
    if (!quiet) cerr << "[ils] iter=" << ils_iter << " accepted=" << ils_acc << " len=" << T.len << " time=" << (int)timer.ms() << "ms\n";
}

// 小さい n で全順列の最適値と比べる（短い ILS で最適に届くか）
void selftest() {
    XorShift64 rng(12345);
    int match = 0, cases = 60, bad_track = 0;
    for (int c = 0; c < cases; c++) {
        N = 9; X.resize(N); Y.resize(N);
        for (int i = 0; i < N; i++) { X[i] = rng.next_int(1000); Y[i] = rng.next_int(1000); }
        vector<int> p(N); iota(p.begin(), p.end(), 0);
        double opt = 1e300;
        do { double s = 0; for (int i = 0; i < N; i++) s += dist(p[i], p[(i + 1) % N]); opt = min(opt, s); } while (next_permutation(p.begin() + 1, p.end()));
        ils_iter = ils_acc = ls_moves = 0;
        solve(rng, timer.ms() + 5, true);
        match += fabs(T.len - opt) < 1e-6;
        bad_track += fabs(T.len - T.full_length()) > 1e-6;
    }
    cerr << "[selftest] n=9: optimal " << match << "/" << cases << "  tracking_errors=" << bad_track << "\n";
}

int main() {
    XorShift64 rng(2026);
    bool given = false;
    if (cin >> N) {
        X.resize(N); Y.resize(N);
        for (int i = 0; i < N; i++) cin >> X[i] >> Y[i];
        given = true;
    }
    if (!given) {
        selftest();
        N = 2000; X.resize(N); Y.resize(N);
        for (int i = 0; i < N; i++) { X[i] = rng.next_double() * 1000; Y[i] = rng.next_double() * 1000; }
        cerr << "[info] no input: random N=" << N << "\n";
    }
    ils_iter = ils_acc = ls_moves = 0;
    solve(rng, TIME_LIMIT_MS);
    if (!given) cerr << "[ratio] len / (0.7124·√(N·A)) = " << setprecision(4) << T.len / (0.7124 * sqrt(N * 1e6)) << "\n";
    const double full = T.full_length();
    vector<int> chk = T.t; sort(chk.begin(), chk.end());
    bool perm_ok = true; for (int i = 0; i < N; i++) perm_ok &= chk[i] == i;
    cerr << "[check] tracked=" << setprecision(3) << T.len << " full=" << full << " match=" << (fabs(full - T.len) < 1e-6 * max(1.0, full)) << " valid_tour=" << perm_ok << "\n";
    for (int v : T.t) cout << v << '\n';
}
