// =====================================================================
//  幾何の部品（整数座標）   [C++20 / 単一ファイル]
// ---------------------------------------------------------------------
//  AHC の幾何問題（多角形の網・矩形の配置・線分を引く問題）で、解が条件を満たすかの判定と評価に使う。
//  座標は整数（long long）。外積は __int128 で計算するので |座標| ≤ 10^9 まで誤差なし。
//
//  部品:
//    cross / orient           : 外積と向き（+1 左回り, 0 一直線, −1 右回り）
//    on_segment               : 点が線分上にあるか
//    seg_intersect            : 2 線分が共有点を持つか（端点で接する・重なるも含む）。proper = 内部で交差するか
//    convex_hull              : 凸包（Andrew 法、一直線上の点は除く、左回り）O(n log n)
//    area2                    : 多角形の面積の 2 倍（符号つき。左回りなら正）
//    point_in_polygon         : 0 = 外, 1 = 辺の上, 2 = 内（交差数え上げ）O(n)
//    is_simple_polygon        : 隣り合わない辺が交わらず、隣り合う辺が端点だけを共有するか O(n²)
//    RectilinearChecker       : 辺が軸に平行な多角形の検査（AHC039 型: 頂点数・周長・自己交差）
//    count_inside_rectilinear : 軸平行な多角形の内側の点の数。走査線 + Fenwick で O((n + m) log m)
//                               頂点が数百以上なら点ごとの判定より速い（278 頂点・1 万点で 3.0ms 対 8.1ms）
//  動作確認: 入力なしで実行すると、各部品を別の方法（有理数での計算・角度の和・総当たり）と照合する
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
};

using ll = long long;
struct Pt {
    ll x, y;
    Pt operator-(const Pt& o) const { return {x - o.x, y - o.y}; }
    bool operator==(const Pt& o) const { return x == o.x && y == o.y; }
    bool operator<(const Pt& o) const { return x != o.x ? x < o.x : y < o.y; }
};
inline __int128 cross(const Pt& a, const Pt& b) { return (__int128)a.x * b.y - (__int128)a.y * b.x; }
inline __int128 cross(const Pt& o, const Pt& a, const Pt& b) { return cross(a - o, b - o); }
inline int orient(const Pt& o, const Pt& a, const Pt& b) { __int128 c = cross(o, a, b); return (c > 0) - (c < 0); }
// p が線分 ab 上（端点を含む）にあるか
inline bool on_segment(const Pt& a, const Pt& b, const Pt& p) {
    return orient(a, b, p) == 0 && min(a.x, b.x) <= p.x && p.x <= max(a.x, b.x) && min(a.y, b.y) <= p.y && p.y <= max(a.y, b.y);
}
// 線分 ab と cd が共有点を持つか（接する・重なるも含む）
bool seg_intersect(const Pt& a, const Pt& b, const Pt& c, const Pt& d) {
    const int o1 = orient(a, b, c), o2 = orient(a, b, d), o3 = orient(c, d, a), o4 = orient(c, d, b);
    if (o1 * o2 < 0 && o3 * o4 < 0) return true;
    return on_segment(a, b, c) || on_segment(a, b, d) || on_segment(c, d, a) || on_segment(c, d, b);
}
// 内部どうしで交差するか（端点で接する・一直線に重なるは含まない）
inline bool seg_proper(const Pt& a, const Pt& b, const Pt& c, const Pt& d) {
    return orient(a, b, c) * orient(a, b, d) < 0 && orient(c, d, a) * orient(c, d, b) < 0;
}
// 凸包（左回り、一直線上の点は除く）。点が 2 個以下・全部一直線なら端点だけ
vector<Pt> convex_hull(vector<Pt> p) {
    sort(p.begin(), p.end()); p.erase(unique(p.begin(), p.end()), p.end());
    if (p.size() <= 2) return p;
    vector<Pt> h(2 * p.size()); int k = 0;
    for (size_t i = 0; i < p.size(); i++) { while (k >= 2 && cross(h[k - 2], h[k - 1], p[i]) <= 0) k--; h[k++] = p[i]; }
    for (int i = (int)p.size() - 2, t = k + 1; i >= 0; i--) { while (k >= t && cross(h[k - 2], h[k - 1], p[i]) <= 0) k--; h[k++] = p[i]; }
    h.resize(k - 1);
    return h;
}
// 面積の 2 倍（符号つき）
__int128 area2(const vector<Pt>& poly) {
    __int128 s = 0; const int n = (int)poly.size();
    for (int i = 0; i < n; i++) s += cross(poly[i], poly[(i + 1) % n]);
    return s;
}
// 0 = 外, 1 = 辺の上, 2 = 内
int point_in_polygon(const vector<Pt>& poly, const Pt& p) {
    const int n = (int)poly.size(); bool in = false;
    for (int i = 0; i < n; i++) {
        Pt a = poly[i], b = poly[(i + 1) % n];
        if (on_segment(a, b, p)) return 1;
        if (a.y > b.y) swap(a, b);
        // 半開区間 [a.y, b.y) で横切るか（頂点を 2 回数えない）
        if (a.y <= p.y && p.y < b.y && cross(a, b, p) > 0) in = !in;
    }
    return in ? 2 : 0;
}
// 単純多角形か: 隣り合わない辺は共有点なし、隣り合う辺は共有点 1 つ（折り返して重ならない）、頂点の重複なし
bool is_simple_polygon(const vector<Pt>& poly) {
    const int n = (int)poly.size();
    if (n < 3) return false;
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) if (poly[i] == poly[j]) return false;
    for (int i = 0; i < n; i++) {
        const Pt &a = poly[i], &b = poly[(i + 1) % n];
        for (int j = i + 1; j < n; j++) {
            const Pt &c = poly[j], &d = poly[(j + 1) % n];
            const bool adj = j == i + 1 || (i == 0 && j == n - 1);
            if (!adj) { if (seg_intersect(a, b, c, d)) return false; continue; }
            // 隣り合う辺: 共有する頂点以外で重ならない（一直線で逆向きに折り返していない）
            const Pt& s = j == i + 1 ? b : a;           // 共有点
            const Pt& u = j == i + 1 ? a : b;           // 辺 i のもう一方
            const Pt& w = j == i + 1 ? d : c;           // 辺 j のもう一方
            if (orient(s, u, w) == 0 && ((u.x - s.x) * (w.x - s.x) + (u.y - s.y) * (w.y - s.y)) > 0) return false;
        }
    }
    if (area2(poly) == 0) return false;
    return true;
}
// 軸平行な多角形の検査（AHC039 型）。理由つきで返す
struct RectilinearChecker {
    int max_vertices = 1000; ll max_perimeter = 400000; ll lo = 0, hi = 100000;
    string check(const vector<Pt>& poly) const {
        const int n = (int)poly.size();
        if (n < 4) return "too few vertices";
        if (n > max_vertices) return "too many vertices";
        ll per = 0;
        for (int i = 0; i < n; i++) {
            const Pt &a = poly[i], &b = poly[(i + 1) % n];
            if (a.x < lo || a.x > hi || a.y < lo || a.y > hi) return "out of range";
            if (a.x != b.x && a.y != b.y) return "edge not axis-parallel";
            if (a == b) return "zero-length edge";
            per += llabs(a.x - b.x) + llabs(a.y - b.y);
        }
        if (per > max_perimeter) return "perimeter too long";
        if (!is_simple_polygon(poly)) return "not simple";
        return "ok";
    }
};
// 軸平行な多角形の内側（境界を含む）にある点の数。縦の辺だけを見て、x で走査しながら
// 「y の区間ごとの内外の切り替え」を Fenwick に持つ: 点 (x, y) の内外 = x 以下の縦の辺で y を覆うものの数の偶奇
//   境界上の点も数える（AHC039 の「網の上の魚は中」に合わせる）。O((n + m) log m)
ll count_inside_rectilinear(const vector<Pt>& poly, const vector<Pt>& pts) {
    ll cnt = 0;
    // 境界上の点は先に数えて除く（判定を単純にするため）
    vector<char> done(pts.size(), 0);
    {
        // 点を座標で引けるように: 各辺について、その上の点を二分探索で探す
        vector<int> byx(pts.size()), byy(pts.size());
        iota(byx.begin(), byx.end(), 0); iota(byy.begin(), byy.end(), 0);
        sort(byx.begin(), byx.end(), [&](int a, int b) { return pts[a].x != pts[b].x ? pts[a].x < pts[b].x : pts[a].y < pts[b].y; });
        sort(byy.begin(), byy.end(), [&](int a, int b) { return pts[a].y != pts[b].y ? pts[a].y < pts[b].y : pts[a].x < pts[b].x; });
        const int n = (int)poly.size();
        for (int i = 0; i < n; i++) {
            Pt a = poly[i], b = poly[(i + 1) % n];
            if (a.x == b.x) {   // 縦の辺: x = a.x, y ∈ [min, max]
                ll y0 = min(a.y, b.y), y1 = max(a.y, b.y);
                auto it = lower_bound(byx.begin(), byx.end(), -1, [&](int k, int) { return pts[k].x < a.x || (pts[k].x == a.x && pts[k].y < y0); });
                for (; it != byx.end() && pts[*it].x == a.x && pts[*it].y <= y1; ++it) if (!done[*it]) { done[*it] = 1; cnt++; }
            } else {
                ll x0 = min(a.x, b.x), x1 = max(a.x, b.x);
                auto it = lower_bound(byy.begin(), byy.end(), -1, [&](int k, int) { return pts[k].y < a.y || (pts[k].y == a.y && pts[k].x < x0); });
                for (; it != byy.end() && pts[*it].y == a.y && pts[*it].x <= x1; ++it) if (!done[*it]) { done[*it] = 1; cnt++; }
            }
        }
    }
    // 残りの点: x の小さい順に縦の辺を Fenwick（y の区間の反転を差分で）へ入れ、点の y で偶奇を読む
    vector<ll> ys; for (auto& p : pts) ys.push_back(p.y);
    sort(ys.begin(), ys.end()); ys.erase(unique(ys.begin(), ys.end()), ys.end());
    const int M = (int)ys.size();
    vector<int> fw(M + 1, 0);
    auto add = [&](int i, int v) { for (i++; i <= M; i += i & -i) fw[i] += v; };
    auto sum = [&](int i) { int s = 0; for (i++; i > 0; i -= i & -i) s += fw[i]; return s; };
    struct VE { ll x, y0, y1; };
    vector<VE> ve;
    const int n = (int)poly.size();
    for (int i = 0; i < n; i++) { Pt a = poly[i], b = poly[(i + 1) % n]; if (a.x == b.x) ve.push_back({a.x, min(a.y, b.y), max(a.y, b.y)}); }
    sort(ve.begin(), ve.end(), [](const VE& a, const VE& b) { return a.x < b.x; });
    vector<int> ord(pts.size()); iota(ord.begin(), ord.end(), 0);
    sort(ord.begin(), ord.end(), [&](int a, int b) { return pts[a].x < pts[b].x; });
    size_t e = 0;
    for (int k : ord) {
        if (done[k]) continue;
        // x が点より小さい縦の辺を入れる（点は境界上にないので x が等しい辺はこの点の y を覆わない）
        while (e < ve.size() && ve[e].x < pts[k].x) {
            // 半開区間 [y0, y1) の点を反転（境界上でない点の y は y0 と一致しうるが、そのときは横の辺の上ではないので、
            // 頂点の 2 重計上を避けるため半開にする）
            int l = (int)(lower_bound(ys.begin(), ys.end(), ve[e].y0) - ys.begin());
            int r = (int)(lower_bound(ys.begin(), ys.end(), ve[e].y1) - ys.begin());
            add(l, 1); add(r, -1);
            e++;
        }
        int yi = (int)(lower_bound(ys.begin(), ys.end(), pts[k].y) - ys.begin());
        if (sum(yi) & 1) cnt++;
    }
    return cnt;
}

// =====================================================================
//  動作確認
// =====================================================================
// 別の方法: 有理数（__int128 の分数）で交点のパラメータを解く
bool seg_intersect_ref(Pt a, Pt b, Pt c, Pt d) {
    // 点に縮んだ線分: 点が相手の線分の上にあるか（外積 0 かつ内積で範囲内）
    auto pt_on = [](Pt p, Pt c, Pt d) {
        __int128 sx = d.x - c.x, sy = d.y - c.y, px = p.x - c.x, py = p.y - c.y;
        if (sx == 0 && sy == 0) return px == 0 && py == 0;
        __int128 dt = px * sx + py * sy;
        return px * sy - py * sx == 0 && 0 <= dt && dt <= sx * sx + sy * sy;
    };
    if (a == b) return pt_on(a, c, d);
    if (c == d) return pt_on(c, a, b);
    __int128 rx = b.x - a.x, ry = b.y - a.y, sx = d.x - c.x, sy = d.y - c.y;
    __int128 den = rx * sy - ry * sx, qpx = c.x - a.x, qpy = c.y - a.y;
    if (den != 0) {
        __int128 tn = qpx * sy - qpy * sx, un = qpx * ry - qpy * rx;
        if (den < 0) { den = -den; tn = -tn; un = -un; }
        return 0 <= tn && tn <= den && 0 <= un && un <= den;
    }
    if (qpx * ry - qpy * rx != 0) return false;   // 平行で別の直線
    // 同じ直線: 射影の区間が重なるか（点に縮んだ線分も扱う）
    auto key = [&](Pt p) { return (__int128)p.x * rx + (__int128)p.y * ry; };
    __int128 a0 = key(a), a1 = key(b), c0 = key(c), c1 = key(d);
    if (a0 > a1) swap(a0, a1);
    if (c0 > c1) swap(c0, c1);
    return max(a0, c0) <= min(a1, c1);
}
// 別の方法: 角度の和（巻き数）。辺の上は先に除く
int pip_ref(const vector<Pt>& poly, Pt p) {
    const int n = (int)poly.size();
    for (int i = 0; i < n; i++) if (on_segment(poly[i], poly[(i + 1) % n], p)) return 1;
    double ang = 0;
    for (int i = 0; i < n; i++) {
        double ax = poly[i].x - p.x, ay = poly[i].y - p.y, bx = poly[(i + 1) % n].x - p.x, by = poly[(i + 1) % n].y - p.y;
        ang += atan2(ax * by - ay * bx, ax * bx + ay * by);
    }
    return fabs(ang) > M_PI ? 2 : 0;
}
// 星形の単純多角形（中心のまわりに角度順）
vector<Pt> random_star(XorShift64& rng, int n, int R) {
    vector<pair<double, Pt>> v;
    while ((int)v.size() < n) {
        double t = rng.next_int(1000000) * 2 * M_PI / 1000000, r = 1 + rng.next_int(R);
        Pt p{(ll)llround(r * cos(t)), (ll)llround(r * sin(t))};
        bool dup = false; for (auto& q : v) if (q.second == p) dup = true;
        if (!dup && !(p.x == 0 && p.y == 0)) v.push_back({atan2((double)p.y, (double)p.x), p});
    }
    sort(v.begin(), v.end(), [](auto& a, auto& b) { return a.first < b.first; });
    vector<Pt> poly; for (auto& q : v) poly.push_back(q.second);
    return poly;
}
// ランダムな軸平行の多角形: 格子のマスの集まり（4 近傍で連結・穴なし）の外周
vector<Pt> random_rectilinear(XorShift64& rng, int G, int S, int cells) {
    vector<vector<char>> in(G + 2, vector<char>(G + 2, 0));
    int cx = G / 2 + 1, cy = G / 2 + 1; in[cx][cy] = 1; int cnt = 1;
    int tries = 0;
    while (cnt < cells && tries++ < 100000) {
        int x = rng.range(1, G), y = rng.range(1, G);
        if (in[x][y]) continue;
        if (!(in[x - 1][y] || in[x + 1][y] || in[x][y - 1] || in[x][y + 1])) continue;
        in[x][y] = 1;
        // 穴ができたら戻す（外側から塗れないマスがあるか）
        vector<vector<char>> vis(G + 2, vector<char>(G + 2, 0)); vector<pair<int, int>> st{{0, 0}}; vis[0][0] = 1; int outside = 1;
        while (!st.empty()) { auto [a, b] = st.back(); st.pop_back(); const int DA[4] = {1, -1, 0, 0}, DB[4] = {0, 0, 1, -1};
            for (int d = 0; d < 4; d++) { int na = a + DA[d], nb = b + DB[d]; if (na < 0 || nb < 0 || na > G + 1 || nb > G + 1 || vis[na][nb] || in[na][nb]) continue; vis[na][nb] = 1; outside++; st.push_back({na, nb}); } }
        if (outside + cnt + 1 != (G + 2) * (G + 2)) { in[x][y] = 0; continue; }
        // 角だけで接する 2 マス（自己接触）も避ける
        bool bad = false;
        for (int a = 1; a <= G + 1 && !bad; a++) for (int b = 1; b <= G + 1 && !bad; b++) {
            int q = in[a - 1][b - 1] + 2 * in[a][b - 1] + 4 * in[a - 1][b] + 8 * in[a][b];
            if (q == 9 || q == 6) bad = true;
        }
        if (bad) { in[x][y] = 0; continue; }
        cnt++;
    }
    // 外周をたどる: マスの境界の辺を集めて頂点の列にする
    map<pair<int, int>, pair<int, int>> nxt;   // 左回りの有向辺（格子点 → 格子点）
    for (int a = 1; a <= G; a++) for (int b = 1; b <= G; b++) if (in[a][b]) {
        if (!in[a][b - 1]) nxt[{a, b}] = {a + 1, b};          // 下の辺（x 方向へ）
        if (!in[a + 1][b]) nxt[{a + 1, b}] = {a + 1, b + 1};  // 右
        if (!in[a][b + 1]) nxt[{a + 1, b + 1}] = {a, b + 1};  // 上
        if (!in[a - 1][b]) nxt[{a, b + 1}] = {a, b};          // 左
    }
    vector<pair<int, int>> loop; auto start = nxt.begin()->first, cur = start;
    do { loop.push_back(cur); cur = nxt[cur]; } while (cur != start);
    vector<Pt> poly;
    const int L = (int)loop.size();
    for (int i = 0; i < L; i++) {   // 曲がる所だけ頂点にする
        auto p = loop[(i + L - 1) % L], c = loop[i], q = loop[(i + 1) % L];
        if ((c.first - p.first) * (q.second - c.second) - (c.second - p.second) * (q.first - c.first) != 0) poly.push_back({(ll)c.first * S, (ll)c.second * S});
    }
    return poly;
}

int main() {
    XorShift64 rng(7);
    bool ok = true;
    {   // 線分の交差: 小さい座標（退化を多く含む）で有理数の方法と比べる
        int bad = 0;
        for (int t = 0; t < 200000; t++) {
            Pt a{rng.range(-3, 3), rng.range(-3, 3)}, b{rng.range(-3, 3), rng.range(-3, 3)}, c{rng.range(-3, 3), rng.range(-3, 3)}, d{rng.range(-3, 3), rng.range(-3, 3)};
            bad += seg_intersect(a, b, c, d) != seg_intersect_ref(a, b, c, d);
        }
        cerr << "[seg_intersect] 200000 random small segments vs rational solve: mismatches=" << bad << "\n";
        ok &= bad == 0;
    }
    {   // 凸包: 全点が凸包の内か辺の上、凸包は厳密に凸、頂点は入力の点
        int bad = 0;
        for (int t = 0; t < 500; t++) {
            int n = rng.range(1, 60); vector<Pt> p(n);
            for (auto& q : p) q = {rng.range(-20, 20), rng.range(-20, 20)};
            auto h = convex_hull(p);
            if (h.size() >= 3) {
                for (size_t i = 0; i < h.size(); i++) bad += cross(h[i], h[(i + 1) % h.size()], h[(i + 2) % h.size()]) <= 0;
                for (auto& q : p) bad += point_in_polygon(h, q) == 0;
            }
            for (auto& v : h) bad += find(p.begin(), p.end(), v) == p.end();
        }
        cerr << "[convex_hull] 500 random point sets (convex, contains all, vertices from input): violations=" << bad << "\n";
        ok &= bad == 0;
    }
    {   // 点の内外: 星形の多角形で角度の和と比べる
        int bad = 0;
        for (int t = 0; t < 300; t++) {
            auto poly = random_star(rng, rng.range(3, 30), 50);
            for (int k = 0; k < 100; k++) { Pt q{rng.range(-55, 55), rng.range(-55, 55)}; bad += point_in_polygon(poly, q) != pip_ref(poly, q); }
        }
        cerr << "[point_in_polygon] 30000 queries on random star polygons vs winding angle: mismatches=" << bad << "\n";
        ok &= bad == 0;
    }
    {   // 単純多角形の判定: 星形（単純）は true、ランダムな並び（多くは自己交差）は総当たりと比べる
        int bad = 0, simple_cnt = 0;
        for (int t = 0; t < 300; t++) {
            auto poly = random_star(rng, rng.range(3, 20), 40);
            bool s = is_simple_polygon(poly);
            // 星形でも 3 点が一直線などで退化しうるので、総当たり（有理数の交差判定）で答えを作る
            const int n = (int)poly.size(); bool ref = area2(poly) != 0;
            for (int i = 0; i < n && ref; i++) for (int j = i + 2; j < n && ref; j++) {
                if (i == 0 && j == n - 1) continue;
                if (seg_intersect_ref(poly[i], poly[(i + 1) % n], poly[j], poly[(j + 1) % n])) ref = false;
            }
            for (int i = 0; i < n && ref; i++) {   // 隣り合う辺の折り返し
                Pt a = poly[(i + n - 1) % n], b = poly[i], c = poly[(i + 1) % n];
                if (orient(b, a, c) == 0 && ((a.x - b.x) * (c.x - b.x) + (a.y - b.y) * (c.y - b.y)) > 0) ref = false;
            }
            bad += s != ref; simple_cnt += s;
            // 並びを崩した多角形
            for (int i = n - 1; i > 0; i--) swap(poly[i], poly[rng.next_int(i + 1)]);
            s = is_simple_polygon(poly); ref = area2(poly) != 0;
            for (int i = 0; i < n && ref; i++) for (int j = i + 2; j < n && ref; j++) {
                if (i == 0 && j == n - 1) continue;
                if (seg_intersect_ref(poly[i], poly[(i + 1) % n], poly[j], poly[(j + 1) % n])) ref = false;
            }
            for (int i = 0; i < n && ref; i++) {
                Pt a = poly[(i + n - 1) % n], b = poly[i], c = poly[(i + 1) % n];
                if (orient(b, a, c) == 0 && ((a.x - b.x) * (c.x - b.x) + (a.y - b.y) * (c.y - b.y)) > 0) ref = false;
            }
            bad += s != ref;
        }
        cerr << "[is_simple_polygon] 600 polygons vs brute force: mismatches=" << bad << " (simple stars " << simple_cnt << "/300)\n";
        ok &= bad == 0;
    }
    {   // 軸平行な多角形: 検査が ok、内側の点の数が点ごとの判定と一致
        int bad = 0; double t_fast = 0, t_slow = 0;
        RectilinearChecker chk;
        for (int t = 0; t < 40; t++) {
            auto poly = random_rectilinear(rng, 12, 1000, rng.range(1, 60));
            string r = chk.check(poly);
            if (r != "ok") { bad++; cerr << "  checker said " << r << "\n"; }
            vector<Pt> pts(5000);
            for (auto& q : pts) q = {rng.range(0, 14) * 1000 + (rng.next_int(3) == 0 ? 0 : rng.range(0, 999)), rng.range(0, 14) * 1000 + (rng.next_int(3) == 0 ? 0 : rng.range(0, 999))};
            double t0 = timer.ms(); ll fast = count_inside_rectilinear(poly, pts); double t1 = timer.ms();
            ll slow = 0; for (auto& q : pts) slow += point_in_polygon(poly, q) > 0; double t2 = timer.ms();
            t_fast += t1 - t0; t_slow += t2 - t1;
            bad += fast != slow;
        }
        // わざと壊した多角形は検査で弾かれる
        vector<Pt> bow = {{0, 0}, {10, 0}, {10, 10}, {20, 10}, {20, 5}, {0, 5}};   // 自己交差
        vector<Pt> diag = {{0, 0}, {10, 10}, {0, 10}, {0, 5}};
        bool rej = chk.check(bow) == "not simple" && chk.check(diag) == "edge not axis-parallel";
        cerr << "[rectilinear] 40 random polygons x 5000 points: mismatches=" << bad << " rejects_bad_polygons=" << rej
             << " count_fast=" << fixed << setprecision(1) << t_fast << "ms point_by_point=" << t_slow << "ms\n";
        ok &= bad == 0 && rej;
    }
    cerr << "[result] all_checks_passed=" << ok << " time=" << (int)timer.ms() << "ms\n";
    cout << (ok ? "OK" : "NG") << "\n";
}
