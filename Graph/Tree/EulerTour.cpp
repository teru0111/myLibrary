/*
================================================================
 オイラーツアー (Euler Tour)
   木を DFS の訪問順で数列に変換する。
   → 「部分木」が数列の「区間」になるので BIT / セグ木 が使える。
   build: O(N log N) (LCA 用 Sparse Table 込み), lca: O(1)
   非再帰 DFS なので N = 2*10^5 のパスグラフでもスタックは溢れない。
================================================================
【作り方】(頂点は 0-indexed)
    EulerTour et(N);
    for (各辺) et.add_edge(u, v);       // 重み付きなら et.add_edge(u, v, w);
    et.build(root);                     // 省略時 root = 0

【持っている情報】
    et.in[v], et.out[v] : 行きがけ順の番号。v の部分木 = 数列上の区間 [in[v], out[v])
    et.order[i]         : in[v] == i となる頂点 v. 数列上の位置から頂点への対応. in[v] と対応しないこともある。
    et.par[v]           : 親 (根は -1)
    et.dep[v]           : 深さ (根からの辺の本数)
    et.wdep[v]          : 根からの重み付き距離 (build 時点の重み)
    et.tour             : 戻りも含めた訪問頂点列 (長さ 2N-1)。LCA に使う
    et.first[v]         : tour で v が最初に出てくる位置

【関数】
    et.lca(u, v)          : 最小共通祖先 O(1)
    et.dist(u, v)         : u-v 間の辺の本数
    et.wdist(u, v)        : u-v 間の重み付き距離 (重みが変化しない場合)
    et.is_ancestor(u, v)  : u が v の祖先か (u == v も true)
    et.size(v)            : v の部分木の頂点数

  ※ 以下の例の BIT は ACL の fenwick_tree<ll> を想定
     (add(p, x), sum(l, r) = [l, r) の和)。自作 BIT でも同じ。

【使い方1】部分木クエリ: 頂点の値を一点更新 + 部分木の和
    fenwick_tree<ll> bit(N);
    for (int v = 0; v < N; v++) bit.add(et.in[v], a[v]);   // 頂点 v の値は数列の in[v] 番目に置く
    頂点 v に x 加算  : bit.add(et.in[v], x);
    v の部分木の和    : bit.sum(et.in[v], et.out[v]);
    (セグ木に載せれば部分木の max / min も取れる。初期化は seg[et.in[v]] = a[v] または a[et.order[i]])
    [一点更新, 部分木の和] https://atcoder.jp/contests/abc479/tasks/abc479_e
    [区間更新(最後に伝搬), 部分木の和] https://atcoder.jp/contests/abc406/tasks/abc406_f
    
【使い方2】パスクエリ: 頂点の値を一点更新 + パスの和
    考え方: 頂点 v の値は「v の部分木に含まれる全頂点の (根→その頂点) の和」に効く
           → 部分木の区間に加算して、一点取得すれば 根→u の和 になる。
    fenwick_tree<ll> bit(N + 1);
    auto add_vertex = [&](int v, ll x) { bit.add(et.in[v], x); bit.add(et.out[v], -x); };
    auto f = [&](int u) { return bit.sum(0, et.in[u] + 1); };   // 根→u のパス上の値の和
    for (int v = 0; v < N; v++) add_vertex(v, a[v]);
    頂点 v に x 加算  : add_vertex(v, x); a[v] += x;
    u-v パスの和      : int l = et.lca(u, v); f(u) + f(v) - 2 * f(l) + a[l];

【使い方3】辺の重みを更新 + 2頂点間の距離 (例: ABC294 G)
    辺 (par[c], c) の重みは子 c の値として持たせる → 使い方2 と同じ形になる (lca 自身は足さない)。
    // 入力: 辺 i = (U[i], V[i], W[i]) を add_edge して build 済みとする
    auto child = [&](int i) { return et.par[U[i]] == V[i] ? U[i] : V[i]; };
    for (int i = 0; i < N - 1; i++) add_vertex(child(i), W[i]);
    辺 i の重みを w に : add_vertex(child(i), w - W[i]); W[i] = w;
    u-v の距離         : f(u) + f(v) - 2 * f(et.lca(u, v));

【使い方4】部分木内で深さ D の頂点の数 (例: ABC202 E)
    vector<vector<int>> byDep(N);
    for (int i = 0; i < N; i++) byDep[et.dep[et.order[i]]].push_back(i);   // in の値を深さ別に (自動でソート済み)
    答え: auto& w = byDep[D];
          lower_bound(w.begin(), w.end(), et.out[v]) - lower_bound(w.begin(), w.end(), et.in[v]);

【注意】
    ・連結な木を想定 (根から届かない頂点は in = -1 のまま)。
    ・wdep / wdist は build 時点の重み。重みが変わるなら使い方3 を使う。
================================================================
*/
struct EulerTour {
    int n, root = 0;
    vector<vector<pair<int, ll>>> g;
    vector<int> in, out, order;   // 部分木 v = 数列上の区間 [in[v], out[v])
    vector<int> par, dep;         // 親 (根は -1), 深さ (辺の本数)
    vector<ll> wdep;              // 根からの重み付き距離
    vector<int> tour, first;      // 戻りも含めた訪問頂点列 (長さ 2N-1), tour 上で v が最初に出る位置
    vector<int> lg;
    vector<vector<int>> st;       // tour 上で深さ最小の頂点を返す Sparse Table (LCA 用)

    EulerTour(int n = 0) : n(n), g(n) {}

    void add_edge(int u, int v, ll w = 1) {
        g[u].emplace_back(v, w);
        g[v].emplace_back(u, w);
    }

    void build(int r = 0) {
        root = r;
        in.assign(n, -1); out.assign(n, -1); par.assign(n, -1);
        dep.assign(n, 0); wdep.assign(n, 0); first.assign(n, -1);
        order.clear(); tour.clear();
        order.reserve(n); tour.reserve(2 * n);
        vector<int> it(n, 0), stk;
        stk.reserve(n);
        auto visit = [&](int v) {             // 頂点 v に入る
            in[v] = order.size(); order.push_back(v);
            first[v] = tour.size(); tour.push_back(v);
            stk.push_back(v);
        };
        visit(r);
        while (!stk.empty()) {
            int v = stk.back();
            if (it[v] < (int)g[v].size()) {
                auto [to, w] = g[v][it[v]++];
                if (in[to] != -1) continue;   // 親 (訪問済み) は飛ばす
                par[to] = v; dep[to] = dep[v] + 1; wdep[to] = wdep[v] + w;
                visit(to);
            } else {                          // 頂点 v から出る
                out[v] = order.size();
                stk.pop_back();
                if (!stk.empty()) tour.push_back(stk.back());   // 親に戻ったことも記録
            }
        }
        // LCA 用 Sparse Table: tour[first[u] .. first[v]] で最も浅い頂点が lca
        int m = tour.size();
        lg.assign(m + 1, 0);
        for (int i = 2; i <= m; i++) lg[i] = lg[i >> 1] + 1;
        st.assign(lg[m] + 1, vector<int>(m));
        st[0] = tour;
        for (int k = 1; k <= lg[m]; k++)
            for (int i = 0; i + (1 << k) <= m; i++)
                st[k][i] = shallower(st[k - 1][i], st[k - 1][i + (1 << (k - 1))]);
    }

    int shallower(int a, int b) const { return dep[a] < dep[b] ? a : b; }

    int lca(int u, int v) const {
        int l = first[u], r = first[v];
        if (l > r) swap(l, r);
        r++;
        int k = lg[r - l];
        return shallower(st[k][l], st[k][r - (1 << k)]);
    }
    int dist(int u, int v) const { return dep[u] + dep[v] - 2 * dep[lca(u, v)]; }
    ll wdist(int u, int v) const { return wdep[u] + wdep[v] - 2 * wdep[lca(u, v)]; }
    bool is_ancestor(int u, int v) const { return in[u] <= in[v] && out[v] <= out[u]; }
    int size(int v) const { return out[v] - in[v]; }
};
