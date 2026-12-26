// =====================================================================
//  データ構造テンプレート（局所探索・ビームで毎回書き直しがちな小物）
//  [C++20 / 単一ファイル / 入力不要。そのままコードテストに貼ると自己検査が走る]
//  ---------------------------------------------------------------------
//  部品:
//    IndexSet          : 0..N-1 の集合。追加・削除・判定・ランダムに 1 つ取り出す、がすべて O(1)
//    StampArray<T>     : 世代番号つき配列。全消去が O(1)（BFS の訪問済み・距離配列の使い回し）
//    FixedVector<T,N>  : 容量固定の vector。ヒープを使わない（ビームのノード内の小さな列など）
//    UndoArray<T>      : 書き換えの記録を残す配列。checkpoint() まで O(変更数) で巻き戻す（入れ子可）
//    BitGrid           : 幅 64 以下のグリッドを行ごとの 64bit で持つ。連結成分を 64 マス同時に広げる
//    StampHashMap      : 開番地法のハッシュ表（64bit キー）。全消去 O(1)
//    TopKKeeper        : 「コストの小さい K 個」を流れてくる候補から保持。同じハッシュは良い方だけ残す
//                        候補が K の 10 倍を超えると「全部ためて nth_element」より速い（K=2000 で 候補 10 倍: 0.48 vs 0.56ms、
//                        50 倍: 0.89 vs 3.5ms）。2 倍程度なら素直にためる方が速い。メモリは常に O(K)
//    Zobrist           : (位置, 値) ごとの乱数。XOR で盤面ハッシュを差分更新
//  cerr:
//    [check] 名前 ok=1 … 各部品の自己検査（素朴な実装との比較）
//    [bench] 計測。TopKKeeper と「全部ためて nth_element」の時間比較など
//    [result] all_checks_passed=1 なら全部 OK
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
    explicit XorShift64(uint64_t seed = 88172645463325252ULL) {
        uint64_t z = seed + 0x9E3779B97F4A7C15ULL;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        x = (z ^ (z >> 31)) | 1;
    }
    inline uint64_t next() { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return x; }   // xorshift64 (13, 7, 17)
    inline uint32_t next_int(uint32_t n) { return (uint32_t)(((next() >> 32) * (uint64_t)n) >> 32); }
    inline double next_double() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};

// ------------------------------ IndexSet -----------------------------
//  pos[v] = items 内の位置（無ければ -1）。削除は末尾と入れ替えて pop。
//  用途: 「まだ使っていない頂点」「違反しているマス」など、頻繁に出入りしてランダムに 1 つ選びたい集合。
//  注意: 削除で並び順が変わるので、items() を回しながら erase しない（逆順に回すか、別に集める）
struct IndexSet {
    vector<int> items, pos;
    explicit IndexSet(int n = 0) : pos(n, -1) { items.reserve(n); }
    bool contains(int v) const { return pos[v] >= 0; }
    bool insert(int v) { if (pos[v] >= 0) return false; pos[v] = (int)items.size(); items.push_back(v); return true; }
    bool erase(int v) {
        int p = pos[v]; if (p < 0) return false;
        int last = items.back(); items[p] = last; pos[last] = p; items.pop_back(); pos[v] = -1; return true;
    }
    int size() const { return (int)items.size(); }
    bool empty() const { return items.empty(); }
    int random(XorShift64& r) const { return items[r.next_int((uint32_t)items.size())]; }
    void clear() { for (int v : items) pos[v] = -1; items.clear(); }   // O(要素数)
};

// ----------------------------- StampArray ----------------------------
//  stamp[i] == cur のときだけ val[i] が有効。clear() は cur を 1 進めるだけ。
//  32bit の世代が一周したら（約 43 億回の clear 後）stamp を全部 0 に戻す
template <class T>
struct StampArray {
    vector<T> val; vector<uint32_t> stamp; uint32_t cur = 1; T def;
    explicit StampArray(int n = 0, T def_ = T()) : val(n), stamp(n, 0), def(def_) {}
    void clear() { if (++cur == 0) { fill(stamp.begin(), stamp.end(), 0); cur = 1; } }
    bool has(int i) const { return stamp[i] == cur; }
    T get(int i) const { return stamp[i] == cur ? val[i] : def; }
    void set(int i, const T& v) { stamp[i] = cur; val[i] = v; }
    // 未設定なら def で初期化してから参照を返す（dist[v] = min(...) のような書き方用）
    T& ref(int i) { if (stamp[i] != cur) { stamp[i] = cur; val[i] = def; } return val[i]; }
};

// ----------------------------- FixedVector ---------------------------
template <class T, int N>
struct FixedVector {
    array<T, N> a; int n = 0;
    void push_back(const T& v) { assert(n < N); a[n++] = v; }
    void pop_back() { --n; }
    T& back() { return a[n - 1]; }
    T& operator[](int i) { return a[i]; }
    const T& operator[](int i) const { return a[i]; }
    int size() const { return n; }
    bool empty() const { return n == 0; }
    void clear() { n = 0; }
    void erase_swap(int i) { a[i] = a[--n]; }           // 順序を気にしない O(1) 削除
    T* begin() { return a.data(); } T* end() { return a.data() + n; }
    const T* begin() const { return a.data(); } const T* end() const { return a.data() + n; }
};

// ------------------------------ UndoArray ----------------------------
//  set() のたびに (添字, 元の値) を記録する。checkpoint() で印をつけ、rollback() でその印まで戻す。
//  commit() は直近の印を外す（変更を確定し、記録は外側の印に引き継ぐ）。
//  焼きなまし: checkpoint → 手を適用 → 却下なら rollback / 採用なら commit。
//  ビーム（差分更新）: 子へ進む前に checkpoint、戻るときに rollback。
//  1 つの手が多くのマスを書き換えるが、どのマスかを手の側で覚えたくないときに便利。
template <class T>
struct UndoArray {
    vector<T> a; vector<pair<int, T>> log; vector<int> marks;
    explicit UndoArray(int n = 0, T init = T()) : a(n, init) {}
    const T& operator[](int i) const { return a[i]; }
    void set(int i, const T& v) { if (!marks.empty()) log.emplace_back(i, a[i]); a[i] = v; }
    void add(int i, const T& d) { set(i, a[i] + d); }
    void checkpoint() { marks.push_back((int)log.size()); }
    void rollback() {
        int m = marks.back(); marks.pop_back();
        while ((int)log.size() > m) { a[log.back().first] = log.back().second; log.pop_back(); }
    }
    void commit() { marks.pop_back(); if (marks.empty()) log.clear(); }
    int pending() const { return (int)log.size() - (marks.empty() ? 0 : marks.back()); }
};

// ------------------------------- BitGrid -----------------------------
//  H 行 × W 列（W ≤ 64）。row[i] の bit j がマス (i, j)。
//  flood(): シードから 4 近傍で広げる。1 回の反復で全行を「左右・上下に 1 マス」広げるので
//           O(H × 反復回数)。反復回数は連結成分の「縦横の曲がりくねり」で決まり、通常は直径程度。
//  用途: 連結性の判定、「この壁を置いたら分断されるか」の高速チェック、到達可能マスの数え上げ
struct BitGrid {
    int H, W; uint64_t full; vector<uint64_t> row;
    BitGrid(int h, int w) : H(h), W(w), full(w == 64 ? ~0ULL : ((1ULL << w) - 1)), row(h, 0) {}
    void set(int i, int j, bool v = true) { if (v) row[i] |= 1ULL << j; else row[i] &= ~(1ULL << j); }
    bool get(int i, int j) const { return row[i] >> j & 1; }
    int count() const { int c = 0; for (auto r : row) c += __builtin_popcountll(r); return c; }
    // passable の中で、seed から 4 近傍で到達できるマス全体を返す
    static BitGrid flood(const BitGrid& passable, int si, int sj) {
        BitGrid cur(passable.H, passable.W);
        if (!passable.get(si, sj)) return cur;
        cur.set(si, sj);
        const int H = passable.H;
        bool changed = true;
        while (changed) {
            changed = false;
            for (int i = 0; i < H; i++) {   // 上から下へ（下方向への伝播はこの 1 パスで何行でも進む）
                uint64_t r = cur.row[i];
                uint64_t g = r | (r << 1) | (r >> 1);
                if (i > 0) g |= cur.row[i - 1];
                if (i + 1 < H) g |= cur.row[i + 1];
                g &= passable.row[i];
                // 行の中は左右に何マスでも広がるまで繰り返す
                while (true) { uint64_t h2 = (g | (g << 1) | (g >> 1)) & passable.row[i]; if (h2 == g) break; g = h2; }
                if (g != r) { cur.row[i] = g; changed = true; }
            }
            for (int i = H - 1; i >= 0; i--) {   // 下から上へ
                uint64_t r = cur.row[i], g = r;
                if (i + 1 < H) g |= cur.row[i + 1];
                g &= passable.row[i];
                while (true) { uint64_t h2 = (g | (g << 1) | (g >> 1)) & passable.row[i]; if (h2 == g) break; g = h2; }
                if (g != r) { cur.row[i] = g; changed = true; }
            }
        }
        return cur;
    }
};

// ----------------------------- StampHashMap --------------------------
//  開番地法（線形探索）。容量は 2 冪、要素数は容量の半分以下に保つこと（超えたら assert）。
//  キーは事前にハッシュ済みの 64bit（Zobrist など）を想定し、上位ビットで位置を決める。
//  clear() は世代を進めるだけなので O(1)。ビームの各ターンの重複除去に使い回せる
template <class V>
struct StampHashMap {
    int lg, mask, used = 0; vector<uint64_t> key; vector<V> val; vector<uint32_t> stamp; uint32_t cur = 1;
    explicit StampHashMap(int lg_ = 16) : lg(lg_), mask((1 << lg_) - 1), key(1 << lg_), val(1 << lg_), stamp(1 << lg_, 0) {}
    void clear() { used = 0; if (++cur == 0) { fill(stamp.begin(), stamp.end(), 0); cur = 1; } }
    inline int slot(uint64_t k) const { return (int)((k * 0x9E3779B97F4A7C15ULL) >> (64 - lg)); }
    // キーの値への参照。無ければ作る（inserted に新規かどうか）
    V& get_or_insert(uint64_t k, bool& inserted) {
        int p = slot(k);
        while (stamp[p] == cur) { if (key[p] == k) { inserted = false; return val[p]; } p = (p + 1) & mask; }
        assert(++used * 2 <= (mask + 1));
        stamp[p] = cur; key[p] = k; val[p] = V(); inserted = true; return val[p];
    }
    V* find(uint64_t k) {
        int p = slot(k);
        while (stamp[p] == cur) { if (key[p] == k) return &val[p]; p = (p + 1) & mask; }
        return nullptr;
    }
};

// ------------------------------ TopKKeeper ---------------------------
//  コスト（小さいほど良い）の小さい K 個を保つ。各要素は (cost, hash, payload)。
//  ・同じ hash の候補がすでにあれば、良い方だけを残す（その場で置き換え）
//  ・満杯なら、最悪の要素より良い候補だけが最悪の位置に入る。最悪の位置は最大値のセグメント木で O(log K)
//  ハッシュ表は hash → 位置。位置の要素が追い出されて別物になっていたら無効とみなす（遅延削除）。
//  全候補を配列にためて nth_element する方式との違い: メモリが O(K)、最悪より悪い候補は O(1) で捨てる。
//  候補が K の 10 倍以上出る問題（1 ノードから多数の手が出るビーム）で効く
template <class P>
struct TopKKeeper {
    int K, sz = 0, base = 1;
    vector<double> cost; vector<uint64_t> hsh; vector<P> pay;
    vector<int> seg;   // 葉 = 位置。値 = コスト最大の位置
    StampHashMap<int> where;
    explicit TopKKeeper(int k) : K(k), cost(k), hsh(k), pay(k), where(32 - __builtin_clz((unsigned)max(4, 4 * k))) {
        while (base < K) base <<= 1;
        seg.assign(2 * base, -1);
    }
    void clear() { sz = 0; where.clear(); fill(seg.begin(), seg.end(), -1); }
    double worst() const { return seg[1] < 0 ? 1e300 : cost[seg[1]]; }
    bool full() const { return sz == K; }
    // 受理されれば true
    bool push(double c, uint64_t h, const P& p) {
        if (sz == K && c >= cost[seg[1]]) return false;   // 最悪より良くない候補は即座に捨てる
        if ((where.used + 1) * 2 > where.mask + 1) rebuild();   // 追い出された古いハッシュがたまったら作り直す
        bool ins; int& w = where.get_or_insert(h, ins);
        if (!ins && w < sz && hsh[w] == h) {             // 同じ盤面がすでにある
            if (c >= cost[w]) return false;
            cost[w] = c; pay[w] = p; update(w); return true;
        }
        int pos;
        if (sz < K) pos = sz++;
        else pos = seg[1];                                 // 最悪を追い出す（古いハッシュの対応は遅延で無効になる）
        cost[pos] = c; hsh[pos] = h; pay[pos] = p; w = pos; update(pos);
        return true;
    }
private:
    void rebuild() { where.clear(); bool ins; for (int i = 0; i < sz; i++) where.get_or_insert(hsh[i], ins) = i; }
    void update(int pos) {
        int i = pos + base; seg[i] = pos;
        for (i >>= 1; i; i >>= 1) {
            int a = seg[2 * i], b = seg[2 * i + 1];
            seg[i] = a < 0 ? b : b < 0 ? a : (cost[a] >= cost[b] ? a : b);
        }
    }
};

// ------------------------------- Zobrist -----------------------------
struct Zobrist {
    int V; vector<uint64_t> t;
    Zobrist(int positions, int values, uint64_t seed = 12345) : V(values), t((size_t)positions * values) {
        XorShift64 r(seed); for (auto& x : t) x = r.next();
    }
    uint64_t operator()(int pos, int val) const { return t[(size_t)pos * V + val]; }
};

// =====================================================================
//  自己検査とベンチマーク
// =====================================================================
int main() {
    Timer timer;
    XorShift64 rng(2026);
    bool all_ok = true;
    auto report = [&](const char* name, bool ok, const string& extra = "") {
        all_ok &= ok; cerr << "[check] " << left << setw(14) << name << " ok=" << ok << (extra.empty() ? "" : "  " + extra) << "\n";
    };

    // ---- IndexSet: std::set と 20 万回の操作で比較 ----
    {
        const int N = 1000; IndexSet s(N); set<int> ref; bool ok = true; long long pick_sum = 0;
        for (int it = 0; it < 200000; it++) {
            int v = rng.next_int(N), op = rng.next_int(3);
            if (op == 0) ok &= s.insert(v) == ref.insert(v).second;
            else if (op == 1) ok &= s.erase(v) == (ref.erase(v) == 1);
            else { ok &= s.contains(v) == (ref.count(v) == 1); if (!s.empty()) { int x = s.random(rng); ok &= ref.count(x) == 1; pick_sum += x; } }
            ok &= s.size() == (int)ref.size();
        }
        report("IndexSet", ok, "size=" + to_string(s.size()));
    }
    // ---- StampArray: clear を挟みながら map と比較。世代の一周も確かめる ----
    {
        StampArray<int> a(500, -1); bool ok = true;
        for (int round = 0; round < 2000; round++) {
            a.clear(); map<int, int> ref;
            for (int k = 0; k < 50; k++) { int i = rng.next_int(500), v = rng.next_int(1000); a.set(i, v); ref[i] = v; }
            for (int i = 0; i < 500; i++) ok &= a.get(i) == (ref.count(i) ? ref[i] : -1);
            a.ref(7) += 1; ok &= a.get(7) == (ref.count(7) ? ref[7] + 1 : 0);
        }
        a.cur = UINT32_MAX; a.set(3, 42); a.clear(); ok &= a.get(3) == -1 && a.cur == 1;   // 一周
        report("StampArray", ok);
    }
    // ---- FixedVector ----
    {
        FixedVector<int, 64> f; vector<int> ref; bool ok = true;
        for (int it = 0; it < 100000; it++) {
            int op = rng.next_int(3);
            if (op == 0 && f.size() < 64) { int v = rng.next_int(100); f.push_back(v); ref.push_back(v); }
            else if (op == 1 && !f.empty()) { int i = rng.next_int(f.size()); f.erase_swap(i); ref[i] = ref.back(); ref.pop_back(); }
            else if (!f.empty()) { f.pop_back(); ref.pop_back(); }
            ok &= f.size() == (int)ref.size() && equal(f.begin(), f.end(), ref.begin());
        }
        report("FixedVector", ok);
    }
    // ---- UndoArray: 入れ子の checkpoint / rollback / commit をコピー保存と比較 ----
    {
        const int N = 300; UndoArray<int> u(N, 0); vector<int> ref(N, 0); vector<vector<int>> saved; bool ok = true;
        for (int it = 0; it < 30000; it++) {
            int op = rng.next_int(10);
            if (op < 6) { int i = rng.next_int(N), v = rng.next_int(100); u.set(i, v); ref[i] = v; }
            else if (op == 6 && saved.size() < 5) { u.checkpoint(); saved.push_back(ref); }
            else if (op == 7 && !saved.empty()) { u.rollback(); ref = saved.back(); saved.pop_back(); }
            else if (op == 8 && !saved.empty()) { u.commit(); saved.pop_back(); }
            if (it % 97 == 0) for (int i = 0; i < N; i++) ok &= u[i] == ref[i];
        }
        while (!saved.empty()) { u.rollback(); ref = saved.back(); saved.pop_back(); }
        for (int i = 0; i < N; i++) ok &= u[i] == ref[i];
        report("UndoArray", ok, "log_left=" + to_string(u.log.size()));
    }
    // ---- BitGrid: BFS と比較（迷路っぽいランダム盤面、W = 64 と W = 37） ----
    {
        bool ok = true; double t_bit = 0, t_bfs = 0; int trials = 0;
        for (int W : {64, 37}) for (int rep = 0; rep < 200; rep++) {
            const int H = 50; BitGrid g(H, W);
            double p = 0.35 + 0.3 * rng.next_double();
            for (int i = 0; i < H; i++) for (int j = 0; j < W; j++) if (rng.next_double() > p) g.set(i, j);
            int si = rng.next_int(H), sj = rng.next_int(W); g.set(si, sj);
            Timer t1; BitGrid f = BitGrid::flood(g, si, sj); t_bit += t1.ms();
            Timer t2; vector<char> vis(H * W, 0); vector<int> q{si * W + sj}; vis[si * W + sj] = 1;
            for (size_t k = 0; k < q.size(); k++) {
                int i = q[k] / W, j = q[k] % W; const int di[4] = {-1, 1, 0, 0}, dj[4] = {0, 0, -1, 1};
                for (int d = 0; d < 4; d++) { int ni = i + di[d], nj = j + dj[d]; if (ni < 0 || ni >= H || nj < 0 || nj >= W || vis[ni * W + nj] || !g.get(ni, nj)) continue; vis[ni * W + nj] = 1; q.push_back(ni * W + nj); }
            }
            t_bfs += t2.ms(); trials++;
            for (int i = 0; i < H; i++) for (int j = 0; j < W; j++) ok &= f.get(i, j) == (bool)vis[i * W + j];
        }
        ostringstream os; os << fixed << setprecision(4) << "flood " << t_bit / trials << "ms vs BFS " << t_bfs / trials << "ms per call";
        report("BitGrid", ok, os.str());
    }
    // ---- StampHashMap: unordered_map と比較（clear を挟む） ----
    {
        StampHashMap<int> h(12); bool ok = true;
        for (int round = 0; round < 300; round++) {
            h.clear(); unordered_map<uint64_t, int> ref;
            for (int k = 0; k < 1500; k++) {
                uint64_t key = rng.next() % 3000;   // わざと重複させる
                bool ins; int& v = h.get_or_insert(key, ins); ok &= ins == (ref.count(key) == 0);
                v += 1; ref[key] += 1;
            }
            for (auto& [k, v] : ref) { int* p = h.find(k); ok &= p && *p == v; }
            ok &= h.find(999999) == nullptr;
        }
        report("StampHashMap", ok);
    }
    // ---- TopKKeeper: 「同じハッシュは最良だけ → 上位 K」を素朴に計算した結果と一致するか ----
    {
        bool ok = true;
        for (int rep = 0; rep < 300; rep++) {
            int K = 1 + rng.next_int(50), M = 1 + rng.next_int(2000), HS = 1 + rng.next_int(3000);
            TopKKeeper<int> tk(K); map<uint64_t, double> best;
            for (int m = 0; m < M; m++) {
                double c = rng.next_int(100000) + rng.next_double(); uint64_t hh = rng.next_int(HS);
                tk.push(c, hh, m);
                if (!best.count(hh) || c < best[hh]) best[hh] = c;
            }
            vector<double> all; for (auto& [k, v] : best) all.push_back(v);
            sort(all.begin(), all.end()); all.resize(min<size_t>(K, all.size()));
            vector<double> got(tk.cost.begin(), tk.cost.begin() + tk.sz); sort(got.begin(), got.end());
            ok &= got == all;
            set<uint64_t> hs(tk.hsh.begin(), tk.hsh.begin() + tk.sz); ok &= (int)hs.size() == tk.sz;   // 重複なし
        }
        report("TopKKeeper", ok, "(dedupe + top-K, 300 random cases vs brute force)");
    }
    // ---- [bench] TopKKeeper vs 全部ためて（ハッシュ表で重複除去）nth_element。K = 2000、候補 = K × 倍率 ----
    {
        for (int mult : {2, 10, 50}) {
            const int K = 2000, M = K * mult, REP = 20;
            vector<pair<double, uint64_t>> cand(M);
            double t_keep = 0, t_nth = 0; double chk1 = 0, chk2 = 0;
            StampHashMap<int> dd(32 - __builtin_clz((unsigned)(4 * M)));
            for (int rep = 0; rep < REP; rep++) {
                for (auto& [c, h] : cand) { c = rng.next_double(); h = rng.next(); }
                Timer a; TopKKeeper<int> tk(K); for (int m = 0; m < M; m++) tk.push(cand[m].first, cand[m].second, m); t_keep += a.ms();
                for (int i = 0; i < tk.sz; i++) chk1 += tk.cost[i];
                Timer b; vector<pair<double, uint64_t>> buf; buf.reserve(M); dd.clear();
                for (auto& x : cand) {   // 重複除去はハッシュ表で（同じハッシュは良い方を残す）
                    bool ins; int& w = dd.get_or_insert(x.second, ins);
                    if (ins) { w = (int)buf.size(); buf.push_back(x); } else if (x.first < buf[w].first) buf[w] = x;
                }
                nth_element(buf.begin(), buf.begin() + min<int>(K, buf.size()) - 1, buf.end());
                t_nth += b.ms();
                for (int i = 0; i < min<int>(K, buf.size()); i++) chk2 += buf[i].first;
            }
            cerr << "[bench] TopKKeeper K=" << K << " candidates=" << M << ": keeper " << fixed << setprecision(3) << t_keep / REP
                 << "ms vs collect(hash dedupe)+nth_element " << t_nth / REP << "ms  same_sum=" << (fabs(chk1 - chk2) < 1e-6) << "\n";
            all_ok &= fabs(chk1 - chk2) < 1e-6;
        }
    }
    // ---- Zobrist: 差分更新と作り直しが一致 ----
    {
        const int P = 100, V = 8; Zobrist z(P, V); vector<int> board(P, 0); uint64_t h = 0; bool ok = true;
        for (int p = 0; p < P; p++) h ^= z(p, 0);
        for (int it = 0; it < 10000; it++) {
            int p = rng.next_int(P), v = rng.next_int(V); h ^= z(p, board[p]) ^ z(p, v); board[p] = v;
            if (it % 500 == 0) { uint64_t g = 0; for (int q = 0; q < P; q++) g ^= z(q, board[q]); ok &= g == h; }
        }
        report("Zobrist", ok);
    }
    cerr << "[result] all_checks_passed=" << all_ok << " time=" << fixed << setprecision(0) << timer.ms() << "ms\n";
}
