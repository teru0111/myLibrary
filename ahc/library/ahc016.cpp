// =====================================================================
//  AHC016 "Graphorean"  [C++20 / 単一ファイル]
//  ④ グラフテンプレート（ビットセットグラフ・不変量・正準形）+ ⑤ 対話ラッパーを適用
//  ---------------------------------------------------------------------
//  ε = 0 : N=4/5/6 の非同型グラフを列挙して割り当て、受信グラフの正準形で引く（誤答 0）
//  ε > 0 : 次数列（頂点の次数をソートした列）で識別する
//          グラフ族 A: 辞書順の先頭 e 本を張る閾値グラフ（次数が大きく散らばる）
//          グラフ族 B: k 頂点クリーク + 孤立点、およびその補グラフ（次数が 2 値）
//          グラフ族 C（ほぼ常にこれが選ばれる）: 閾値グラフ・別順の閾値グラフ・クリーク・ランダム密度を
//            候補プールにし、ノイズ後の次数列が互いに最も離れる M 個を最遠点の貪欲法で選び、
//            Σ exp(-距離/8) を下げる交換の山登りで仕上げる
//          各グラフにノイズを流すシミュレーションで「ノイズ後の次数列」の平均・分散を作り、
//          受信した次数列のガウス対数尤度が最大のグラフを答える
//  N と族: 候補ごとにシミュレーションで誤答率 p を測り、期待スコア (1-0.1p)^100 / N 最大を選ぶ
//          （E ~ Binomial(100, p) のとき E[0.9^E] = (1-0.1p)^100）
//  モード: 入力が空 → 内部生成した (M, ε) と模擬ジャッジで動く（seed=引数）
//          入力あり → 本番の対話（各出力後に flush）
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
#ifdef TUNE
inline double P(const char* k, double d) { const char* v = getenv(k); return v ? atof(v) : d; }
#else
inline double P(const char*, double d) { return d; }
#endif

// =====================================================================
//  ビットセットグラフ（N ≤ 128）。隣接行を 2 語で持ち、次数は popcount
// =====================================================================
constexpr int MAXN = 100;
struct BitGraph {
    int n = 0;
    array<array<uint64_t, 2>, MAXN> row{};
    void clear(int n_) { n = n_; for (int i = 0; i < n; i++) row[i] = {0, 0}; }
    inline void toggle(int i, int j) { row[i][j >> 6] ^= 1ull << (j & 63); row[j][i >> 6] ^= 1ull << (i & 63); }
    inline bool has(int i, int j) const { return row[i][j >> 6] >> (j & 63) & 1; }
    inline int deg(int i) const { return __builtin_popcountll(row[i][0]) + __builtin_popcountll(row[i][1]); }
    string to_string() const {
        string s; s.reserve(n * (n - 1) / 2);
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) s += has(i, j) ? '1' : '0';
        return s;
    }
    void from_string(int n_, const string& s) {
        clear(n_); int p = 0;
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) if (s[p++] == '1') toggle(i, j);
    }
};
// ペア番号 p → (i, j)（辞書順）
vector<pair<uint8_t, uint8_t>> pair_table(int n) {
    vector<pair<uint8_t, uint8_t>> t;
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) t.push_back({(uint8_t)i, (uint8_t)j});
    return t;
}
// 各辺を確率 ε で反転（幾何分布で次の反転位置へ飛ぶので O(反転数)）
void add_noise(BitGraph& g, const vector<pair<uint8_t, uint8_t>>& pt, double eps, XorShift64& rng) {
    if (eps <= 0) return;
    const double inv = 1.0 / log(1.0 - eps);
    long long P_ = (long long)pt.size();
    for (long long p = (long long)(log(max(1e-300, rng.next_double())) * inv); p < P_;
         p += 1 + (long long)(log(max(1e-300, rng.next_double())) * inv))
        g.toggle(pt[p].first, pt[p].second);
}
// 次数列（昇順）
void degree_seq(const BitGraph& g, vector<int>& out) {
    out.resize(g.n);
    for (int i = 0; i < g.n; i++) out[i] = g.deg(i);
    sort(out.begin(), out.end());
}

// =====================================================================
//  ε = 0 用: 小さな N の正準形（全順列の中で辺ビット列が最小のもの）
// =====================================================================
struct SmallCanon {
    int n; vector<vector<int>> perms; vector<array<int, 2>> pr;
    explicit SmallCanon(int n_) : n(n_) {
        vector<int> p(n); iota(p.begin(), p.end(), 0);
        do perms.push_back(p); while (next_permutation(p.begin(), p.end()));
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) pr.push_back({i, j});
    }
    uint32_t canon(uint32_t mask) const {
        int adj[8][8] = {};
        for (size_t k = 0; k < pr.size(); k++) if (mask >> k & 1) adj[pr[k][0]][pr[k][1]] = adj[pr[k][1]][pr[k][0]] = 1;
        uint32_t best = UINT32_MAX;
        for (auto& p : perms) {
            uint32_t m = 0;
            for (size_t k = 0; k < pr.size(); k++) if (adj[p[pr[k][0]]][p[pr[k][1]]]) m |= 1u << k;
            best = min(best, m);
        }
        return best;
    }
};

// =====================================================================
//  符号（M 個のグラフ）と復号器
// =====================================================================
struct Code {
    int n = 0, fam = 0;               // fam 0: 閾値グラフ, 1: クリーク+補グラフ, 2: ε=0 の正準形
    vector<BitGraph> g;
    vector<vector<double>> mu, ivar;  // ノイズ後の次数列の平均と 1/分散
    vector<double> logvar_sum;
    // ε=0 用
    unique_ptr<SmallCanon> sc; unordered_map<uint32_t, int> canon_id;
};
int M; double EPS;

// グラフ族を作る
void build_family(Code& c, int n, int fam) {
    c.n = n; c.fam = fam; c.g.assign(M, BitGraph{});
    int Pn = n * (n - 1) / 2;
    auto pt = pair_table(n);
    if (fam == 0) {
        for (int k = 0; k < M; k++) {
            long long e = llround((double)k * Pn / (M - 1));
            c.g[k].clear(n);
            for (long long p = 0; p < e; p++) c.g[k].toggle(pt[p].first, pt[p].second);
        }
    } else {
        // 候補: k 頂点クリーク（k=0..n）とその補グラフ。辺数で並べて等間隔に M 個選ぶ
        vector<pair<long long, int>> cand;   // (辺数, k*2+補グラフか)
        for (int k = 0; k <= n; k++) {
            long long e = (long long)k * (k - 1) / 2;
            cand.push_back({e, k * 2});
            cand.push_back({Pn - e, k * 2 + 1});
        }
        sort(cand.begin(), cand.end());
        cand.erase(unique(cand.begin(), cand.end(), [](auto& a, auto& b) { return a.first == b.first; }), cand.end());
        for (int k = 0; k < M; k++) {
            int idx = (int)llround((double)k * (cand.size() - 1) / (M - 1));
            int kk = cand[idx].second / 2; bool comp = cand[idx].second & 1;
            c.g[k].clear(n);
            for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {
                bool in = i < kk && j < kk;
                if (in != comp) c.g[k].toggle(i, j);
            }
        }
    }
}
// グラフ族 3: 候補プールから「ノイズ後の次数列」が互いに最も離れる M 個を最遠点の貪欲法で選ぶ
//   距離 d(a,b) = Σ_i (μa_i − μb_i)^2 / (va_i + vb_i)
void build_pool_family(Code& c, int n, XorShift64& rng, int S) {
    int Pn = n * (n - 1) / 2;
    auto pt = pair_table(n);
    vector<BitGraph> pool;
    auto add_prefix = [&](const vector<int>& order, int steps) {   // order の先頭 e 本
        for (int k = 0; k <= steps; k++) {
            long long e = llround((double)k * Pn / steps);
            BitGraph g; g.clear(n);
            for (long long q = 0; q < e; q++) g.toggle(pt[order[q]].first, pt[order[q]].second);
            pool.push_back(g);
        }
    };
    int steps = min(Pn, 160);
    vector<int> lex(Pn); iota(lex.begin(), lex.end(), 0);
    add_prefix(lex, steps);                                            // 閾値グラフ
    vector<int> diag = lex;                                            // i+j の小さい順（別の次数分布）
    stable_sort(diag.begin(), diag.end(), [&](int a, int b) { return pt[a].first + pt[a].second < pt[b].first + pt[b].second; });
    add_prefix(diag, steps / 2);
    for (int k = 0; k <= n; k++) for (int comp = 0; comp < 2; comp++) {   // クリーク + 補グラフ
        BitGraph g; g.clear(n);
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) if ((i < k && j < k) != (bool)comp) g.toggle(i, j);
        pool.push_back(g);
    }
    for (int k = 1; k < 40; k++) {                                     // ランダム密度
        BitGraph g; g.clear(n); double pr = k / 40.0;
        for (int q = 0; q < Pn; q++) if (rng.next_double() < pr) g.toggle(pt[q].first, pt[q].second);
        pool.push_back(g);
    }
    // 各候補のノイズ後の次数列の平均・分散
    int Z = (int)pool.size();
    vector<vector<float>> mu(Z, vector<float>(n)), va(Z, vector<float>(n));
    vector<int> ds; BitGraph h;
    for (int z = 0; z < Z; z++) {
        vector<double> s1(n, 0), s2(n, 0);
        for (int t = 0; t < S; t++) {
            h = pool[z]; add_noise(h, pt, EPS, rng); degree_seq(h, ds);
            for (int i = 0; i < n; i++) { s1[i] += ds[i]; s2[i] += (double)ds[i] * ds[i]; }
        }
        for (int i = 0; i < n; i++) { mu[z][i] = (float)(s1[i] / S); va[z][i] = (float)max(0.25, s2[i] / S - (s1[i] / S) * (s1[i] / S)); }
    }
    auto dist = [&](int a, int b) { double d = 0; for (int i = 0; i < n; i++) { double x = mu[a][i] - mu[b][i]; d += x * x / (va[a][i] + va[b][i]); } return d; };
    vector<double> mind(Z, 1e300);
    vector<int> chosen;
    int cur = 0;                         // 空グラフから
    for (int k = 0; k < M; k++) {
        chosen.push_back(cur); mind[cur] = -1;
        for (int z = 0; z < Z; z++) if (mind[z] >= 0) mind[z] = min(mind[z], dist(cur, z));
        cur = (int)(max_element(mind.begin(), mind.end()) - mind.begin());
    }
    // 交換の山登り: 目的 F = Σ_{a≠b ∈ 選択} exp(-d_ab / KAPPA)（ペアの誤答しやすさの和）を下げる
    const double KAPPA = P("KAPPA", 8.0);
    const int SWAPS = (int)P("SWAPS", 4000);
    if (SWAPS > 0 && Z > M) {
        vector<vector<float>> W(Z, vector<float>(Z));
        for (int a = 0; a < Z; a++) for (int b = a + 1; b < Z; b++) W[a][b] = W[b][a] = (float)exp(-dist(a, b) / KAPPA);
        vector<char> in(Z, 0); for (int z : chosen) in[z] = 1;
        vector<double> load(Z, 0);   // load[z] = Σ_{b∈選択} W[z][b]
        for (int z = 0; z < Z; z++) for (int b : chosen) if (b != z) load[z] += W[z][b];
        for (int it = 0; it < SWAPS; it++) {
            int ia = rng.next_int(M), a = chosen[ia], z = rng.next_int(Z);
            if (in[z]) continue;
            double delta = (load[z] - W[z][a]) - load[a];   // a を抜いて z を入れる
            if (delta < 0) {
                for (int y = 0; y < Z; y++) load[y] += W[y][z] - W[y][a];
                in[a] = 0; in[z] = 1; chosen[ia] = z;
            }
        }
    }
    c.n = n; c.fam = 3; c.g.clear();
    for (int z : chosen) c.g.push_back(pool[z]);
}

// クリーク族は M > 候補数 だと同じグラフが重複する → 使えない
bool family_ok(int n, int fam) {
    if (fam == 0) return n * (n - 1) / 2 + 1 >= M;
    set<long long> es; int Pn = n * (n - 1) / 2;
    for (int k = 0; k <= n; k++) { long long e = (long long)k * (k - 1) / 2; es.insert(e); es.insert(Pn - e); }
    return (int)es.size() >= M;
}
// ノイズ後の次数列の平均・分散を S 回のシミュレーションで
void calibrate(Code& c, int S, XorShift64& rng) {
    auto pt = pair_table(c.n);
    c.mu.assign(M, vector<double>(c.n, 0)); c.ivar.assign(M, vector<double>(c.n, 0)); c.logvar_sum.assign(M, 0);
    vector<int> ds; BitGraph h;
    const double var_floor = max(0.25, c.n * EPS * (1 - EPS) * 0.05);
    for (int k = 0; k < M; k++) {
        vector<double> s1(c.n, 0), s2(c.n, 0);
        for (int t = 0; t < S; t++) {
            h = c.g[k]; add_noise(h, pt, EPS, rng); degree_seq(h, ds);
            for (int i = 0; i < c.n; i++) { s1[i] += ds[i]; s2[i] += (double)ds[i] * ds[i]; }
        }
        for (int i = 0; i < c.n; i++) {
            double m = s1[i] / S, v = max(var_floor, s2[i] / S - m * m);
            c.mu[k][i] = m; c.ivar[k][i] = 1.0 / v; c.logvar_sum[k] += log(v);
        }
    }
}
int decode_degrees(const Code& c, const vector<int>& ds) {
    int best = 0; double bv = 1e300;
    for (int k = 0; k < M; k++) {
        double s = c.logvar_sum[k];
        const auto& mu = c.mu[k]; const auto& iv = c.ivar[k];
        for (int i = 0; i < c.n && s < bv; i++) { double d = ds[i] - mu[i]; s += d * d * iv[i]; }
        if (s < bv) { bv = s; best = k; }
    }
    return best;
}
int decode(const Code& c, const BitGraph& h) {
    if (c.fam == 2) {
        uint32_t m = 0; int k = 0;
        for (int i = 0; i < c.n; i++) for (int j = i + 1; j < c.n; j++, k++) if (h.has(i, j)) m |= 1u << k;
        auto it = c.canon_id.find(c.sc->canon(m));
        return it == c.canon_id.end() ? 0 : it->second;
    }
    static vector<int> ds; degree_seq(h, ds);
    return decode_degrees(c, ds);
}
// 誤答率を Q 回のシミュレーションで推定
double error_rate(const Code& c, int Q, XorShift64& rng) {
    auto pt = pair_table(c.n);
    int err = 0; BitGraph h;
    for (int q = 0; q < Q; q++) {
        int s = rng.next_int(M);
        h = c.g[s]; add_noise(h, pt, EPS, rng);
        if (decode(c, h) != s) err++;
    }
    return (double)err / Q;
}
inline double expected_score(double p, int n) { return 1e9 * pow(1 - 0.1 * p, 100) / n; }

// ε = 0: 非同型グラフを列挙
void build_eps0(Code& c) {
    int n = M <= 11 ? 4 : (M <= 34 ? 5 : 6);   // N 頂点の非同型グラフ数: 11, 34, 156
    c.n = n; c.fam = 2; c.sc = make_unique<SmallCanon>(n);
    int Pn = n * (n - 1) / 2;
    vector<uint32_t> reps;
    for (uint32_t m = 0; m < (1u << Pn) && (int)reps.size() < M; m++) {
        uint32_t cm = c.sc->canon(m);
        if (!c.canon_id.count(cm)) { c.canon_id[cm] = (int)reps.size(); reps.push_back(cm); }
    }
    c.g.assign(M, BitGraph{});
    auto pt = pair_table(n);
    for (int k = 0; k < M; k++) { c.g[k].clear(n); for (int p = 0; p < Pn; p++) if (reps[k] >> p & 1) c.g[k].toggle(pt[p].first, pt[p].second); }
}

// =====================================================================
//  N と族の選択
// =====================================================================
Code choose_code(const Timer& timer, double budget_ms, XorShift64& rng) {
    Code best;
    if (EPS == 0) { build_eps0(best); cerr << "[choose] eps=0 -> canonical N=" << best.n << "\n"; return best; }
    vector<int> Ns;
    for (int n = 4; n <= 100; n += (n < 12 ? 1 : n < 30 ? 2 : n < 60 ? 5 : 10)) Ns.push_back(n);
    if (Ns.back() != 100) Ns.push_back(100);
    struct Cand { double score; int n, fam; double p; };
    vector<Cand> cands;
    const int S0 = (int)P("S0", 12), Q0 = (int)P("Q0", 120);
    // 粗い評価: 期待スコアの上界 1e9/n が現在の最良を下回る N は飛ばす
    double best_seen = 0;
    for (int n : Ns) {
        if (1e9 / n < best_seen) break;
        for (int fam : {0, 1, 3}) {
            if (fam != 3 && !family_ok(n, fam)) continue;
            Code c;
            if (fam == 3) build_pool_family(c, n, rng, S0); else build_family(c, n, fam);
            calibrate(c, S0, rng);
            double p = error_rate(c, Q0, rng), sc = expected_score(p, n);
            cands.push_back({sc, n, fam, p});
            best_seen = max(best_seen, sc);
        }
        if (timer.ms() > budget_ms * 0.5) break;
    }
    sort(cands.begin(), cands.end(), [](auto& a, auto& b) { return a.score > b.score; });
    // 上位を詳しく評価し直す（平均・分散も誤答率も多めのシミュレーションで）
    double bs = -1; int bn = cands[0].n, bf = cands[0].fam;
    vector<Code> fine;
    for (int i = 0; i < (int)cands.size() && i < (int)P("TOPK", 6); i++) {
        if (timer.ms() > budget_ms) break;
        Code c;
        if (cands[i].fam == 3) build_pool_family(c, cands[i].n, rng, 24); else build_family(c, cands[i].n, cands[i].fam);
        calibrate(c, 40, rng);
        double p = error_rate(c, 600, rng), sc = expected_score(p, cands[i].n);
        cerr << "[choose] N=" << cands[i].n << " fam=" << cands[i].fam << " coarse_p=" << fixed << setprecision(3) << cands[i].p
             << " fine_p=" << p << " exp_score=" << setprecision(0) << sc << "\n";
        if (sc > bs) { bs = sc; bn = cands[i].n; bf = cands[i].fam; best = std::move(c); }
    }
    if (best.g.empty()) { if (bf == 3) build_pool_family(best, bn, rng, 24); else build_family(best, bn, bf); }
    calibrate(best, (int)P("SFINAL", 200), rng);
    return best;
}

// =====================================================================
//  模擬ジャッジ
// =====================================================================
struct LocalJudge {
    vector<int> s; XorShift64 rng;
    explicit LocalJudge(uint64_t seed) : rng(seed * 7919 + 1) {
        mt19937_64 mt(seed);
        M = 10 + (int)(mt() % 91); EPS = 0.01 * (int)(mt() % 41);
        for (int k = 0; k < 100; k++) s.push_back((int)(mt() % M));
    }
    BitGraph query(const Code& c, int k) {
        BitGraph h = c.g[s[k]];
        add_noise(h, pair_table(c.n), EPS, rng);
        // 頂点の並べ替え（復号器は並べ替えに依らないことの確認も兼ねる）
        vector<int> perm(c.n); iota(perm.begin(), perm.end(), 0);
        for (int i = c.n - 1; i > 0; i--) swap(perm[i], perm[rng.next_int(i + 1)]);
        BitGraph r; r.clear(c.n);
        for (int i = 0; i < c.n; i++) for (int j = i + 1; j < c.n; j++) if (h.has(i, j)) r.toggle(perm[i], perm[j]);
        return r;
    }
};

int main(int argc, char** argv) {
    Timer timer;
    const double CHOOSE_MS = P("CHOOSE_MS", 3500);   // 制限 5 秒。選択に使う時間
    XorShift64 rng(20261205);
    bool local = false;
    unique_ptr<LocalJudge> judge;
    if (!(cin >> M >> EPS)) {
        local = true; judge = make_unique<LocalJudge>(argc >= 2 ? strtoull(argv[1], nullptr, 10) : 0);
        cerr << "[info] no input: generated\n";
    }
    cerr << defaultfloat << "[info] M=" << M << " eps=" << EPS << "\n";
    Code code = choose_code(timer, CHOOSE_MS, rng);
    cerr << "[info] N=" << code.n << " family=" << code.fam << " time=" << (int)timer.ms() << "ms\n";
    if (!local) {
        cout << code.n << "\n";
        for (int k = 0; k < M; k++) cout << code.g[k].to_string() << "\n";
        cout << flush;
    }
    int errors = 0;
    for (int k = 0; k < 100; k++) {
        BitGraph h;
        if (local) h = judge->query(code, k);
        else { string s; cin >> s; h.from_string(code.n, s); }
        int t = decode(code, h);
        if (local) errors += t != judge->s[k];
        else cout << t << "\n" << flush;
    }
    if (local) cerr << defaultfloat << "[result] M=" << M << " eps=" << EPS << " N=" << code.n << " fam=" << code.fam << " errors=" << errors
                    << " score=" << llround(1e9 * pow(0.9, errors) / code.n) << " time=" << (int)timer.ms() << "ms\n";
}
