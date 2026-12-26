// =====================================================================
//  類題検証（新テンプレート版）: AHC007 "Online MST"  [C++20 / 単一ファイル]
//  montecarlo/1_monte_carlo.cpp の考え方（共通乱数・ラウンド単位の打ち切り）と Interactor の汎用部を無改変で貼り付け、問題固有部だけを書いたもの。
//  入力が空なら問題文の生成手順で作ったケースで動く（引数 1 = seed）
// =====================================================================
#include <bits/stdc++.h>
using namespace std;

// =====================================================================
//  基盤: タイマー / 乱数
// =====================================================================
// プログラム開始（静的初期化）からの経過ミリ秒。入力の読み込み時間も含めて測る
struct Timer {
    chrono::steady_clock::time_point t0 = chrono::steady_clock::now();
    inline double ms() const { return chrono::duration<double, milli>(chrono::steady_clock::now() - t0).count(); }
} timer;

struct XorShift64 {
    uint64_t x;
    // 種は splitmix64 で攪拌する（小さい種のままだと最初の出力が偏る）
    explicit XorShift64(uint64_t seed = 88172645463325252ULL) {
        uint64_t z = seed + 0x9E3779B97F4A7C15ULL;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        x = (z ^ (z >> 31)) | 1;
    }
    inline uint64_t next() { x ^= x << 7; x ^= x >> 9; return x; }
    inline uint32_t next_int(uint32_t n) { return (uint32_t)(((next() >> 32) * (uint64_t)n) >> 32); }  // [0, n)
    inline int range(int l, int r) { return l + (int)next_int((uint32_t)(r - l + 1)); }                // [l, r]
    inline double next_double() { return (next() >> 11) * (1.0 / 9007199254740992.0); }               // [0, 1)
    inline bool coin(double p) { return next_double() < p; }
};
struct Interactor {
    bool simulate = false;
    function<string(const string&)> judge;   // 模擬時: 出力 1 行 → 応答（空可）
    string pending;
    long long sent = 0;
    void send(const string& line) {
        sent++;
        if (simulate) pending = judge(line);
        else cout << line << '\n' << flush;   // 対話問題は flush 忘れで TLE になる
    }
    template <class T> T recv() {
        T v{};
        if (simulate) { istringstream ss(pending); ss >> v; }
        else cin >> v;
        return v;
    }
};
// =====================================================================
constexpr int NV = 400, ME = 1995;
int VX[NV], VY[NV], EU[ME], EV[ME], ED[ME];
int TRUEL[ME];

struct SimpleUF {
    array<int, NV> p;
    void init() { iota(p.begin(), p.end(), 0); }
    int find(int x) { while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; } return x; }
    bool unite(int a, int b) { a = find(a); b = find(b); if (a == b) return false; p[a] = b; return true; }
};
// 生成: 400 点、完全グラフの MST を 5 回取って合併した辺集合をシャッフル
void generate(uint64_t seed) {
    mt19937_64 mt(seed);
    for (int i = 0; i < NV; i++) {
        while (true) {
            int x = (int)(mt() % 801), y = (int)(mt() % 801); bool ok = true;
            for (int k = 0; k < i; k++) if ((x - VX[k]) * (x - VX[k]) + (y - VY[k]) * (y - VY[k]) <= 25) { ok = false; break; }
            if (ok) { VX[i] = x; VY[i] = y; break; }
        }
    }
    vector<tuple<int, int, int>> all;
    for (int a = 0; a < NV; a++) for (int b = a + 1; b < NV; b++) all.push_back({(int)llround(hypot(VX[a] - VX[b], VY[a] - VY[b])), a, b});
    sort(all.begin(), all.end());
    vector<char> taken(all.size(), 0);
    vector<pair<int, int>> es;
    for (int r = 0; r < 5; r++) {
        SimpleUF uf; uf.init();
        for (size_t k = 0; k < all.size(); k++) if (!taken[k]) { auto [d, a, b] = all[k]; if (uf.unite(a, b)) { taken[k] = 1; es.push_back({a, b}); } }
    }
    shuffle(es.begin(), es.end(), mt);
    for (int i = 0; i < ME; i++) {
        EU[i] = es[i].first; EV[i] = es[i].second;
        int d = (int)llround(hypot(VX[EU[i]] - VX[EV[i]], VY[EU[i]] - VY[EV[i]]));
        TRUEL[i] = d + (int)(mt() % (2 * d + 1));
    }
}

// =====================================================================
//  モンテカルロ部（新テンプレート montecarlo_1 の約束で書き直したもの）
//  候補: 採用 / 不採用（両端がすでにつながっていれば不採用で確定）
//  シナリオ j: 後続の辺の長さを [d(1+A), d(3−A)] から乱数で決めたもの。最初に SCEN_MAX 本作り、
//             辺を長さ順に並べておく（どの候補・どのターンでも同じシナリオを使う = 共通乱数）
//  ロールアウト（後知恵最適化）: 今の森に、後続の辺をシナリオの長さ順に Kruskal で足して全体をつなぐ費用
//  判定: l + 平均費用(採用) と 平均費用(不採用) を比べる。持ち時間はターン数で等分、シナリオ単位で打ち切る
// =====================================================================
constexpr int SCEN_MAX = 256;
constexpr double A = 0.13;
vector<uint16_t> ORDER[SCEN_MAX];    // シナリオごとの辺の順（長さ昇順）
vector<float> SLEN[SCEN_MAX];

// 森 uf に、index > i の辺をシナリオ s の長さ順に足してつなぐ費用（つながらなければ大きな値）
double rollout(SimpleUF uf, int comps, int i, int s) {
    double cost = 0;
    for (uint16_t e : ORDER[s]) {
        if (comps == 1) break;
        if (e <= i) continue;
        if (uf.unite(EU[e], EV[e])) { cost += SLEN[s][e]; comps--; }
    }
    return comps == 1 ? cost : 1e12;
}

int main(int argc, char** argv) {
    Interactor io;
    if (!(cin >> VX[0] >> VY[0])) {
        generate(argc >= 2 ? strtoull(argv[1], nullptr, 10) : 0);
        io.simulate = true;
    } else {
        for (int i = 1; i < NV; i++) cin >> VX[i] >> VY[i];
        for (int i = 0; i < ME; i++) cin >> EU[i] >> EV[i];
    }
    for (int i = 0; i < ME; i++) ED[i] = (int)llround(hypot(VX[EU[i]] - VX[EV[i]], VY[EU[i]] - VY[EV[i]]));
    vector<int> adopted;
    int cur_i = 0;
    io.judge = [&](const string& line) { if (line == "1") adopted.push_back(cur_i); return string(); };

    XorShift64 rng(20261205);
    for (int s = 0; s < SCEN_MAX; s++) {
        SLEN[s].resize(ME); ORDER[s].resize(ME);
        for (int j = 0; j < ME; j++) SLEN[s][j] = (float)(ED[j] * (1 + A + (2 - 2 * A) * rng.next_double()));
        iota(ORDER[s].begin(), ORDER[s].end(), 0);
        sort(ORDER[s].begin(), ORDER[s].end(), [&](int a, int b) { return SLEN[s][a] < SLEN[s][b]; });
    }
    SimpleUF base; base.init();
    int comps = NV;
    long long scen_total = 0, decisions = 0;
    const double TL = 1850;
    for (int i = 0; i < ME; i++) {
        cur_i = i;
        const int l = io.simulate ? TRUEL[i] : io.recv<int>();
        bool adopt = false;
        if (base.find(EU[i]) != base.find(EV[i])) {
            SimpleUF with = base; with.unite(EU[i], EV[i]);
            // 後続の辺だけでつながれないなら必ず採用
            const double budget = (TL - timer.ms()) / (ME - i);
            const double end = timer.ms() + budget;
            double sum_adopt = 0, sum_reject = 0;
            int j = 0;
            do {   // 1 ラウンド = 2 候補をシナリオ j で 1 回ずつ
                sum_adopt += l + rollout(with, comps - 1, i, j);
                sum_reject += rollout(base, comps, i, j);
                j++;
            } while (j < SCEN_MAX && timer.ms() < end);
            scen_total += j; decisions++;
            adopt = sum_adopt <= sum_reject;
        }
        if (adopt) { base.unite(EU[i], EV[i]); comps--; }
        io.send(adopt ? "1" : "0");
    }
    if (io.simulate) {
        SimpleUF chk; chk.init(); int cc = NV; long long A_ = 0;
        for (int i : adopted) { if (chk.unite(EU[i], EV[i])) cc--; A_ += TRUEL[i]; }
        vector<int> ord(ME); iota(ord.begin(), ord.end(), 0); sort(ord.begin(), ord.end(), [](int a, int b) { return TRUEL[a] < TRUEL[b]; });
        SimpleUF mst; mst.init(); long long B = 0; for (int e : ord) if (mst.unite(EU[e], EV[e])) B += TRUEL[e];
        cerr << "[result] connected=" << (cc == 1) << " A=" << A_ << " B=" << B << " score=" << (cc == 1 ? llround(1e8 * B / A_) : 0)
             << " scen/decision=" << scen_total / max(1LL, decisions) << " time=" << (int)timer.ms() << "ms\n";
    }
}
