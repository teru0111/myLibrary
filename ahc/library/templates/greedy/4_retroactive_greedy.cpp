// =====================================================================
//  貪欲 4: 過去改変貪欲                                [C++20 / 単一ファイル]
// ---------------------------------------------------------------------
//  貪欲の段階:
//    1 ノイズ付き貪欲 → 2 挿入貪欲 → 3 ローリングホライズン → 4 過去改変貪欲(これ)
//
//  考え方:
//    行動を時系列に積んでいく貪欲で、「今この準備（ブロックを置く・資源を確保する等）が済んでいれば
//    もっと得なのに」という場面で、その準備を **過去のある時点でやっていたことにする**。
//    過去に行動を差し込むと、その後の行動の結果が変わってしまうかもしれないので、
//    「差し込んだ時点から今までの出来事が何も変わらない」ことを確かめてから差し込む。
//    確かめ方は 2 通り:
//      (a) 依存関係で判定する … その準備が影響するもの（ここでは置いたマス）に、差し込み以降の行動が
//          一度も触れていなければ、以降の結果は不変（このデモの方法。O(差し込み以降の行動数)）
//      (b) 再生で判定する … 差し込んだ行動列を最初から（または差し込み位置から）シミュレートし直して比べる
//    差し込むと手数が 1 増えるので、今の行動の節約分がそれを上回るときだけ差し込む。
//  使いどころ: ターン制で「準備の行動」と「本命の行動」がある問題。
//    例: AHC046（滑走を止めるブロックを過去に置いたことにする）、AHC060（前回その頂点に来たときに
//        行動していたことにする）、資源・在庫・建設の前倒し
//
//  デモ（AHC046 を単純にしたもの）:
//    N×N の盤面で、ロボットが目的地 0, 1, …, M-1 を順に訪れる。1 手で
//      移動（隣へ 1 マス）/ 滑走（ブロックか壁に当たるまで進む）/ 設置（隣のマスにブロックを置く）
//    のどれか。手数を最小化する。
//    素の貪欲: 今あるブロックの下で、次の目的地まで（移動・滑走の）最短手順を BFS で求めて進む。
//    過去改変: 次の目的地の向こう側（滑走がそこで止まるようになるマス）にブロックがあると近くなるなら、
//              「そのマスの隣を最後に通った時点で置いていた」ことにする。
//              条件: そのマスを、置いた時点より後の行動が一度も通っていない（滑走の途中も含む）。
//    入力（任意）: N M / 目的地 M 個。空ならランダム生成
//
//  cerr の見方:
//    [retro]   素の貪欲 / 「今いる場所の隣にだけ置ける」貪欲 / 過去改変貪欲 の手数と置いたブロック数。
//              valid=1 は出力を最初から再生し直して全目的地を順に訪れたことの確認（過去が壊れていない）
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
};

// #####################################################################
// #  ■ 問題ごとに書き換える部分（ここから）
// #####################################################################
int N, M;
vector<int> TG;                                   // 目的地（マス番号）
const int DX[4] = {-1, 1, 0, 0}, DY[4] = {0, 0, -1, 1};
const char DC[4] = {'U', 'D', 'L', 'R'};

struct Action { char kind; int dir; };             // 'M' 移動 / 'S' 滑走 / 'A' 設置
inline int step(int c, int d) { int x = c / N + DX[d], y = c % N + DY[d]; return (x < 0 || x >= N || y < 0 || y >= N) ? -1 : x * N + y; }

// 盤面（ブロック）の下で行動 a を実行する。通ったマスを cells に積み、行き先を返す（不正なら -1）
int run_action(int pos, const Action& a, const vector<char>& block, vector<int>* cells) {
    if (a.kind == 'A') return pos;
    if (a.kind == 'M') {
        int nx = step(pos, a.dir);
        if (nx < 0 || block[nx]) return -1;
        if (cells) cells->push_back(nx);
        return nx;
    }
    int cur = pos;   // 滑走
    while (true) { int nx = step(cur, a.dir); if (nx < 0 || block[nx]) break; cur = nx; if (cells) cells->push_back(cur); }
    return cur;
}
// 今のブロックの下で s → t の最短手順（移動・滑走）。見つからなければ空 + 到達不可
vector<Action> shortest(int s, int t, const vector<char>& block, int& dist) {
    vector<int> d(N * N, -1), par(N * N, -1); vector<Action> pa(N * N);
    deque<int> q = {s}; d[s] = 0;
    while (!q.empty()) {
        int c = q.front(); q.pop_front();
        if (c == t) break;
        for (int dir = 0; dir < 4; dir++) for (char k : {'M', 'S'}) {
            int nx = run_action(c, {k, dir}, block, nullptr);
            if (nx < 0 || nx == c || d[nx] >= 0) continue;
            d[nx] = d[c] + 1; par[nx] = c; pa[nx] = {k, dir}; q.push_back(nx);
        }
    }
    dist = d[t];
    vector<Action> path;
    if (dist < 0) return path;
    for (int c = t; c != s; c = par[c]) path.push_back(pa[c]);
    reverse(path.begin(), path.end());
    return path;
}
// #####################################################################
// #  ■ 問題ごとに書き換える部分（ここまで）
// #####################################################################

// ------------------------------ 時系列の記録 ------------------------------
//  acts[i] … i 番目の行動、after[i] … その後の位置、touched[i] … その行動が通ったマス
struct Timeline {
    vector<Action> acts; vector<int> after; vector<vector<int>> touched;
    int start = 0;
    int pos_after(int i) const { return i < 0 ? start : after[i]; }
    void push(const Action& a, int to, vector<int> cells) { acts.push_back(a); after.push_back(to); touched.push_back(std::move(cells)); }
    // 位置 i の行動の後ろ（i = -1 なら最初）に、位置を変えない行動 a を差し込む
    void insert_after(int i, const Action& a) {
        acts.insert(acts.begin() + i + 1, a); after.insert(after.begin() + i + 1, pos_after(i)); touched.insert(touched.begin() + i + 1, vector<int>{});   // {} だと「0 個挿入」になるので型を明示
    }
};

// 過去改変: マス c にブロックを「過去に置いていた」ことにできる一番遅い時点を探す。
//   条件: その時点の位置が c の隣、かつ それ以降の行動が c を一度も通っていない。
//   見つかれば差し込む位置（その行動の番号, -1 = 最初）を返す。無ければ INT_MIN
int find_insert_time(const Timeline& tl, int c, int& dir_out, bool only_now = false) {
    for (int i = (int)tl.acts.size() - 1; i >= -1; i--) {
        if (only_now && i < (int)tl.acts.size() - 1) return INT_MIN;   // 比較用: 今この場で置く場合だけ
        const int p = tl.pos_after(i);
        for (int d = 0; d < 4; d++) if (step(p, d) == c) { dir_out = d; return i; }
        if (i >= 0) for (int x : tl.touched[i]) if (x == c) return INT_MIN;   // これより前に置くと、この行動が変わる
        if (i >= 0 && tl.after[i] == c) return INT_MIN;
    }
    return INT_MIN;
}

// mode 0: 素の貪欲 / 1: 今いる場所の隣にだけ置ける（過去改変なし）/ 2: 過去改変
int solve(int mode, vector<Action>& out, int& inserted) {
    const bool retro = mode > 0;
    Timeline tl; tl.start = TG[0];
    vector<char> block(N * N, 0);
    vector<char> future_target(N * N, 0);
    inserted = 0;
    for (int k = 1; k < M; k++) {
        fill(future_target.begin(), future_target.end(), 0);
        for (int j = k; j < M; j++) future_target[TG[j]] = 1;
        const int cur = tl.after.empty() ? tl.start : tl.after.back(), t = TG[k];
        int base; shortest(cur, t, block, base);
        if (retro) {
            // 候補: 目的地の向こう側 4 マス（滑走がちょうど目的地で止まるようになる）
            while (true) {
                int best_gain = 1, bc = -1, bi = 0, bd = 0;   // 差し込みで 1 手増えるので、2 手以上縮むときだけ
                for (int d = 0; d < 4; d++) {
                    const int c = step(t, d);
                    if (c < 0 || block[c] || future_target[c] || c == cur) continue;
                    int dir; const int i = find_insert_time(tl, c, dir, mode == 1);
                    if (i == INT_MIN) continue;
                    block[c] = 1; int nd; shortest(cur, t, block, nd); block[c] = 0;
                    if (nd >= 0 && base - nd > best_gain) { best_gain = base - nd; bc = c; bi = i; bd = dir; }
                }
                if (bc < 0) break;
                tl.insert_after(bi, {'A', bd});
                block[bc] = 1; inserted++;
                shortest(cur, t, block, base);
            }
        }
        int dist;
        auto path = shortest(cur, t, block, dist);
        if (dist < 0) return -1;
        int p = cur;
        for (auto& a : path) { vector<int> cells; int to = run_action(p, a, block, &cells); tl.push(a, to, std::move(cells)); p = to; }
    }
    out = tl.acts;
    return (int)out.size();
}

// 出力を最初から再生して、全目的地を順に訪れているか確かめる（差し込みで過去が壊れていないかの検算）
bool replay_check(const vector<Action>& acts) {
    vector<char> block(N * N, 0);
    int p = TG[0], k = 1;
    for (auto& a : acts) {
        if (a.kind == 'A') { int c = step(p, a.dir); if (c < 0) return false; block[c] ^= 1; continue; }
        vector<int> cells;
        int to = run_action(p, a, block, &cells);
        if (to < 0) return false;
        // 目的地は「止まったマス」でだけ訪問とみなす
        p = to;
        if (k < M && p == TG[k]) k++;
    }
    return k == M;
}

int main(int argc, char** argv) {
    if (cin >> N >> M) { TG.resize(M); for (auto& t : TG) { int x, y; cin >> x >> y; t = x * N + y; } }
    else {
        N = 20; M = 40;
        XorShift64 rng(argc >= 2 ? strtoull(argv[1], nullptr, 10) : 1);
        set<int> used;
        while ((int)TG.size() < M) { int c = rng.next_int(N * N); if (used.insert(c).second) TG.push_back(c); }
        cerr << "[info] no input: generated N=" << N << " M=" << M << "\n";
    }
    vector<Action> plain, now, retro;
    int ins0, insn, ins1;
    const int t0 = solve(0, plain, ins0), tn = solve(1, now, insn), t1 = solve(2, retro, ins1);
    const bool ok0 = replay_check(plain), okn = replay_check(now), ok1 = replay_check(retro);
    for (auto& a : retro) cout << a.kind << ' ' << DC[a.dir] << '\n';
    cerr << "[retro] plain=" << t0 << " (valid=" << ok0 << ")  place_now_only=" << tn << " (valid=" << okn << ", blocks=" << insn
         << ")  retroactive=" << t1 << " (valid=" << ok1 << ", blocks=" << ins1 << ") time=" << (int)timer.ms() << "ms\n";
    cerr << "[result] score=" << t1 << "\n";
}
