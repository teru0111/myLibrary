# 17. 公開ライブラリの調査と、このライブラリへの反映

AHC の参加者が公開しているヒューリスティック用ライブラリを 10 件集め、5 件を詳しく読んだ。
このライブラリと比べて欠けていた部品を 3 ファイルにまとめて追加した。ディレクトリ構成の見直し案も最後に書く。

> コードは写していない。どのリポジトリも「何を部品にしているか」「どういう設計か」だけを参考にし、実装はすべて書き直した。
> ライセンスが明記されていたのは eijirou さんのビームサーチ（CC0 1.0）だけ。ほかは明記がないので、考え方だけを使っている。

---

## 1. 候補 10 件

| # | 公開者・名前 | 言語 | 中身 | 扱い |
|---|---|---|---|---|
| 1 | terry-u16 / ahc-template | Rust | 焼きなまし・ビーム（1 手先 / 複数手先）・計測・グラフ・グリッド・乱数 | **精読** |
| 2 | eijirou / 差分更新ビームサーチ（ブログ記事） | C++ | Euler Tour の辺を配列に持つ差分更新ビーム。CC0 | **精読** |
| 3 | rhoo / 高速なビームサーチが欲しい!!!（Qiita） | C++ / Rust | 参照カウントで不要なノードを消す木のビーム。差分更新ビームの元になった記事 | **精読** |
| 4 | jetbead / AtCoder Heuristic Contest Memo | C++ | 焼きなまし・ビーム・TSP・グリッド・IndexSet・FastClearingArray・stage 機能付き配列・ビットボード・永続 stack | **精読** |
| 5 | tyokousagi / tyokousagi-liblary | C++ | 焼きなまし（近傍の重み自動調整・停滞検出）・幅自動調整ビーム・推定（正規分布関数・逐次統計・離散ベイズ・リッジ回帰）・IndexSet・FixedVector | **精読** |
| 6 | titan23 / Library_cpp の ahc/ と ahclib | C++ / Python | 部品名は action・Euler Tour ビーム・木のビーム・kmeans・正規分布・焼きなまし・state pool・timer。説明ページは取得できなかった | 部品名だけ参照 |
| 7 | hitonanode / heutopia | Python | 短期コン向けの実験・パラメータ調整のスクリプト | 対象外（評価ツールは使わない方針） |
| 8 | yunix / visualizer-template-public | Rust / wasm | ビジュアライザを作るためのテンプレート | 対象外（解法の部品ではない） |
| 9 | 00giri / HeuristicTemplates | C++ | 焼きなまし・ビーム・木上のビームを 1 ファイルにまとめたテンプレート | 比較のみ |
| 10 | nmnmnmnm04 / ahc-template | C++ | ビーム・Chokudai・apply/undo のビーム・焼きなまし（生成 AI で事前作成と明記） | 比較のみ |

ほかに roumcha / template-ahc（並列テスト中心、アーカイブ済み）、WaTeR-7 / ahc-template（Rust）も見つかった。

### 5 件の選び方
- C++ で書かれていて、このライブラリの方針（1 ファイルで動くテンプレート）と比べられるもの。ただし設計が優れている Rust の 1 は入れた
- 道具（並列テスター・Optuna・ビジュアライザ）が中心のものは外した（この開発では評価ツールを使わない）
- 同じ系統のものは、元になった方を優先した（ビームは 2 と 3。10 と 9 は 1・2 の系統の部品で足りる）

---

## 2. 5 件から読み取った設計と、このライブラリとの対照

| 観点 | 参考にした実装 | このライブラリ（追加前） | 対応 |
|---|---|---|---|
| 近傍の種類ごとの採用率 | 1（種類ごとの選択・採用回数を表で出す） | sa/1〜8 が `[stat]` で種類ごとの採用率・改善率を出す | 既にある |
| 近傍の重みの自動調整 | 5（NeighborSelector の自動調整） | 重みは手で決める | **追加**: `AdaptiveSelector`（toolbox） |
| 閾値を先に決めて評価を打ち切る | 1（eval に閾値を渡す）・4（T·log u の閾値） | sa/7 と全 SA の log テーブル | 既にある |
| 区間ごとの所要時間の計測 | 1（名前つきの区間、平均 ± 標準偏差） | 段階ごとの時間しか出していない | **追加**: `Profiler` / `PROF("名前")`（toolbox） |
| 停滞の検出 | 5（一定回数ベストが更新されない） | sa/5（再加熱）が同じ判定を持つ | 既にある |
| 差分更新ビーム（Euler Tour） | 2・3・1 | beam/2 | 既にある |
| ビーム幅の自動調整 | 5（残り時間と残りターンから幅を決め直す） | beam/1〜2 の ADAPTIVE_WIDTH | 既にある |
| 候補を全部ためずに上位 K 個を保つ | 2（最悪の位置をセグメント木で持ち、悪い候補は即座に捨てる） | 全候補を配列にためて nth_element | **追加**: `TopKKeeper`（ds） |
| 重複除去のハッシュ表 | 2（開番地法、要素数の 16 倍の表）・1（FxHashMap） | beam の中に埋め込み | **追加**: 単体で使える `StampHashMap`（ds） |
| O(1) で全消去できる配列 | 4（FastClearingArray）・5（Visited） | 各解法の中に毎回手書き | **追加**: `StampArray`（ds） |
| O(1) の集合 + ランダムに 1 つ | 4・5（IndexSet） | なし | **追加**: `IndexSet`（ds） |
| 容量固定の配列 | 5（FixedVector） | なし | **追加**: `FixedVector`（ds） |
| 1 段の取り消しができる配列 | 4（stage 機能付き配列: commit / reset） | 手ごとに undo を手書き | **追加**: 入れ子にできる `UndoArray`（ds） |
| ビットボード | 4 | なし | **追加**: 行ごとの 64bit で塗りつぶす `BitGrid`（ds） |
| 正規分布の関数・逐次統計・離散ベイズ・リッジ回帰 | 5（estimate.cpp）・6（normal distribution） | 粒子フィルタ・カルマン・MCMC はあるが、基本の関数がない | **追加**: `estimation/stats.cpp` |
| k-means | 6 | なし | **追加**: `kmeans`（k-means++ 初期化）（stats） |
| 環境変数でパラメータを上書き | 5（`param("名前", 既定値)`） | AHC018 の解法だけが持つ | 見送り（コードテストでは環境変数を渡せない） |
| 複数手先へ飛ぶビーム | 1（multi_turn）・2 | なし | 見送り（2 の作者自身が AHC021 で改善しなかったと書いている。定数倍も重い） |
| SIMD での近傍選択 | 1（AVX、8 種類まで） | 線形探索・エイリアス法 | 見送り（AVX が前提。種類が少なければ線形探索で十分速い） |

---

## 3. 追加した 3 ファイル

### `library/templates/ds/data_structures.cpp`（新規）
入力なしで実行すると、各部品を素朴な実装と照合する。

| 部品 | 中身 | 自己検査 |
|---|---|---|
| `IndexSet` | 0..N−1 の集合。追加・削除・判定・ランダムに 1 つ、がすべて O(1) | `std::set` と 20 万回の操作で一致 |
| `StampArray<T>` | 世代番号つき配列。全消去 O(1)、世代が一周しても安全 | `map` と 2000 回の clear 込みで一致 |
| `FixedVector<T,N>` | ヒープを使わない容量固定の配列。順序を気にしない O(1) 削除つき | `vector` と一致 |
| `UndoArray<T>` | 書き換えを記録し、checkpoint まで巻き戻す。入れ子にできる | 盤面のコピーで保存した場合と一致 |
| `BitGrid` | 幅 64 以下のグリッドを行ごとの 64bit で持ち、連結成分を塗る | BFS と 400 盤面で一致。1 回 0.0008ms（BFS は 0.0098ms） |
| `StampHashMap<V>` | 開番地法のハッシュ表。全消去 O(1) | `unordered_map` と一致 |
| `TopKKeeper<P>` | コスト最小の K 個を保つ。同じハッシュは良い方だけ。最悪の要素の位置はセグメント木で管理 | 300 ケースで素朴な計算と一致 |
| `Zobrist` | (位置, 値) の乱数表 | 差分更新と作り直しが一致 |

`TopKKeeper` と「全候補をためる → ハッシュ表で重複除去 → nth_element」の比較（K = 2000、乱数のコスト）:

| 候補の数 | TopKKeeper | ためて nth_element |
|---|---|---|
| 4,000（K の 2 倍） | 0.21ms | 0.06ms |
| 20,000（10 倍） | 0.48ms | 0.56ms |
| 100,000（50 倍） | 0.89ms | 3.48ms |

候補が K の 10 倍を超えるあたりで逆転する。1 ノードから多くの手が出るビーム（盤面パズル、配置の候補が多い問題）では TopKKeeper、子の少ないビームでは今の beam/1〜2 のままがよい。メモリが O(K) で済むのは常に利点。

### `library/templates/estimation/stats.cpp`（新規）

| 部品 | 中身 | 自己検査 |
|---|---|---|
| `normal_pdf` / `normal_cdf` / `normal_quantile` | 分位点は Acklam 近似 + Newton 1 回 | cdf(quantile(p)) の相対誤差 6e−14 |
| `normal_log_interval` | 区間 [a, b] に入る確率の対数。裾での桁落ちを避ける | P(8 < Z < 9) の対数が直接計算と一致 |
| `RunningStat` | Welford 法の平均・分散。merge で合算 | 平均 10⁶ のデータで 2 パスの計算と一致 |
| `RidgeLS` | 密な小さい最小二乗 + リッジ。コレスキー分解 | 4 係数を誤差 0.0025 で復元 |
| `DiscreteBayes` | 有限個の仮説の事後確率（対数で保持）・MAP・エントロピー | 素朴な正規化と 4e−16 で一致、MAP 正解 186/200 |
| `kmeans` | k-means++ 初期化 + Lloyd 法 | 5 つの塊を正解率 100% で分離 |

### `library/templates/utility/toolbox.cpp`（追記）

| 部品 | 中身 | 自己検査 |
|---|---|---|
| `Profiler` / `PROF("名前")` | 区間ごとの呼び出し回数・合計・割合・平均 ± 標準偏差・最大を表にする。`PROFILE 0` で消える | 重さ 4:1 の 2 区間で比 4.01 |
| `AdaptiveSelector` | 近傍の種類ごとの「成功 / コスト」で選ぶ確率を配分。古い成績は半減。どの種類も最低 2% は選ぶ | 途中で当たりの手が入れ替わる 4 種類で、成功数が均等選択の 2.1 倍（48,475 vs 22,994）。入れ替わり後の確率は 0.77 |

### 使いどころ
- **焼きなましの近傍が 3 種類以上あり、どれが効くか分からない**: `AdaptiveSelector` を sa/3 の手の種類の選択に差し替える。`[stat]` の改善率がほぼ 0 の手を手作業で減らす作業が要らなくなる
- **どこが遅いか分からない**: 評価・近傍生成・巻き戻しに `PROF` を置き、`Profiler::report(timer.ms())` を最後に呼ぶ。最内ループが 1 億回回るなら置かない（1 回数十 ns かかる）
- **BFS・ダイクストラを何万回も回す**: 訪問済み・距離の配列を `StampArray` にし、毎回の初期化をなくす
- **「違反しているもの」からランダムに選んで直す**: `IndexSet` に入れて O(1) で出し入れする
- **1 つの手が多くのマスを書き換え、何を書き換えたか手で覚えたくない**: `UndoArray` の checkpoint / rollback
- **観測が丸められている（整数に丸めた温度など）**: 尤度を `normal_log_interval` で計算し、`DiscreteBayes` で仮説を絞る

---

## 4. ディレクトリ構成の見直し案（GitHub 公開向け）

### 今の構成の問題
1. 解法（`library/ahc0xx.cpp`）と、その問題概要・解説（`notes/0x_*.md`）が離れた場所にある。GitHub で読む人は「問題ごとのフォルダに、コードと解説が並んでいる」形を期待する
2. notes の番号が作った順なので、内容の種類（解法の解説 / テンプレートの解説 / 知識のまとめ）が混ざっている。notes/01〜05 は「テンプレートの設計」と「その問題の解法」が 1 ファイルに同居している
3. `library/similar/`（旧テンプレートで解いた A/B の比較元）と `library/similar/v2/`（新テンプレート）が並んでいて、どちらを見ればよいか分からない
4. `library/` の下に templates と解法が混ざっている

### 案

```
README.md                 ← 今の claude/README.md
LICENSE                   ← 未決定（要選択）
templates/                ← library/templates/ をそのまま（アルゴリズムの系統ごと）
  sa/  beam/  greedy/  local_search/  montecarlo/  ga/  dp/
  estimation/  graph/  geometry/  tsp/
  ds/                     ← 今回追加
  utility/
solutions/                ← ベンチマーク 10 問。問題ごとに 1 フォルダ
  ahc001/main.cpp + README.md   （= library/ahc001_sa.cpp + notes/01 の解法部分）
  ahc003/ … ahc039/
experiments/              ← 類題での A/B 比較（テンプレートの検証記録）
  similar/old/*.cpp       ← library/similar/*.cpp（比較元）
  similar/new/*.cpp       ← library/similar/v2/*.cpp
docs/
  flowchart.pdf           ← 解法分類フローチャート
  templates.md            ← notes/09 + 15 + 01〜05 のテンプレート設計部分
  typical_techniques.md   ← notes/13
  subproblem_dp.md        ← notes/14
  contest_catalog.md      ← notes/16
  verification.md         ← notes/08
  library_survey.md       ← このノート
```

- 「書くときに開く場所（templates/）」と「読むときに開く場所（solutions/・docs/）」を分ける
- テンプレートのフォルダ名と番号は変えない（解説やフローチャートの参照を壊さない）
- notes/01〜05 は「テンプレートの設計」部分を docs/templates.md へ、「問題の解法」部分を solutions/ahc0xx/README.md へ分ける

---

## 出典

- terry-u16 / ahc-template: https://github.com/terry-u16/ahc-template （annealing.rs・diagnostics.rs・beam.rs の内容）
- eijirou「差分更新ビームサーチライブラリの実装 (C++)」: https://eijirou-kyopro.hatenablog.com/entry/2024/02/01/115639
- rhoo「高速なビームサーチが欲しい!!!」: https://qiita.com/rhoo/items/f2be256cde5ad2e62dde
- jetbead「AtCoder Heuristic Contest Memo」Library: https://jetbead.github.io/AtCoderHeuristicContestMemo/Library/index.html
- tyokousagi / tyokousagi-liblary: https://github.com/tyokousagi/tyokousagi-liblary
- titan23 / Library_cpp: https://titan-23.github.io/Library_cpp/ 、ahclib: https://pypi.org/project/ahclib/
- hitonanode / heutopia: https://github.com/hitonanode/heutopia
- yunix / visualizer-template-public: https://github.com/yunix-kyopro/visualizer-template-public
- 00giri / HeuristicTemplates: https://github.com/00giri/HeuristicTemplates
- nmnmnmnm04 / ahc-template: https://github.com/nmnmnmnm04/ahc-template
