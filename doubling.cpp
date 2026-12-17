/* -----------------------------------------
  main 関数に貼り付けて使用する。
  ある状態から 2^i 回遷移した結果を計算する。
  Functional Graph, LCA, 数列に K 回操作するなど。
  2^(i+1) = 2^i + 2^i より、dp[i+1] は dp[i] の値のみに依存
  [functional graph, K回移動] https://atcoder.jp/contests/abc167/tasks/abc167_d
  [functional graph, 閉路に収束させる] https://atcoder.jp/contests/abc488/tasks/abc488_d
  [数列, K 回操作] https://atcoder.jp/contests/typical90/tasks/typical90_bf
  [難易度微増, 数列, K 回操作] https://atcoder.jp/contests/abc241/tasks/abc241_e
  [応用, 問題のグラフへの帰着] https://atcoder.jp/contests/abc258/tasks/abc258_e
  ------------------------------------------*/

  int m=30; // 十分大きな値 2^m 
  vector<vector<int>> dp(m+1,vector<int>(n));
  for(int i=0;i<n;i++) dp[0][i] = p[i];
  for(int i=0;i<m;i++){
    for(int j=0;j<n;j++){
      dp[i+1][j] = dp[i][dp[i][j]];
    }
  }
