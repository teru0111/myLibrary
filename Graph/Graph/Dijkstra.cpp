struct Edge{ int to; ll cost;};
// ダイクストラ法: 単一始点最短距離
vector<ll> dijkstra(vector<vector<Edge>> G,int s,vector<int>& prev){
  int n=G.size();
  vector<ll> dist(n,INF);
  prev.assign(n,-1);
  using P = pair<ll,int>;
  priority_queue<P, vector<P>,greater<P>> pq;
  
  dist[s]=0; pq.push({0,s});
  
  while(!pq.empty()){
    auto [d,v]=pq.top(); pq.pop();
    if(dist[v]<d) continue;
    for(auto edge:G[v]){
      int to = edge.to;
      ll cost = edge.cost;
      if(dist[to] > dist[v] + cost){
        dist[to] = dist[v]+cost;
        prev[to]=v;
        pq.push({dist[to],to});
      }
    }
  }
  return dist;
}
// 経路復元: 始点から終点 t までの頂点番号リストを返す
vector<int> get_path(vector<int> prev,int t){
  vector<int> path;
  if(t<0 || t>=prev.size() || (prev[t]==-1 && path.empty())) return {};
  for(int cur=t;cur!=-1;cur=prev[cur]) path.push_back(cur);
  reverse(path.begin(),path.end());
  return path;
}
