struct UnionFind{
    vector<int> par; 
    vector<int> siz; //各頂点に対応する連結成分のサイズ
    int count; //連結成分の個数
    
    UnionFind(int n) : par(n), siz(n,1), count(n){ //初め、全ての点の根は自分自身である。
        for(int i=0;i<n;i++) par[i] = i;
    }
    
    int root(int x){
        if(par[x]==x) return x;
        return par[x] = root(par[x]);
    }
    
    void unite(int x,int y){
        int rx = root(x), ry = root(y);
        if(rx==ry) return;//根が同じなら連結操作はしない。
        
	// 小さい木を大きい木に結合する
        //if (siz[rx] < siz[ry]) {}

        //根が小さいほうに結合する
        if(rx>ry){
            par[rx]=ry;
            siz[ry]+=siz[rx];
        }else{
            par[ry]=rx;
            siz[rx]+=siz[ry];
        }
        count--;
    }
    
    bool same(int x,int y){
        return root(x) == root(y);
    }
    
    int getcount(){
        return count;
    }
    
    int getsiz(int x){
        return siz[root(x)];
    }
};
