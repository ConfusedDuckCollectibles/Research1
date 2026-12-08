#include <bits/stdc++.h>
using namespace std;
using U=uint16_t;
U support[1024],shifted[1024][16];
long long seen[5]{},good[5]{},bad[5]{};
int row[4],linear[16],value[16],tu[16];
bool dfs(int todo,array<U,16> cand){
    if(!todo)return true;
    int best=-1,bc=17;
    for(int z=todo;z;z&=z-1){
        int j=__builtin_ctz(z),n=__builtin_popcount(cand[j]);
        if(n<bc){best=j;bc=n;if(!bc)return false;}
    }
    todo^=1<<best;
    for(int q=cand[best];q;q&=q-1){
        int x=__builtin_ctz(q);
        auto uv=cand;
        for(int z=todo;z;z&=z-1){
            int j=__builtin_ctz(z);
            uv[j]&=shifted[linear[j^best]][x];
            if(!uv[j])goto next;
        }
        value[best]=x;
        if(dfs(todo,uv))return true;
        next:;
    }
    return false;
}
void check(int r){
    ++seen[r];if(seen[r]%1000000==0)cerr<<seen[r]<<" "<<good[r]<<" "<<bad[r]<<"\n";
    int N=1<<r;
    for(int z=1;z<N;z++)linear[z]=linear[z&(z-1)]^row[__builtin_ctz(z)];
    array<U,16> S{};
    for(int z=1;z<N;z++) S[z]=support[linear[z]];
    if(dfs((1<<N)-2,S)){
      for(int a=0;a<N;a++)for(int b=a+1;b<N;b++)
        assert((support[linear[a^b]]>>(value[a]^value[b]))&1);
      ++good[r];
    } else {
      ++bad[r];for(int i=0;i<r;i++)cout<<row[i]<<" ";cout<<"\n";
    }
}
void rref(int r,int k,int start,int mask){
    if(k<r){for(int i=start;i<10;i++){row[k]=1<<i;rref(r,k+1,i+1,mask|(1<<i));row[k]=0;}return;}
    vector<pair<int,int>> free;
    for(int j=0;j<r;j++)for(int i=__builtin_ctz(row[j])+1;i<10;i++)if(!(mask>>i&1))free.push_back({j,i});
    int cur=0;
    for(int i=0;i<(1<<free.size());i++){
        int go=i^(i>>1),diff=go^cur;
        if(diff){auto [j,h]=free[__builtin_ctz(diff)];row[j]^=1<<h;}
        check(r);cur=go;
    }
    for(int i=0;i<(int)free.size();i++)if(cur>>i&1){auto[j,h]=free[i];row[j]^=1<<h;}
}
int main(){
    vector<int> mono;for(int r:{2,3})for(int a=1;a<16;a++)if(__builtin_popcount(a)==r)mono.push_back(a);
    for(int x=0;x<16;x++)for(int j=0;j<10;j++)if((x&mono[j])==mono[j])tu[x]|=1<<j;
    for(int v=0;v<1024;v++)for(int u=0;u<16;u++){
        int W=0;for(int x=0;x<16;x++)W+=(__builtin_parity(v&tu[x])^__builtin_parity(u&x))?-1:1;
        if(W){support[v]|=1<<u;for(int d=0;d<16;d++)shifted[v][d]|=1<<(d^u);}
    }
    for(int r=4;r<=4;r++){rref(r,0,0,0);cerr<<r<<" seen "<<seen[r]<<" positive "<<good[r]<<" negative "<<bad[r]<<"\n";}
}
