#include <bits/stdc++.h>
using namespace std;using M=bitset<512>;
M sh[512],disj[512],touch[512];
int B[16];vector<int>C{0};uint64_t cnt=0,nodes=0,cap=0;
unordered_set<string> masks;
void dfs(M X,M P){if(++nodes>cap)return;
    if(X.all()){
        ++cnt;
        int W[512]{};for(int x:C)W[x]=1;
        for(int b=256;b>0;b/=2)for(int i=0;i<512;i+=2*b)for(int j=i;j<i+b;j++){int x=W[j],y=W[j+b];W[j]=x+y;W[j+b]=x-y;}
        string m;for(int w:W)m+=char(w==0);
        masks.insert(m);
        return;
    }
    auto R=~X;
    M can;int best=17;
    for(int j=511;j>=0;j--)if(R[j]){
        auto tmp=P&touch[j];int k=tmp.count();
        if(k==0)return;
        if(k<best){best=k;can=tmp;if(k==1)break;}
    }
    for(size_t j=can._Find_first();j<512;j=can._Find_next(j)){
        C.push_back(j);dfs(X|sh[j],P&disj[j]);C.pop_back();
        if(nodes>cap)return;
    }
}
int main(int argc,char**argv){
    assert(argc==18);cap=stoull(argv[1]);for(int i=0;i<16;i++)B[i]=stoi(argv[i+2]);
    for(int j=0;j<512;j++)for(int b:B){sh[j].set(j^b);touch[j^b].set(j);}
    for(int a=0;a<512;a++)for(int b=0;b<512;b++)if((sh[a]&sh[b]).none())disj[a].set(b);
    dfs(sh[0],disj[0]);
    vector<string>M(masks.begin(),masks.end());sort(M.begin(),M.end());
    for(auto&m:M){for(int j=511;j>=0;j-=4){int k=0;for(int b=0;b<4;b++) k=(k<<1)|int(m[j-b]);cout<<"0123456789abcdef"[k];}cout<<"\n";}
    cerr<<"nodes "<<nodes<<" covers "<<cnt<<" unique "<<masks.size()<<" exhaustive "<<(nodes<=cap)<<"\n";
}
