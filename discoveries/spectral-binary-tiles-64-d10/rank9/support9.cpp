#include <bits/stdc++.h>
using namespace std;using U=uint64_t;
constexpr int N=512;
int kernelrows[6],corebasis[16],orth[N],cutoff=0;
long long seen=0,yes=0,no=0,uncertain=0,subyes=0;
int currid=0,writepositive=0,gfN=0,subnodes=0;
bool goods[N];
array<int,32> sub;
bool extend(int len,int last){
    if(len==32)return true;
    if(++subnodes>256)return false;
    for(int x=last+1;x<N;x++){
        bool good=true;
        for(int i=0;i<len;i++)if((sub[i]^x)<x||!goods[sub[i]^x]){good=false;break;}
        if(good){for(int j=0;j<len;j++)sub[len+j]=sub[j]^x;
            if(extend(len*2,x))return true;}
    }
    return false;
}
using M=array<U,8>;
M graph[N];int clnodes;
vector<int>spectrum;
int pop(M const&a){int r=0;for(U x:a)r+=__builtin_popcountll(x);return r;}
int first(M const&a){for(int j=0;j<8;j++)if(a[j])return j*64+__builtin_ctzll(a[j]);return -1;}
M band(M a,M const&b){for(int j=0;j<8;j++)a[j]&=b[j];return a;}
void rm(M&a,int j){a[j>>6]&=~(1ULL<<(j&63));}
bool clique(M P){
    if(spectrum.size()==32)return true;
    if(++clnodes>cutoff)throw 1;
    if(pop(P)+spectrum.size()<32)return false;
    int seq[N],col[N],p=0,k=0;
    for(M l=P;first(l)>=0;){
        M b=l;++k;for(int v;(v=first(b))>=0;){seq[p]=v;col[p++]=k;rm(l,v);rm(b,v);for(int j=0;j<8;j++)b[j]&=~graph[v][j];}
    }
    while(p){--p;
        if(col[p]+spectrum.size()<32)return false;
        int v=seq[p];spectrum.push_back(v);if(clique(band(P,graph[v])))return true;spectrum.pop_back();rm(P,v);
    }
    return false;
}
int solve(){
    subnodes=0;sub[0]=0;
    if(extend(1,0)){++subyes;spectrum.assign(sub.begin(),sub.end());return 1;}
    if(cutoff<=0)return -1;
    vector<int> pos;
    for(int x=1;x<N;x++)if(goods[x])pos.push_back(x);
    for(int v=0;v<N;v++){graph[v]={};for(int x:pos){int y=v^x;graph[v][y>>6]|=1ULL<<(y&63);}}
    clnodes=0;spectrum={0};
    try{return clique(graph[0])?1:0;}catch(int){return -1;}
}
void check(){
    ++seen;
    int row[6];copy(kernelrows,kernelrows+6,row);
    int d=0;int pivmask=0;
    for(int i=0;i<15;i++){
        int j=d;while(j<6&&!(row[j]>>i&1))++j;
        if(j==6)continue;
        swap(row[j],row[d]);
        for(int k=0;k<6;k++)if(k!=d&&(row[k]>>i&1))row[k]^=row[d];
        pivmask|=1<<i;++d;
    }
    assert(d==6);
    int n=1;orth[0]=0;
    for(int i=0;i<15;i++)if(!(pivmask>>i&1)){
        int w=1<<i;
        for(int a:row)if(a>>i&1)w^=a&-a;
        for(int j=0;j<n;j++)orth[n+j]=orth[j]^w;n*=2;
    }
    assert(n==N);
    for(int i=0;i<N;i++)goods[i]=__builtin_popcount(orth[i])!=8;
    int res=solve();
    if(res==1){
        ++yes;
        assert(spectrum.size()==32);
        U seenSpec[8]{};
        for(int x:spectrum){assert(x>=0&&x<N);assert(!(seenSpec[x>>6]>>(x&63)&1));seenSpec[x>>6]|=1ULL<<(x&63);}
        for(int i=0;i<32;i++)for(int j=0;j<i;j++)assert(__builtin_popcount(orth[spectrum[i]]^orth[spectrum[j]])!=8);
    }else if(!res)++no;else ++uncertain;
    if(res<=0||writepositive){
        cout<<currid<<" "<<gfN<<" "<<res;
        for(int v:kernelrows)cout<<" "<<v;
        if(res==1)for(int v:spectrum)cout<<" "<<orth[v];
        cout<<"\n";
    }
}
int gs[6];
void rref(int k,int f,int mask){
    if(k<6){for(int j=f;j<=gfN-6+k;j++){gs[k]=1<<j;rref(k+1,j+1,mask|(1<<j));}return;}
    auto km=[&](int in){int z=0;for(;in;in&=in-1)z^=corebasis[__builtin_ctz(in)];return z;};
    for(int j=0;j<6;j++)kernelrows[j]=km(gs[j]);
    vector<pair<int,int>>fr;
    for(int j=0;j<6;j++)for(int i=__builtin_ctz(gs[j])+1;i<gfN;i++)if(!(mask>>i&1))fr.push_back({j,i});
    int prev=0;
    for(int k=0;k<(1<<fr.size());k++){
        int g=k^(k>>1),diff=g^prev;
        if(diff){auto[j,i]=fr[__builtin_ctz(diff)];kernelrows[j]^=corebasis[i];}
        check();prev=g;
    }
}
int main(int argc,char**argv){
    int dm=stoi(argv[1]);cutoff=stoi(argv[2]);if(argc>3)writepositive=stoi(argv[3]);
    int wanted=argc>4?stoi(argv[4]):-1;
    int dimmin=argc>5?stoi(argv[5]):0;
    string l;ifstream f("kernels-direct.txt");
    cout<<"# case line kernel_dimension result K_basis [spectrum]\n";
    while(getline(f,l)){
        istringstream in(l);int span;in>>currid>>gfN>>span;
        if(gfN!=dm||(wanted>=0&&currid!=wanted)||span<dimmin)continue;
        int piv[15]{},k=0;
        for(int v;in>>v;){while(v){int j=31-__builtin_clz(v);if(!piv[j]){piv[j]=v;corebasis[k++]=v;break;}v^=piv[j];}}
        assert(k==gfN);
        rref(0,0,0);
        if(seen<5000||currid%10==0||gfN>=8)cerr<<currid<<" d="<<gfN<<" spanC="<<span<<" seen="<<seen<<" yes="<<yes<<" no="<<no<<" uncert="<<uncertain<<" sub="<<subyes<<"\n";
    }
    cerr<<"FINAL "<<dm<<" seen="<<seen<<" yes="<<yes<<" no="<<no<<" uncert="<<uncertain<<" subgroup="<<subyes<<"\n";
}
