#pragma once
#include <map>
#include <set>
#include <tuple>
using M=Mask<256>;
using Key=array<U,4>;
int lin(const auto& col,int x){
 int y=0;for(unsigned j=0;j<col.size();j++)if(x>>j&1)y^=col[j];return y;
}
vector<array<int,256>> getsyms(){
 array<int,16> f{};for(int z:B)f[z>>4]=z&15;
 auto pol=[&](int a,int b){return f[a]^f[b]^f[a^b];};
 vector<pair<int,int>> vars;
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)vars.push_back({i,j});
 // Express all output bits using 6 polar vectors and check linear compatibility.
 array<int,16> rule;rule.fill(-1);
 array<int,6> old{};
 for(int t=0;t<6;t++)old[t]=pol(1<<vars[t].first,1<<vars[t].second);
 for(int u=0;u<64;u++){int x=lin(old,u);if(rule[x]<0)rule[x]=u;}
 assert(find(rule.begin(),rule.end(),-1)==rule.end());
 vector<array<int,256>> out;
 for(int a=1;a<16;a++)for(int b=1;b<16;b++)for(int c=1;c<16;c++)for(int d=1;d<16;d++){
    array<int,4> g={a,b,c,d};
    set<int> img;for(int h=0;h<16;h++)img.insert(lin(g,h));if(img.size()!=16)continue;
    array<int,6> now{};for(int t=0;t<6;t++)now[t]=pol(g[vars[t].first],g[vars[t].second]);
    array<int,4> Q{};for(int j=0;j<4;j++)Q[j]=lin(now,rule[1<<j]);
    bool ok=true;
    for(int j=0;j<6;j++)if(lin(Q,old[j])!=now[j])ok=false;
    if(!ok)continue;
    for(int w=0;w<16;w++){
       array<int,8> A={};for(int j=0;j<4;j++){
          A[j+4]=(g[j]<<4) | (f[g[j]]^lin(Q,f[1<<j])^pol(w,g[j]));
          A[j]=Q[j];
       }
       array<int,256> T={};
       for(int t=1;t<256;t++)for(int j=0;j<8;j++)T[t]|=__builtin_parity(A[j]&t)<<j;
       out.push_back(T);
    }
 }
 return out;
}
M maskmap(M m,const array<int,256>& T){
 M out;while(m.any()){int x=m.take();m.del(x);out.add(T[x]);}return out;
}
