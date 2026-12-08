#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <utility>
#include <vector>
using namespace std;
int M[1024][1024],I[1024],F[1024];
int mul5(int x,int y){int v=0;while(y){if(y&1)v^=x;y>>=1;x=(x<<1)^((x&16)?37:0);}return v;}
int mul10(int x,int y){int a=x&31,b=x>>5,c=y&31,d=y>>5;int bd=mul5(b,d);return (mul5(a,c)^bd)|((mul5(a,d)^mul5(b,c)^bd)<<5);}
using P=pair<int,int>;
using T=array<int,3>;
P addQ(P p){auto [x,y]=p;if(x<0)return {0,1};if(!x)return {-1,-1};int u=I[x];return {u,M[M[y^1][u]][u]^u^1};}
bool ok(P p){auto [x,y]=p;return x<0 || (M[y][y]^M[x][y])==(M[M[x][x]][x]^1);}
int val(int i,T w){return M[i&31][w[0]]^M[(i>>5)&31][w[1]]^M[i>>10][w[2]];}
T fv(P p){auto [x,y]=p;if(x<0)return {0,1,0};if(!x)return {0,0,1};int x2=M[x][x];return {x2,M[x2][x],M[x][y^1]};}
T gv(P p){auto [x,y]=p;if(x<0)return {0,0,1};return {1,x,y};}
vector<P> split,inert,base;
vector<uint8_t> tabS(1<<20,0),tabI(1<<20,0),tabU(1<<15,0);
int code(int a,int b,int c,int d){return a|(b<<5)|(c<<10)|(d<<15);}
int shift(int z){return F[z];}
void tables(){
 for(int t=0;t<32;t++) {int t2=M[t][t],t3=M[t2][t];for(int a=0;a<32;a++)for(int b=0;b<32;b++)for(int c=0;c<32;c++)tabS[code(a,b,c,M[a][t3]^M[b][t2]^M[c][t])]++;
 for(int b=0;b<32;b++)for(int c=0;c<32;c++)tabU[(b<<5)|(c<<10)|(M[c][t3]^M[b][t])]++;}
 for(int b=0;b<32;b++)for(int c=0;c<32;c++)for(int d=0;d<32;d++)tabS[code(0,b,c,d)]++;
 for(int b=0;b<32;b++)for(int a=0;a<32;a++)tabU[(b<<5)|a]++;
 tabS[0]=255;tabU[0]=255;
 int un=0;for(int t=1;t<1024;t++)if(M[t][F[t]]==1){un++;int t2=M[t][t],t3=M[t2][t];
 for(int a=0;a<1024;a++)for(int b=0;b<1024;b++)if(!(M[a][t3]^M[b][t2]^M[F[b]][t]^F[a]))tabI[a|(b<<10)]++;
 }
 assert(un==33);tabI[0]=255;
}
int dot(int v,T t){return val(v,t);}
int main(int argc,char** argv){
 for(int x=0;x<1024;x++)for(int y=0;y<1024;y++){M[x][y]=mul10(x,y);if(M[x][y]==1)I[x]=y;}
 for(int x=0;x<1024;x++){int y=x;for(int i=0;i<5;i++)y=M[y][y];F[x]=y;assert((y==x)==(x<32));}
 split.push_back({-1,-1});base.push_back({-1,-1});
 for(int x=0;x<1024;x++)for(int y=0;y<1024;y++)if(ok({x,y})){
  P p={x,y},q=addQ(p);assert(ok(q));assert(addQ(q)==p);
  if(x<32&&y<32){base.push_back(p);if(p<q)split.push_back(p);}
  else if(P(F[x],F[y])==q&&p<q)inert.push_back(p);
 }
 assert(split.size()==22&&inert.size()==22&&base.size()==44);
 tables();cerr<<"tables ready\n";
 bool onlyU=argc>1&&string(argv[1])=="u",onlyS=argc>1&&string(argv[1])=="s";
 uint64_t cand=0,invalid=0,good=0;int hi=0;array<uint64_t,133> hist{};
 if(!onlyU){
  using V=array<uint32_t,44>;
  vector<V>A(32768),B(32768);
  for(int i=0;i<32768;i++)for(int j=0;j<22;j++){
    P p=split[j],q=addQ(p);
    A[i][j]=code(val(i,fv(p)),0,0,val(i,fv(q)));
    B[i][j]=code(0,val(i,gv(p)),val(i,gv(q)),0);
    A[i][22+j]=val(i,fv(inert[j]));
    B[i][22+j]=val(i,gv(inert[j]))<<10;
  }
  for(int f=0;f<32768;f++){
   if(f && ((f&31)?(f&31):((f&992)?((f>>5)&31):(f>>10)))!=1)continue;
   for(int g=f?0:1;g<32768;g++){
    if(!f&&((g&31)?(g&31):((g&992)?((g>>5)&31):(g>>10)))!=1)continue;
    cand++; int n=0; bool valid=true;
    for(int j=0;j<44;j++){int t=(j<22?tabS:tabI)[A[f][j]|B[g][j]];if(t==255){valid=false;break;}n+=t;}
    if(!valid){invalid++;continue;}
    hi=max(hi,n);hist[n]++;
    if(n==72){cout<<"stable "<<f<<" "<<g<<" "<<n<<"\n";good++;}
   }
  }
  cerr<<"stable candidates "<<cand<<" invalid "<<invalid<<" hits "<<good<<" max "<<hi<<"\n";
  for(int i=0;i<=hi;i++){if(hist[i])cerr<<i<<":"<<hist[i]<<" ";}cerr<<"\n";
 }
 if(!onlyS){
  cand=invalid=good=0;hi=0;hist.fill(0);
  using V=array<uint16_t,44>;vector<V>A(32768),B(1024);
  for(int j=0;j<44;j++){
   P p=base[j];T g=gv(p);int t=1;
   for(int f=0;f<32768;f++)A[f][j]=(t<<10)|val(f,g);
   for(int b=0;b<1024;b++)B[b][j]=(p.first<0?(b>>5):val(b,{1,p.first,0}))<<5;
  }
  for(int b=0;b<1024;b++)for(int f=0;f<32768;f++){
   cand++;int n=0;bool valid=true;
   for(int j=0;j<44;j++){int t=tabU[A[f][j]|B[b][j]];if(t==255){valid=false;break;}n+=t;}
   if(!valid){invalid++;continue;}hi=max(hi,n);hist[n]++;
   if(n==72){cout<<"unstable "<<f<<" "<<b<<" "<<n<<"\n";good++;}
  }
  cerr<<"unstable candidates "<<cand<<" invalid "<<invalid<<" hits "<<good<<" max "<<hi<<"\n";
  for(int i=0;i<=hi;i++){if(hist[i])cerr<<i<<":"<<hist[i]<<" ";}cerr<<"\n";
 }
}
