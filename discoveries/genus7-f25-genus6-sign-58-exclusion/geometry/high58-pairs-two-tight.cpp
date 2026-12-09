#include <array>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <cassert>
#include <vector>
#include <map>
#include <omp.h>
using namespace std;
#ifndef NS
#define NS 2
#endif
struct Field{
 unsigned char A[25][25], M[25][25],N[25],inv[25],def[25];
 Field(){
   for(int a=0;a<25;a++)for(int b=0;b<25;b++){
    A[a][b]=(a%5+b%5)%5+5*((a/5+b/5)%5);
    M[a][b]=(a%5*(b%5)+NS*(a/5)*(b/5))%5+5*((a%5*(b/5)+(a/5)*(b%5))%5);
    if(A[a][b]==0)N[a]=b;
    if(M[a][b]==1)inv[a]=b;
   }
   for(int a=0;a<25;a++)def[a]=2;
   for(int a=0;a<25;a++)def[M[a][a]]=0;
   def[0]=1;
 }
 int sub(int a,int b) const{return A[a][N[b]];}
} k;
#include "poly.hpp"
vector<pair<int,int>> xy;
using A6=array<int,6>;
using B4=array<int,4>;
struct Key{
 array<array<unsigned char,6>,20> mul{};
 array<array<unsigned char,6>,6> poly{};
 vector<int> test;
};
map<A6,Key> cache;
int eval(const Pol &p,int x){int v=0;for(int i=int(p.size())-1;i >=0;i--)v=k.A[k.M[v][x]][p[i]];return v;}
template<int N> int eval(const array<int,N>& p,int x){int v=0;for(int i=N-1;i>=0;i--)v=k.A[k.M[v][x]][p[i]];return v;}
Key build(const A6& ix){
 Key z;
 for(int i=0;i<(int)xy.size();i++)if(find(ix.begin(),ix.end(),i)==ix.end())z.test.push_back(i);
 for(int h=0;h<6;h++){
  Pol p{1};
  int value=1;
  for(int j=0;j<6;j++)if(h!=j){p=mulp(p,Pol{k.N[xy[ix[j]].first],1});value=k.M[value][k.sub(xy[ix[h]].first,xy[ix[j]].first)];}
  p=scale(p,k.inv[value]);
  assert(p.size()==6);
  for(int j=0;j<6;j++){z.poly[j][h]=p[j];assert(eval(p,xy[ix[j]].first)==int(j==h));}
  for(int j=0;j<(int)z.test.size();j++)z.mul[j][h]=eval(p,xy[z.test[j]].first);
 }
 return z;
}
bool smooth10(const A6 &a,const B4 &b){
 if(!a[5]&&!b[3])return false; // zero at O must have order at most 1
 Pol f=trim(Pol(a.begin(),a.end())),g=trim(Pol(b.begin(),b.end())),E{1,0,0,1};
 Pol d=gcdp(f,g);
 if(d.empty())return false;
 f=divp(f,d).first;
 g=divp(g,d).first;
 Pol h=addp(mulp(f,f),scale(mulp(E,mulp(g,g)),4));
 assert(!h.empty());
 return gcdp(d,deriv(d)).size()==1 && gcdp(d,E).size()==1 &&
        gcdp(d,h).size()==1 && gcdp(h,deriv(h)).size()==1;
}
struct Task { B4 b; A6 ix; const Key* p; };
struct Tot { uint64_t raw[8]{},valid[8]{}; };
constexpr int CUT=14;
#ifndef MAXBAD
#define MAXBAD 1
#endif
#ifndef MINBAD
#define MINBAD 0
#endif
#ifndef AUX
#define AUX 5
#endif
struct Scan{
 Tot result{};
 B4 b;
 const Key &z;
 // Encode (loss, nonsquare count) in separate digits of one sum.
 // A full evaluation sums at most 72 losses, so the low byte never carries.
 int ds[6][25]{},rem[20][25]{};
 unsigned char vtab[20][6][25]{}, change[6][AUX][25]{};
 int opts[6][25]{},size[6]{};
 A6 a{};
 int checkid[AUX]{};
 bool skip[20]{};
 uint32_t allow[AUX][CUT+1][MAXBAD+1][25]{};
 uint32_t last[CUT+1][MAXBAD+1]{};
 vector<uint32_t> joint;
 uint32_t lastz[3]{},allowz[AUX][3][25]{};
 vector<uint32_t> jointz;
 size_t zidx(int h,int z,int p,int q) const {return (((size_t(h)*3+z)*25+p)*25+q);}
 static int zcount(int c) {return (c&255)-2*(c>>8);}

 size_t pairidx(int h,int c,int d,int p,int q) const {return (((size_t(h)*9+c)*5+d)*25+p)*25+q;}
 static bool fits(int c){const int loss=c&255, inert=c>>8;return loss<=CUT&&inert<=MAXBAD&&loss-2*inert<=2;}
 Scan(const Task& t):b(t.b),z(*t.p){
  auto f=[](int v){return k.def[v]+(k.def[v]==2?256:0);};
  auto calc=[&](int i,int val){
   auto [x,y]=xy[i];
   if(!y)return f(val);
   int h=k.M[y][eval<4>(b,x)];
   return f(k.A[val][h])+f(k.sub(val,h));
  };
  for(int h=0;h<6;h++)
   for(int val=0;val<25;val++){
    ds[h][val]=calc(t.ix[h],val);
    if(fits(ds[h][val]))opts[h][size[h]++]=val;
   }
  for(int j=0;j<(int)z.test.size();j++)for(int a=0;a<25;a++)rem[j][a]=calc(z.test[j],a);
  int id=0;
  for(int i=0;i<(int)z.test.size()&&id<AUX;i++){
    auto [x,y]=xy[z.test[i]];
    if(y&&eval<4>(b,x)){checkid[id++]=i;skip[i]=true;}
  }
  for(int i=0;id<AUX;i++)if(!skip[i]){checkid[id++]=i;skip[i]=true;}
  for(int j=0;j<(int)z.test.size();j++)for(int h=0;h<6;h++)
    for(int v=0;v<25;v++)vtab[j][h][v]=k.M[z.mul[j][h]][v];
  for(int h=0;h<6;h++)for(int e=0;e<AUX;e++)for(int v=0;v<25;v++)change[h][e][v]=vtab[checkid[e]][h][v];
  for(int c=0;c<=CUT;c++)for(int d=0;d<=MAXBAD;d++)for(int a=0;a<25;a++){
   if((ds[5][a]&255)<=c&&(ds[5][a]>>8)<=d)last[c][d]|=1u<<a;
   for(int h=0;h<AUX;h++)for(int b=0;b<25;b++){
    int cost=rem[checkid[h]][k.A[a][change[5][h][b]]];
    if((cost&255)<=c&&(cost>>8)<=d)allow[h][c][d][a]|=1u<<b;
   }
  }
  for(int a=0;a<25;a++){
   for(int z=0;z<=2;z++){
    if(zcount(ds[5][a])<=z)lastz[z]|=1u<<a;
    for(int h=0;h<AUX;h++)for(int b=0;b<25;b++)
     if(zcount(rem[checkid[h]][k.A[a][change[5][h][b]]])<=z)allowz[h][z][a]|=1u<<b;
   }
  }
  jointz.resize((AUX/2)*3*25*25);
  joint.resize((AUX/2)*9*5*25*25);
  for(int h=0;h<AUX/2;h++){
   const int e=2*h,f=e+1;
   for(int v=0;v<25;v++)for(int w=0;w<25;w++){
    for(int b=0;b<25;b++){
     int c=rem[checkid[e]][k.A[v][change[5][e][b]]]+rem[checkid[f]][k.A[w][change[5][f][b]]];
     joint[pairidx(h,c&255,c>>8,v,w)]|=1u<<b;
     for(int z=zcount(c);z<=2;z++)jointz[zidx(h,z,v,w)]|=1u<<b;
    }
   }
   for(int c=0;c<=8;c++)for(int d=0;d<=4;d++){
    const auto at=pairidx(h,c,d,0,0);
    const auto a=pairidx(h,c?c-1:c,d,0,0);
    const auto b=pairidx(h,c,d?d-1:d,0,0);
    for(int t=0;t<625;t++)joint[at+t]|=joint[a+t]|joint[b+t];
   }
  }
 }
 void tail(int cost){
  for(int j=0;j<(int)z.test.size();j++){
   if(skip[j])continue;
   int q=0;
   for(int h=0;h<6;h++)q=k.A[q][vtab[j][h][a[h]]];
   cost+=rem[j][q];if(!fits(cost))return;
  }
  int l=0;
  for(int h=0;h<6;h++)l=k.A[l][k.M[z.poly[5][h]][a[h]]];
  cost+=k.def[l]+(k.def[l]==2?256:0);
  if((cost&255)!=CUT||!fits(cost)||(cost>>8)<MINBAD)return;
  A6 coeff{};
  for(int j=0;j<6;j++)for(int h=0;h<6;h++)coeff[j]=k.A[coeff[j]][k.M[z.poly[j][h]][a[h]]];
  assert(coeff[5]==l);
  int inert=cost>>8; assert(6<=inert&&inert<=7);
  result.raw[inert]++;
  if(smooth10(coeff,b)){
   result.valid[inert]++;
   #pragma omp critical
   {
    cout<<"candidate Z "<<(14-2*inert)<<" N 58 A";
    for(int t:coeff)cout<<" "<<t;
    cout<<" B";for(int t:b)cout<<" "<<t;cout<<'\n';
   }
  }
 }
 using Values=array<unsigned char,AUX>;
 template<int H> void visit(int cost,Values v){
  if constexpr(H==5){
   int b=CUT-(cost&255),d=MAXBAD-(cost>>8);
   const int z=2-zcount(cost);
   uint32_t m=last[b][d]&lastz[z];
   for(int h=0;h<AUX/2;h++)m&=jointz[zidx(h,z,v[2*h],v[2*h+1])];
   if constexpr(AUX%2)m&=allowz[AUX-1][z][v[AUX-1]];
   for(int h=0;h<AUX/2;h++)m&=joint[pairidx(h,min(b,8),min(d,4),v[2*h],v[2*h+1])];
   if constexpr(AUX%2)m&=allow[AUX-1][b][d][v[AUX-1]];
   while(m){
    int a0=__builtin_ctz(m);m&=m-1;
    int c=cost+ds[5][a0];
    for(int h=0;h<AUX;h++)c+=rem[checkid[h]][k.A[v[h]][change[5][h][a0]]];
    if(!fits(c))continue;
    a[5]=a0;tail(c);
   }
  } else for(int i=0;i<size[H];i++){
   int a0=opts[H][i],c=cost+ds[H][a0]; if(!fits(c))continue;
   a[H]=a0; Values w;
   for(int h=0;h<AUX;h++)w[h]=k.A[v[h]][change[H][h][a0]];
   visit<H+1>(c,w);
  }
 }
};
int powk(int x,int n){int p=1;while(n--)p=k.M[p][x];return p;}
B4 keyB(B4 b,int ns){
 B4 best=b;
 if(b==B4{})return b;
 for(int sigma:{1,5})for(int z=1;z<25;z++)if(powk(z,3)==1){
  B4 w{};
  for(int j=0;j<4;j++)w[j]=k.M[powk(b[j],sigma)][powk(z,j)];
  int lead=*find_if(w.rbegin(),w.rend(),[](int x){return x!=0;});
  int c=k.M[lead?k.inv[lead]:0][k.def[lead]==0?1:ns];
  assert(k.def[c]==0);
  for(int &x:w)x=k.M[x][c];
  best=min(best,w);
 }
 return best;
}
int main(int argc, char **argv){
 for(int x=0;x<25;x++)for(int y=0;y<25;y++)if(k.M[y][y]==k.A[k.M[k.M[x][x]][x]][1]){
  xy.emplace_back(x,y);break;
 }
 assert(xy.size()==19);
#ifdef REVERSE
 reverse(xy.begin(),xy.end());
#endif
 int ns=1;while(k.def[ns]==0)ns++;
 vector<B4> bs(1);
 for(int h=0,p=1;h<4;h++,p*=25)for(int c:{1,ns})for(int i=0;i<p;i++){
  B4 b{};b[h]=c;for(int j=0,n=i;j<h;j++,n/=25)b[j]=n%25;bs.push_back(b);
 }
 assert(bs.size()==32553);
 vector<Task> tasks;
 for(const auto& b:bs){
  if(b!=keyB(b,ns))continue;
  A6 a;int h=0;
  for(int i=0;i<(int)xy.size()&&h<6;i++) if(xy[i].second && (b==B4{}||eval<4>(b,xy[i].first)))a[h++]=i;
  assert(h==6);
  if(!cache.count(a))cache[a]=build(a);
  tasks.push_back({b,a,&cache.at(a)});
 }
 assert(tasks.size()==5601);
 uint64_t m[8]{},v[8]{};
 unsigned lo=0,lim=tasks.size();
 if(argc>1){
  assert(argc==3);
  lo=stoul(argv[1]);lim=stoul(argv[2]);
  assert(lo<lim&&lim<=tasks.size());
 }
#ifdef BENCH
 lim=BENCH;
#endif
 #pragma omp parallel for schedule(dynamic,16) reduction(+:m[:8],v[:8])
 for(unsigned i=lo;i<lim;i++){
  Scan s(tasks[i]);s.visit<0>(0,{});
  for(int b=6;b<=7;b++){m[b]+=s.result.raw[b];v[b]+=s.result.valid[b];}
 }
 for(int b=6;b<=7;b++) cout<<"z "<<(14-2*b)<<" tasks "<<(lim-lo)<<" frames "<<cache.size()<<" raw "<<m[b]<<" smooth "<<v[b]<<"\n";
}
