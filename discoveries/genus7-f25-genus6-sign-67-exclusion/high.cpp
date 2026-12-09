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
struct Tot { uint64_t match[6]{},valid[6]{}; };
struct Scan{
 Tot result{};
 B4 b;
 const Key &z;
 int ds[20][25]{};
 int rem[20][25]{};
 unsigned char vtab[20][6][25]{};
 unsigned char change[6][3][25]{};
 int opts[6][25]{},size[6]{};
 A6 a{};
 uint8_t checkid[3]{};
 uint32_t allow[3][6][25]{};
 uint32_t last[6]{};
 uint32_t exact[6]{};
 Scan(const Task& t):b(t.b),z(*t.p){
  auto calc=[&](int i,int val){
   auto [x,y]=xy[i];
   if(!y)return int(k.def[val]);
   int h=k.M[y][eval<4>(b,x)];
   return k.def[k.A[val][h]]+k.def[k.sub(val,h)];
  };
  for(int h=0;h<6;h++){
    for(int val=0;val<25;val++){
       ds[h][val]=calc(t.ix[h],val);
       if(ds[h][val]<=5)opts[h][size[h]++]=val;
    }
    sort(opts[h],opts[h]+size[h],[&](int a,int b){return ds[h][a]<ds[h][b];});
  }
  for(int j=0;j<(int)z.test.size();j++)for(int a=0;a<25;a++)rem[j][a]=calc(z.test[j],a);
  int id=0;
  for(int i=0;i<(int)z.test.size()&&id<3;i++){
    auto [x,y]=xy[z.test[i]];
    if(y&&eval<4>(b,x))checkid[id++]=i;
  }
  for(int i=0;id<3;i++)checkid[id++]=i; // if B=0, all initial ids are empty
  for(int j=0;j<(int)z.test.size();j++)for(int h=0;h<6;h++)
    for(int v=0;v<25;v++)vtab[j][h][v]=k.M[z.mul[j][h]][v];
  for(int h=0;h<6;h++)for(int e=0;e<3;e++)for(int v=0;v<25;v++)change[h][e][v]=vtab[checkid[e]][h][v];
  for(int c=0;c<=5;c++)for(int a=0;a<25;a++){
   if(ds[5][a]<=c)last[c]|=1u<<a;
   if(ds[5][a]==c)exact[c]|=1u<<a;
   for(int h=0;h<3;h++)for(int b=0;b<25;b++)
    if(rem[checkid[h]][k.A[a][change[5][h][b]]]<=c)allow[h][c][a]|=1u<<b;
  }
 }
 void tail(int cost){
  for(int j=0;j<(int)z.test.size();j++){
   if(j==checkid[0]||j==checkid[1]||j==checkid[2])continue;
   int q=0;
   for(int h=0;h<6;h++)q=k.A[q][vtab[j][h][a[h]]];
   cost+=rem[j][q];if(cost>5)return;
  }
  int l=0;
  for(int h=0;h<6;h++)l=k.A[l][k.M[z.poly[5][h]][a[h]]];
  cost+=k.def[l]; if(cost>5)return;
  A6 coeff{};
  for(int j=0;j<6;j++)for(int h=0;h<6;h++)coeff[j]=k.A[coeff[j]][k.M[z.poly[j][h]][a[h]]];
  assert(coeff[5]==l);
  if(cost!=5)return;
  result.match[cost]++;
  if(smooth10(coeff,b)){
   result.valid[cost]++;
   #pragma omp critical
   {
    cout<<"candidate N "<<72-cost<<" A";
    for(int t:coeff)cout<<" "<<t;
    cout<<" B";for(int t:b)cout<<" "<<t;cout<<endl;
   }
  }
 }
 template<int H> void visit(int cost,int u,int v,int w){
  if constexpr(H==5){
   int b=5-cost;
   uint32_t m=last[b]&allow[0][b][u]&allow[1][b][v]&allow[2][b][w];
   while(m){
    int a0=__builtin_ctz(m);m&=m-1;
    int c=cost+ds[5][a0]+rem[checkid[0]][k.A[u][change[5][0][a0]]];
    if(c>5)continue;
    c+=rem[checkid[1]][k.A[v][change[5][1][a0]]];if(c>5)continue;
    c+=rem[checkid[2]][k.A[w][change[5][2][a0]]];if(c>5)continue;
    a[5]=a0;tail(c);
   }
  } else for(int i=0;i<size[H];i++){
   int a0=opts[H][i],c=cost+ds[H][a0]; if(c>5)break;
   a[H]=a0;
   visit<H+1>(c,k.A[u][change[H][0][a0]],k.A[v][change[H][1][a0]],k.A[w][change[H][2][a0]]);
  }
 }
};
int main(){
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
  A6 a;int h=0;
  for(int i=0;i<(int)xy.size()&&h<6;i++) if(xy[i].second && (b==B4{}||eval<4>(b,xy[i].first)))a[h++]=i;
  assert(h==6);
  if(!cache.count(a))cache[a]=build(a);
  tasks.push_back({b,a,&cache.at(a)});
 }
 uint64_t m=0,v=0;
 unsigned lim=tasks.size();
#ifdef BENCH
 lim=BENCH;
#endif
 #pragma omp parallel for schedule(dynamic,16) reduction(+:m,v)
 for(unsigned i=0;i<lim;i++){
  Scan s(tasks[i]);s.visit<0>(0,0,0,0);
  m+=s.result.match[5];v+=s.result.valid[5];
 }
 cout<<"tasks "<<lim<<" frames "<<cache.size()<<" raw "<<m<<" smooth "<<v<<"\n";
}
