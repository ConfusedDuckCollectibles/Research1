#include <array>
#include <functional>
#include <iostream>
#include <set>
#include <tuple>
#include <vector>
#include <cmath>
using namespace std;
using V=array<int,5>;
using P=array<int,12>; // two base counts and two five-component fiber counts
using VV=pair<V,V>;
vector<VV> options[4]={
 {{{1,1,2,0,0},{3,1,2,4,12}},{{3,1,2,4,12},{3,1,2,4,12}}},
 {{{0,0,1,0,0},{2,2,3,4,12}},{{0,2,3,0,0},{2,2,3,4,12}},{{2,0,1,0,0},{2,2,3,4,12}},{{2,2,3,4,12},{2,2,3,4,12}}},
 {{{2,0,1,0,0},{2,2,1,4,8}},{{2,2,1,4,8},{2,2,1,4,8}}},
 {{{1,1,2,0,0},{1,1,2,2,6}},{{1,1,2,2,6},{1,1,2,2,6}}}
};
set<P> bprofiles(array<int,4> ns) {
 set<P> pool{{}};
 for(int type=0;type<4;++type){
  vector<VV> opts=options[type];
  if(type==2 && ns[type]==1)opts.erase(opts.begin());
  set<P> one;
  function<void(int,P)> rec=[&](int remaining,P cur){
   if(remaining==0 || remaining>=3) one.insert(cur);
   if(remaining>=1)for(auto [v,z]:opts){
    P n=cur;n[0]++;n[1]++;
    for(int j=0;j<5;j++){n[j+2]+=v[j];n[j+7]+=z[j];}
    rec(remaining-1,n);
   }
   if(remaining>=2)for(auto [v,z]:opts){
    P n=cur;n[1]+=2;
    for(int j=0;j<5;j++)n[j+7]+=2*v[j];
    rec(remaining-2,n);
   }
  };
  rec(ns[type],{});
  set<P> output;
  for(auto p:pool)for(auto o:one){
   for(int j=0;j<12;j++)o[j]+=p[j];
   output.insert(o);
  }
  pool=move(output);
 }
 return pool;
}
vector<int> allowed[9][161];
void build(){
 for(int k=0;k<=8;k++)for(int s=-10*k;s<=10*k;s++)for(int t=-50*k;t<=50*k;t++){
  if((s-t)%2)continue;
  if(k==0){if(s||t)continue;}
  else if(k==1){if(t!=s*s-50)continue;}
  else if(k==2){
   int delta=2*(t+100)-s*s;
   if(delta<0 || delta>(20-abs(s))*(20-abs(s)))continue;
  } else if(k*(t+50*k)<s*s)continue;
  allowed[k][s+80].push_back(t);
 }
}
tuple<int,long long,set<pair<int,int>>> go(array<int,4> ns){
 auto [d,e,f,g]=ns;
 int kw=(d+g)/2,kr=kw+f,kq=(8+d-g)/2;
 auto pool=bprofiles(ns);
 long long count=0;
 set<pair<int,int>> patterns;
 for(const auto& p:pool){
  const int n=32-p[0],C=72-p[2],N=640-p[1],CC=440-p[7];
  for(int a=0;4*a<=C && a<=n;a++)
  for(int b=0;4*a+2*b<=C && a+b<=n;b++){
   int l=C-4*a-2*b; // class order id, transposition, double transposition, 3, 4
   for(int c=0;c<=n-a-b-l;c++){
    int m=n-a-b-c-l;
    int W=p[3]+2*(a+c+l),R=p[4]+3*(a+c)+b+m,D=p[5]+8*a+2*l,Z=p[6]+24*a;
    int w1=32-W,r1=32-R,t1=W+40-D;
    if(abs(w1)>10*kw||abs(r1)>10*kr||abs(t1)>10*kq)continue;
    for(int w2:allowed[kw][w1+80]){
     int WW=640-w2;
     if(WW<W || (WW-W)%2 || (WW-p[8])%2)continue;
     int even=(WW-p[8])/2;
     if(even<0||even>N)continue;
     for(int r2:allowed[kr][r1+80]){
      int rr=640-r2;
      int k=rr-(N-even)-p[9];
      if(k<0||k%3)continue;
      int ac=k/3, ll=even-ac;
      if(ll<l||(ll-l)%2)continue;
      for(int t2:allowed[kq][t1+80]){
       int DD=WW-200-t2;
       int v=DD-2*ll-p[10];
       if(v<0||v%8)continue;
       int aa=v/8, cc=ac-aa;
       if(aa<a+b+c||(aa-a-b-c)%2||cc<m||(cc-m)%2)continue;
       int tern=CC-4*aa-ll;
       if(tern<0||tern%4)continue;
       int bb=tern/2, mm=N-even-bb;
       if(mm<0||mm%2)continue;
       int ZZ=p[11]+24*aa;
       if(ZZ<Z||(ZZ-Z)%2)continue;
       count++;patterns.insert({p[0],p[1]});
       if(d>=4)return {int(pool.size()),1,{}}; // feasibility only for larger searches
      }
     }
    }
   }
  }
 }
 return {int(pool.size()),count,patterns};
}
int main(){
 build();
 for(int d=0;d<=8;d++)for(int e=0;e<=4;e++)for(int f=0;f<=4;f++)for(int g=0;g<=2;g++){
  if(d+2*e+2*f+3*g!=8 || (d+g)%2)continue;
  auto [p,c,a]=go({d,e,f,g});
  cout<<d<<' '<<e<<' '<<f<<' '<<g<<" : "<<p<<' '<<c<<" :";
  for(auto [i,j]:a)cout<<' '<<i<<','<<j;
  cout<<endl;
 }
}
