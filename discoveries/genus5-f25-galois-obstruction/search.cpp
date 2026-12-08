#include <bits/stdc++.h>
using namespace std;
using U=uint32_t;
const int Q=25,N=26;
const U full=(1u<<N)-1;
int add(int x,int y){return (x%5+y%5)%5+5*((x/5+y/5)%5);}
int mul(int x,int y){return (x%5*(y%5)+2*(x/5)*(y/5))%5+5*((x%5*(y/5)+x/5*(y%5))%5);}
int neg(int x){return ((5-x%5)%5)+5*((5-x/5)%5);}
struct Signs{
 U z=0,m=0;
 int sum()const{return N-popcount(z)-2*popcount(m&~z);}
 Signs operator*(Signs b)const{return {z|b.z,m^b.m};}
};
int chi[Q];Signs line[N],sub[1<<13],sup[1<<13];
vector<Signs> quad;
vector<pair<int,int>> polynomials;
Signs mask(U x){return sub[x&8191]*sup[x>>13];}
Signs plusp(U x,vector<int> v){auto m=mask(x);for(int i:v)m=m*quad[i];return m;}
struct Pair {U x;int i;};
template<class F>void fixed(int len,F f){
 for(U b=(1u<<len)-1;b<=full;){
  f(b);
  U lo=b&-b,r=b+lo;b=(((r^b)>>2)/lo)|r;
 }
}
template<class F>void subs(U b,int n,F f){for(U c=b;c;c=(c-1)&b)if(popcount(c)==n)f(c);}
uint64_t tested[6]{},hits[6]{};int mx[6]{};
int combine(Signs a,Signs b,Signs c){
 int s=a.sum(),t=b.sum(),u=c.sum();
 return 26+max({s+t+u,s-t-u,-s+t-u,-s-t+u});
}
void check(int idx, Signs a,Signs b,Signs c,U u,U v,U w,int i=-1,int j=-1,int k=-1,int l=-1){
 ++tested[idx];
 int n=combine(a,b,c);
 mx[idx]=max(mx[idx],n);
 if(n>=72){
  ++hits[idx]; cout<<"HIT "<<idx<<' '<<n<<" rational "<<u<<' '<<v<<' '<<w<<" quadratics "<<i<<' '<<j<<' '<<k<<' '<<l<<'\n';
 }
}
int main(){
 fill(chi,chi+Q,-1);chi[0]=0;for(int i=1;i<Q;i++)chi[mul(i,i)]=1;
 for(int a=0;a<N;a++){
  line[a].z=1u<<a;
  if(a<Q)for(int x=0;x<Q;x++)if(chi[add(x,neg(a))]<0)line[a].m|=1u<<x;
 }
 for(U b=1;b<8192;b++){
  int i=countr_zero(b);U v=b&(b-1);
  sub[b]=sub[v]*line[i];sup[b]=sup[v]*line[i+13];
 }
 for(int a=0;a<Q;a++)for(int b=0;b<Q;b++){
  Signs s;
  for(int x=0;x<Q;x++){
   int z=chi[add(mul(x,x),add(mul(a,x),b))];
   if(!z)s.z|=1u<<x;if(z<0)s.m|=1u<<x;
  }
  if(!s.z){quad.push_back(s);polynomials.push_back({a,b});}
 }
 assert(quad.size()==300);
 vector<U> max6,max8;
 fixed(6,[&](U b){if(abs(mask(b).sum())==20)max6.push_back(b);});
 fixed(8,[&](U b){if(abs(mask(b).sum())==30)max8.push_back(b);});
 vector<Pair> pairs;
 fixed(2,[&](U b){pairs.push_back({b,-1});});
 for(int i=0;i<(int)quad.size();i++)pairs.push_back({0,i});
 auto psg=[&](Pair p){return p.i<0?mask(p.x):quad[p.i];};

 // (0,2,6) with maximal genus 3; and (0,4,4) with maximal genus 3.
 for(U b:max8){
  subs(b,2,[&](U c){check(0,mask(c),mask(b^c),mask(b),c,b^c,0);});
  subs(b,4,[&](U c){if(c<(b^c))check(2,mask(c),mask(b^c),mask(b),c,b^c,0);});
 }
 // (0,2,6) with maximal genus 2, and (2,2,4) always with one maximal genus 2.
 for(U b:max6){
  for(auto p:pairs)if(!(p.x&b)){
   auto x=psg(p), y=mask(b);
   check(1,x,y,x*y,p.x,b,0,p.i);
   subs(b,2,[&](U c){
    auto v=mask(c),w=mask(b^c);
    check(4,v*x,v*w,x*w,c,p.x,b^c,p.i);
   });
  }
 }
 // Disjoint maximal elliptic branch sets in (0,4,4) if genus 3 is not maximal.
 struct Ell {U b;int p,q;Signs f;};
 vector<Ell> es;
 fixed(4,[&](U b){auto f=mask(b);if(abs(f.sum())==10)es.push_back({b,-1,-1,f});});
 const auto max4r=es.size();
 for(int i=0;i<300;i++)for(int j=0;j<i;j++){
  auto f=quad[i]*quad[j];if(abs(f.sum())==10)es.push_back({0,i,j,f});
 }
 for(unsigned j=0;j<es.size();j++)for(unsigned i=0;i<j;i++){
  auto [b,p,q,f]=es[i];auto [c,r,s,g]=es[j];
  if(b&c)continue;
  if(p>=0&&r>=0&&(p==r||p==s||q==r||q==s))continue;
  check(3,f,g,f*g,b,c,0,p,q,r,s);
 }
 cout<<"maximal branch sets: genus2 "<<max6.size()<<", genus3 "<<max8.size()<<", elliptic split "<<max4r<<", elliptic two pairs "<<es.size()-max4r<<'\n';
 for(int i=0;i<5;i++)cout<<i<<' '<<tested[i]<<' '<<mx[i]<<' '<<hits[i]<<'\n';
}
