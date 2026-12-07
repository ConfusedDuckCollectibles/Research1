#include <algorithm>
#include <array>
#include <cassert>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
using u64=uint64_t;
int p;
int md(long long x){return (x%p+p)%p;}
int inv(int x){ for(int a=1;a<p;++a) if(md(1LL*a*x)==1)return a; abort();}
bool coprime(vector<int> u,vector<int> v) {
 while(!v.empty()){
  int fac=inv(v.back());
  while(u.size()>=v.size()){
   size_t d=u.size()-v.size();int h=md(1LL*u.back()*fac);
   for(size_t i=0;i<v.size();++i)u[d+i]=md(u[d+i]-1LL*h*v[i]);
   while(!u.empty()&&!u.back())u.pop_back();
  }
  swap(u,v);
 }
 return u.size()==1;
}
struct Bits{
 vector<u64> neg,valid;
 Bits(int n):neg(n),valid(n){}
 void set(int k,int v){if(!v)return;valid[k>>6]|=1ULL<<(k%64);if(v<0)neg[k>>6]|=1ULL<<(k%64);}
};
struct E {int a,b,s; vector<int> val; Bits bits; E(int a,int b,int s,vector<int> v,int N):a(a),b(b),s(s),val(v),bits(N){for(int j=0;j<p;++j)bits.set(j,v[j]);}};
int main(int argc,char**argv){
 assert(argc==4);p=atoi(argv[1]);int floor=atoi(argv[2]),stop=atoi(argv[3]);
 assert(p>3&&p<20000);
 vector<int> ch(p,-1);ch[0]=0;for(int j=1;j<p;++j)ch[j*j%p]=1;
 vector<bool> seen(p*p);vector<E> es;
 int words=(p+63)/64;
 for(int a=0;a<p;a++)for(int b=0;b<p;b++){
  if(seen[a*p+b]||md(4LL*a*a*a+27LL*b*b)==0)continue;
  for(int u=1;u<p;u++){int v=u*u%p,w=v*v%p;seen[(a*w%p)*p+(b*w%p)*v%p]=true;}
  vector<int> val(p);int score=0;
  for(int x=0;x<p;++x)score+=val[x]=ch[md(1LL*x*x*x+1LL*a*x+b)];
  if(score>=floor)es.emplace_back(a,b,score,val,words);
 }
 int best=0;
 for(const E& B:es)for(int k=1;k<p;k++){
  Bits slide((2*p+63)/64+1);
  for(int i=0;i<2*p;++i)slide.set(i,B.val[k*(i%p)%p]);
  int inf=1+ch[k];
  for(const E& A:es)for(int offset=0;offset<p;++offset){
   int s=p+A.s+B.s+inf;
   int q=offset>>6,r=offset%64;
   const auto get=[&](const vector<u64>& a,int j)->u64 {
    return r ? (a[j+q]>>r)|(a[j+q+1]<<(64-r)):a[j+q];
   };
   for(int j=0;j<words;++j){
    u64 valid=A.bits.valid[j]&get(slide.valid,j);
    s+=popcount(valid)-2*popcount(valid&(A.bits.neg[j]^get(slide.neg,j)));
   }
   if(s<=best)continue;
   int t=k*offset%p;
   if(!coprime({A.b,A.a,0,1},{md(1LL*t*t*t+1LL*B.a*t+B.b),md(3LL*k*t*t+1LL*B.a*k),md(3LL*k*k*t),md(1LL*k*k*k)}))continue;
   int check=inf;for(int x=0;x<p;++x)check+=(1+A.val[x])*(1+B.val[(k*x+t)%p]);assert(s==check);
   best=s;printf("%d %d %d %d %d %d %d %d %d\n",s,A.a,A.b,B.a,B.b,k,t,A.s,B.s);fflush(stdout);
   if(s>=stop)return 0;
  }
 }
}
