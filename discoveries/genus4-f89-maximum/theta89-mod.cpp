// Finite evaluation of separated elliptic theta nulls, keeping all algebraic sign choices.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
constexpr int p=89,k=8;
constexpr uint64_t Q=89ULL*89*89*89*89*89*89*89;
int mod(int n){return (n%p+p)%p;}
struct F{
 array<int,k> v{};
 F(int c=0){v[0]=mod(c);}
 F operator+(const F& B)const {F r;for(int i=0;i<k;i++)r.v[i]=(v[i]+B.v[i])%p;return r;}
 F operator-(const F& B)const {F r;for(int i=0;i<k;i++)r.v[i]=(p+v[i]-B.v[i])%p;return r;}
 F operator-()const{return F(0)-*this;}
 F operator*(const F& B)const{
  int c[2*k-1]={};
  for(int i=0;i<k;i++)for(int j=0;j<k;j++)c[i+j]+=v[i]*B.v[j];
  F r;for(int i=0;i<k;i++)r.v[i]=(c[i]+(i<k-1?3*c[i+k]:0))%p;return r;
 }
 bool operator==(const F& B)const{return v==B.v;}
 bool operator!=(const F& B)const{return v!=B.v;}
 void print() const{putchar('[');for(auto x:v)printf("%d,",x);putchar(']');}
};
F pw(F a,uint64_t b){F c=1;while(b){if(b&1)c=c*a;a=a*a;b>>=1;}return c;}
bool root(F a,F&r){
 if(a==F(0)){r=a;return true;}
 if(pw(a,(Q-1)/2)!=F(1))return false;
 auto u=Q-1;int s=0;while(!(u&1)){u>>=1;s++;}
 F f;f.v[1]=1;
 // The residue of t is a nonsquare for the irreducible binomial t^8=3.
 assert(pw(f,(Q-1)/2)==F(-1));
 F c=pw(f,u), x=pw(a,(u+1)/2),t=pw(a,u);
 while(t!=F(1)){
  int i=1;F y=t*t;for(;y!=F(1);i++)y=y*y;
  assert(i<s);
  F b=pw(c,1ULL<<(s-i-1));
  x=x*b;t=t*b*b;c=b*b;s=i;
 }
 assert(x*x==a);r=x;return true;
}
vector<F> roots(F a){
 F t;assert(root(a,t));
 if(t==F(0))return {t};
 return {t,-t};
}
vector<F> fourth(F a){vector<F> o;for(F r:roots(a))for(F s:roots(r))o.push_back(s);return o;}
constexpr int T[4][4]={{1,1,1,1},{1,0,2,3},{1,2,0,1},{1,3,1,3}};
struct Table{int phase,a[4],b[4];} L[16][16];
void prep(){
 for(int e=0;e<16;e++)for(int j=0;j<16;j++){
  auto&r=L[e][j];
  for(int i=0;i<4;i++)r.a[i]=((e>>i)&1)+2*((j>>i)&1);
  r.phase=0;
  for(int i=0;i<4;i++){
   r.b[i]=0;for(int k=0;k<4;k++){r.b[i]^=T[i][k]*((e>>k)&1)&1;r.phase+=r.a[i]*T[i][k]*r.a[k];}
   r.phase-=2*r.a[i]*r.b[i];
  }
 }
}
F schottky(F w,F theta0,F theta1,F theta2,F A,F C){
 F omega[16];omega[0]=1;for(int i=1;i<16;i++)omega[i]=omega[i-1]*w;
 F V[4][2]={{theta0,theta2},{A,omega[2]*C},{theta1,0},{A,omega[14]*C}};
 F null[16]{};
 for(int e=0;e<16;e++)for(auto v:L[e]){
  F c=omega[v.phase&15];
  for(int k=0;k<4;k++)c=c*V[v.a[k]][v.b[k]];
  null[e]=null[e]+c;
 }
 F S=0,R=0;
 for(int e=0;e<16;e++){
  F c[16];for(int k=0;k<16;k++)c[k]=null[k]*null[k^e];
  // All 16 signed sums by a Walsh-Hadamard transform.
  for(int j=1;j<16;j*=2)for(int i=0;i<16;i++)if(!(i&j)){
    F x=c[i],y=c[i+j];c[i]=x+y;c[i+j]=x-y;
  }
  for(int d=0;d<16;d++){
   if(__builtin_popcount(e&d)&1){assert(c[d]==F(0));continue;}
   F q=c[d]*c[d];q=q*q;S=S+q;R=R+q*q;
  }
 }
 return F(16)*R-S*S;
}
int main(int argc,char **argv){
 prep();
 F t;t.v[1]=1;
 assert(pw(t,Q)==t && pw(t,(Q-1)/2)==F(-1));
 F w=pw(t,(Q-1)/16);assert(pw(w,8)==F(-1));
 const F half=45;
 long long total=0,zero=0;
 for(int h:{25,64}){
  F lam=3-2*h;
  for(F u:fourth(lam))for(F v:fourth(F(1)-lam)){
    for(F a:roots((F(1)+v*v)*half))for(F b:roots((F(1)-v*v)*half))
    for(F c:roots(v))for(F A:roots(u*half))for(F C:roots(u*v*half)){
      for(int e=1;e<16;e+=2){
       if(argc>=2&&e!=atoi(argv[1]))continue;
       F ans=schottky(pw(w,e),a,b,c,A,C);
       if(ans==F(0))zero++;
       ++total;
      }
    }
  }
 }
 printf("phase choices %lld, Schottky zero %lld, nonzero %lld\n",total,zero,total-zero);
}
