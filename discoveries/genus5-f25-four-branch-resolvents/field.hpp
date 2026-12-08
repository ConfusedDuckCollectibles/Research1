#include <array>
#include <algorithm>
#include <cassert>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using namespace std;
int D=2,AD[25][25],MU[25][25];
using I=long long;
void base() {
 for(int a=0;a<25;++a) for(int b=0;b<25;++b){
  AD[a][b]=(a%5+b%5)%5+5*((a/5+b/5)%5);
  MU[a][b]=(a%5*(b%5)+D*(a/5)*(b/5))%5+5*((a%5*(b/5)+(a/5)*(b%5))%5);
 }
}
struct Field {
 int n,q=1,A=1; vector<int> L,P,CUB;
 int add(int x,int y) const {
  int s=0,p=1;
  for(int i=0;i<n;++i){s+=p*AD[x%25][y%25];x/=25;y/=25;p*=25;}
  return s;
 }
 int slow(int x,int y) const {
  int z[7]={};
  for(int i=0;i<n;++i,x/=25){int v=y; for(int j=0;j<n;++j,v/=25) z[i+j]=AD[z[i+j]][MU[x%25][v%25]];}
  for(int i=2*n-2;i>=n;--i) z[i-n]=AD[z[i-n]][MU[z[i]][A]];
  int s=0;for(int i=n-1;i>=0;--i)s=25*s+z[i];return s;
 }
 int pw(int x,int k) const {int z=1;for(;k;k>>=1,x=slow(x,x))if(k&1)z=slow(z,x);return z;}
 Field(int n_):n(n_){
  for(int i=0;i<n;++i)q*=25;
  if(n>1){for(A=2;A<25;++A){int z=1;for(int i=0;i<24/(n==4?2:n);++i)z=MU[z][A];if(z!=1)break;}assert(A<25);}
  vector<int> div; int t=q-1;for(int d=2;d*d<=t;++d)if(t%d==0){div.push_back(d);while(!(t%d))t/=d;}
  if(t>1)div.push_back(t);
  int g=2;
  for(;g<q;++g){bool ok=true;for(int d:div)if(pw(g,(q-1)/d)==1){ok=false;break;}if(ok)break;}
  assert(g<q); L.assign(q,-1);P.resize(q-1);int z=1;
  for(int i=0;i<q-1;++i,z=slow(z,g)){assert(L[z]<0);L[z]=i;P[i]=z;}
  assert(z==1);
  CUB.assign(q,0);
  for(int a=0;a<q;++a)++CUB[slow(slow(a,a),a)];
 }
 int mul(int x,int y)const{return x&&y ? P[(L[x]+L[y])%(q-1)]:0;}
 int inv(int x)const{assert(x);return P[(q-1-L[x])%(q-1)];}
};
struct PT{int x,y;};
vector<PT> points(const Field& F,int A,int B){
 vector<PT> R;for(int x=0;x<F.q;++x){
  int v=F.add(F.add(F.mul(F.mul(x,x),x),F.mul(A,x)),B);
  if(v==0) R.push_back({x,0});
  else if(F.L[v]%2==0){int y=F.P[F.L[v]/2];R.push_back({x,y});R.push_back({x,F.mul(y,4)});}
 }return R;
}
int add(int a,int b){return AD[a][b];}
int m(int a,int b){return MU[a][b];}
int s(int a,int b){return add(a,m(4,b));}
I comb(int n,int k){I r=1;for(int i=1;i<=k;++i)r=r*(n+1-i)/i;return r;}
I power(I a,int n){I r=1;while(n--)r*=a;return r;}
