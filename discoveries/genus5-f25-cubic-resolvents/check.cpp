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
  int z[5]={};
  for(int i=0;i<n;++i,x/=25){int v=y; for(int j=0;j<n;++j,v/=25) z[i+j]=AD[z[i+j]][MU[x%25][v%25]];}
  for(int i=2*n-2;i>=n;--i) z[i-n]=AD[z[i-n]][MU[z[i]][A]];
  int s=0;for(int i=n-1;i>=0;--i)s=25*s+z[i];return s;
 }
 int pw(int x,int k) const {int z=1;for(;k;k>>=1,x=slow(x,x))if(k&1)z=slow(z,x);return z;}
 Field(int n_):n(n_){
  for(int i=0;i<n;++i)q*=25;
  if(n>1){for(A=2;A<25;++A){int z=1;for(int i=0;i<24/n;++i)z=MU[z][A];if(z!=1)break;}assert(A<25);}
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
int disc(int a,int b,int c) {
 // x^3+a x^2+b x+c
 return add(add(s(m(m(a,a),m(b,b)),m(4,m(m(b,b),b))),s(0,m(4,m(m(m(a,a),a),c)))),add(s(0,m(2,m(c,c))),m(3,m(m(a,b),c))));
}
struct Line{int a,b,c,g;array<int,3> N;};
array<int,3> hist(const Field& F, const vector<PT>& pts,const Line& L, int twist) {
 int a=L.a,b=L.b,c=L.c;
 int score=0,ram=0;
 for(auto [x,y]:pts){int w=F.add(F.add(a,F.mul(b,x)),F.mul(c,y));
  #ifdef DIRECT
  score+=F.CUB[F.slow(w,twist)];ram+=w==0;
#else
  if(!w){++score;++ram;}else if((F.L[w]+F.L[twist])%3==0)score+=3;
#endif
 }
 if(!c){++score;++ram;}
#ifdef DIRECT
 else score+=F.CUB[F.slow(c,twist)];
#else
 else if((F.L[c]+F.L[twist])%3==0)score+=3;
#endif
 return {score,ram,int(pts.size())+1};
}
I comb(int n,int k){I r=1;for(int i=1;i<=k;++i)r=r*(n+1-i)/i;return r;}
I power(I a,int n){I r=1;while(n--)r*=a;return r;}
vector<I> charpoly(const Line& L){
 // Remove the known elliptic factor by subtracting traces.
 int b=L.g-1;
 vector<I> cp(2*b+1,0);cp[0]=1;
 for(int i=1;i<=b;++i){I v=0;for(int j=1;j<=i;++j)v+=cp[i-j]*(L.N[j-1]-(j==1?32:j==2?640:15392));assert(v%i==0);cp[i]=v/i;}
 for(int i=0;i<b;++i)cp[2*b-i]=cp[i]*power(25,b-i);
 // Return full charpoly as descending coefficients.
 vector<I> w(2*b+3);
 for(int i=0;i<=2*b;++i){w[i]+=cp[i];w[i+1]+=6*cp[i];w[i+2]+=25*cp[i];}
 return w;
}
bool full2(const vector<I>& cp){
 int n=cp.size()-1;
 for(int j=0;j<=n;++j){I v=0;for(int i=0;i<=n-j;++i)v+=cp[i]*comb(n-i,j);if(v%power(2,n-j))return false;}
 return true;
}
int main(int argc,char**argv){
 if(argc>1)D=stoi(argv[1]);base();
 const Field f(1),ff(2),fff(3);
 // Trace -6 yields N2=640 and N3=15392.
 vector<array<int,2>> reps;set<pair<int,int>> used;
 for(int A=0;A<25;++A)for(int B=0;B<25;++B){
  if(!add(m(4,m(m(A,A),A)),m(2,m(B,B)))||used.count({A,B}))continue;
  for(int u=1;u<25;++u)used.insert({m(A,f.pw(u,4)),m(B,f.pw(u,6))});
  if(points(f,A,B).size()==31)reps.push_back({A,B});
 }
 map<int,array<int,3>> count;
 for(auto [A,B]:reps){
  const auto p=points(f,A,B),pp=points(ff,A,B),ppp=points(fff,A,B);
  cout<<"base "<<A<<" "<<B<<" "<<p.size()+1<<" "<<pp.size()+1<<" "<<ppp.size()+1<<endl;
  assert(pp.size()+1==640 && ppp.size()+1==15392);
  int tw=f.P[1];int nt=MU[tw][tw];
  for(int c=0;c<=1;++c)for(int b=0;b<25;++b)for(int a=0;a<25;++a){
   if(!c && b!=1)continue;
   int g;
   if(!c) {int x=m(4,a);g=add(add(m(m(x,x),x),m(A,x)),B)==0?3:4;}
   else {int da=m(4,m(b,b)),db=s(A,m(2,m(a,b))),dc=s(B,m(a,a));g=disc(da,db,dc)==0?3:4;
    #ifdef DIRECT
    bool repeat=false;for(int x=0;x<25;++x) {int x2=m(x,x);
     if(add(add(m(3,x2),m(2,m(da,x))),db)==0 && add(add(add(m(x2,x),m(da,x2)),m(db,x)),dc)==0)repeat=true;
    }
    assert(repeat==(g==3));
    #endif
   }
   for(int twist:{1,tw,nt}){
    Line l{a,b,c,g,{}};
    auto& n=count[g];++n[0];
    const auto h=hist(f,p,l,twist);
    if(h[0]<(g==3?40:42))continue;
    ++n[1];
    l.N={h[0],hist(ff,pp,l,twist)[0],g==3?0:hist(fff,ppp,l,twist)[0]};
    auto cp=charpoly(l);
    if(!full2(cp))continue;
    ++n[2];
    cout<<"survivor "<<A<<" "<<B<<" "<<a<<" "<<b<<" "<<c<<" "<<twist<<" "<<g;
    for(auto z:l.N)cout<<" "<<z;
    for(auto z:cp)cout<<" "<<z;
    cout<<" ram="<<h[1];
    if(g==3){
     vector<PT> ram;
     for(auto [x,y]:p)if(add(add(a,m(b,x)),m(c,y))==0)ram.push_back({x,y});
     assert(ram.size()+(c==0)==2);
     auto [x,y]=ram[0];int order2diff=0;
     if(!c)order2diff=(y==0);
     else {
      auto [u,v]=ram[1];
      if(x!=u){
       int slope=m(add(v,y),f.inv(s(u,x)));
       int qx=s(s(m(slope,slope),u),x),qy=s(m(slope,s(x,qx)),m(4,y));
       order2diff=(qy==0);
      }else if(y!=v&&y){
       int sl=m(add(m(3,m(x,x)),A),f.inv(m(2,y)));
       int qx=s(m(sl,sl),m(2,x)),qy=s(m(sl,s(x,qx)),y);
       order2diff=(qy==0);
      }
     }
     cout<<" order2diff="<<order2diff;
    }
    cout<<endl;
   }
  }
 }
 for(auto [g,n]:count){cout<<g<<" cases / point count / full2";for(int x:n)cout<<" "<<x;cout<<endl;}
}
