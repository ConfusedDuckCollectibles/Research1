#include <array>
#include <iostream>
#include <fstream>
#include <vector>
#include <map>
#include <algorithm>
using namespace std;
using A=array<int,5>;
using V=array<int,25>;
const int Q=1024,N=5;
unsigned short M[Q][Q],I[Q],sq[Q],conjugation[Q];
int prod32(int a,int b){int c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&32)a^=37;}return c;}
int mul(int a,int b){int u=a&31,v=a>>5,x=b&31,y=b>>5;int t=prod32(v,y);return (prod32(u,x)^prod32(3,t)) | ((prod32(u,y)^prod32(v,x)^t)<<5);}
int neg(int p){if(p<0)return -1;return p^((p&1023)<<10);}
int F(int p){if(p<0)return -1;return sq[p&1023]|(sq[p>>10]<<10);}
int add(int p,int q){
 if(p<0)return q; if(q<0)return p;
 int x=p&1023,y=p>>10,u=q&1023,v=q>>10,l;
 if(x==u){if(y!=v||!x)return -1;l=x^M[y][I[x]];}else l=M[y^v][I[x^u]];
 int w=sq[l]^l^x^u;return w|(int(M[l][x^w]^y^w)<<10);
}
int Ve(int p){return neg(add(p,F(p)));}
constexpr int mn=-8,mx=12;
struct S{
 array<int,mx-mn+1>a{};
 int g(int i)const{return i<mn||i>mx?0:a[i-mn];}
 void set(int i,int c){if(i>=mn&&i<=mx)a[i-mn]=c;}
 int ord()const{for(int i=mn;i<=mx;++i)if(g(i))return i;return mx+1;}
};
S one(){S c;c.set(0,1);return c;}
S sh(S a,int n){S c;for(int i=mn;i<=mx;++i)c.set(i,a.g(i-n));return c;}
S sadd(S a,S b){for(int i=mn;i<=mx;++i)a.set(i,a.g(i)^b.g(i));return a;}
S prod(S a,S b){S c;for(int i=a.ord();i<=mx;++i)if(a.g(i))for(int j=b.ord();j<=mx&&i+j<=mx;++j)if(b.g(j))c.set(i+j,c.g(i+j)^M[a.g(i)][b.g(j)]);return c;}
S inv(S a){
 int o=a.ord();S c;c.set(-o,I[a.g(o)]);
 for(int n=1;n<=mx-3;++n){
  int v=0;for(int j=1;j<=n;++j)v^=M[a.g(o+j)][c.g(n-j-o)];
  c.set(n-o,M[c.g(-o)][v]);
 }return c;
}
S scale(S a,int c){
 int powers[32];powers[12]=1;
 for(int i=13;i<32;++i)powers[i]=M[c][powers[i-1]];
 for(int i=11;i>=0;--i)powers[i]=M[I[c]][powers[i+1]];
 for(int i=mn;i<=mx;++i)a.set(i,M[a.g(i)][powers[i+12]]);
 return a;
}
pair<S,S> jets(int p){
 S X,Y,t;t.set(1,1);
 if(p<0){
  S U=one(),Ct;Ct.set(6,1);
  for(int n=1;n<=mx;++n){
   auto r=sadd(sadd(prod(prod(U,U),sadd(one(),t)),prod(prod(U,U),U)),Ct);
   U.set(n,r.g(n));
  }
  return {sh(U,-2),sh(U,-3)};
 }
 int x=p&1023,y=p>>10;X.set(0,x);Y.set(0,y);
 if(x)X.set(1,1);else Y.set(1,1);
 for(int n=1;n<=mx;++n){
  auto r=sadd(sadd(prod(Y,Y),prod(X,Y)),sadd(prod(prod(X,X),X),one()));
  if(x)Y.set(n,M[r.g(n)][I[x]]);else X.set(n,r.g(n));
 }
 return {X,Y};
}
array<int,5> ev(int p,int side){
 int x=p&1023,y=p>>10;
 if(side==0)return {1,x,y,sq[x],M[x][y]};
 return {1,x,y,I[x],M[y^1][I[x]]};
}
array<int,5> derivative(int p,int side){
 int x=p&1023,y=p>>10,dy=M[y^sq[x]][I[x]];
 if(side==0)return {0,1,dy,0,y^M[x][dy]};
 return {0,1,dy,sq[I[x]],M[dy][I[x]]^M[y^1][sq[I[x]]]};
}
array<V,5> B;
A project(const V&a){A v{};for(int i=0;i<5;++i)for(int j=0;j<25;++j)v[i]^=M[a[j]][B[i][j]];return v;}
V outer(const A&a,const A&b){V v{};for(int i=0;i<5;++i)for(int j=0;j<5;++j)v[i*5+j]=M[a[i]][b[j]];return v;}
A lproj(const array<S,5>&a,const array<S,5>&b,int ord){V v{};for(int i=0;i<5;++i)for(int j=0;j<5;++j)v[i*5+j]=prod(a[i],b[j]).g(ord);return project(v);}
array<A,3> exact(int p,int q,bool d3,bool d3p){
 if(p>=0&&q>=0&&(q&1023)&&!(d3||d3p)){
  A a=ev(p,0),b=ev(q,1);
  if(p&1023)return {project(outer(a,b)),project(outer(derivative(p,0),b)),project(outer(a,derivative(q,1)))};
  // T has parameter y+1; x has zero derivative.
  return {project(outer(a,b)),project(outer({0,0,1,0,0},b)),project(outer(a,derivative(q,1)))};
 }
 auto [X,XY]=jets(p);auto [Y,YY]=jets(q);
 array<S,5> a={one(),X,XY,prod(X,X),prod(X,XY)};
 auto Yi=inv(Y);array<S,5> b={one(),Y,YY,Yi,prod(sadd(YY,one()),Yi)};
 auto bb=b;for(auto&x:bb)x=scale(x,3);
 int k=int(d3p)-5*(p<0)-3*(q<0)-2*(q==1024);
 auto aa=a;for(auto&x:aa)x=scale(x,2); return {lproj(a,bb,k),lproj(aa,bb,k+1),lproj(a,bb,k+1)};
}
int main(){
 for(int a=0;a<Q;++a)for(int b=0;b<Q;++b)if((M[a][b]=mul(a,b))==1)I[a]=b;
 for(int a=0;a<Q;++a){int r=sq[a]=M[a][a];for(int i=1;i<5;++i)r=M[r][r];conjugation[a]=r;}
 ifstream bas("basis32.txt");for(auto&b:B)for(auto&v:b)bas>>v;if(!bas)return 1;
 vector<int>P{-1};for(int x=0;x<Q;++x)for(int y=0;y<Q;++y)if((sq[y]^M[x][y])==(M[x][sq[x]]^1))P.push_back(x|(y<<10));
 cerr<<"points "<<P.size()<<"\n";
 vector<int> sc(1<<25,0); // indexed by base-32 coefficients
 A c;int n;ifstream f("survivors32.txt");
 while(f>>n>>c[0]>>c[1]>>c[2]>>c[3]>>c[4])if(n==72){
  int code=0;for(int i=0;i<5;++i)code=(code<<5)|c[i];sc[code]=1;
 }
 auto cpt=[&](int p){return p<0?-1:conjugation[p&1023]|(conjugation[p>>10]<<10);};
 long long hist[6]={},sites=0;
 for(int p:P){
  int pp=cpt(p);
  if(p>pp)continue;
  for(int q:P){
   int qp=cpt(q);
   if(p==pp&&q>=qp)continue;
   ++sites;
   int j=F(p),k=Ve(q);
   auto a=exact(p,q,j==neg(k),j==k);
   A R[6];for(int i=0;i<3;++i)for(int j=0;j<5;++j){R[2*i][j]=a[i][j]&31;R[2*i+1][j]=a[i][j]>>5;}
   int r=0;bool pivot[5]={};
   for(int s=0;s<5;++s){
    int t=r;while(t<6&&!R[t][s])++t;if(t==6)continue;
    swap(R[r],R[t]); int z=I[R[r][s]];
    for(int l=s;l<5;++l)R[r][l]=M[R[r][l]][z];
    for(int j=r+1;j<6;++j)if(R[j][s]){int f=R[j][s];for(int l=s;l<5;++l)R[j][l]^=M[R[r][l]][f];}
    pivot[s]=1;++r;
   }
   ++hist[r];if(r==5)continue;
   // Enumerate all projective vectors in the kernel, normalized first in the free coordinates.
   vector<int> free;for(int i=0;i<5;++i)if(!pivot[i])free.push_back(i);
   for(int first=0;first<(int)free.size();++first){
    int lim=1;for(int i=first+1;i<(int)free.size();++i)lim*=32;
    for(int h=0;h<lim;++h){
     A x{};x[free[first]]=1;for(int i=first+1,y=h;i<(int)free.size();++i,y>>=5)x[free[i]]=y&31;
     for(int i=4,j=r-1;i>=0;--i)if(pivot[i]){for(int t=i+1;t<5;++t)x[i]^=M[R[j][t]][x[t]];--j;}
     int k=0;while(!x[k])++k;int code=0;for(int j=0;j<5;++j)code=(code<<5)|M[I[x[k]]][x[j]];
     if(sc[code]){cout<<p<<' '<<q<<' ';for(int j=0;j<5;++j)cout<<M[I[x[k]]][x[j]]<<' ';cout<<'\n';}
    }
   }
  }
 }
 cerr<<"degree-two sites "<<sites<<" ranks";for(long long v:hist)cerr<<' '<<v;cerr<<'\n';
}
