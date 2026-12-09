#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>
#include <map>
#include <set>
#include <numeric>
#include <functional>
#include <cstdint>
using namespace std;
static constexpr int n=16;
using V=array<int,n>;
using M=array<V,n>;
struct Rep{M G;array<M,4> R;};
int dot(const V&a,const V&b){int s=0;for(int i=0;i<n;i++)s+=a[i]*b[i];return s;}
V mul(const M&a,const V&b){V c;for(int j=0;j<n;j++)c[j]=dot(a[j],b);return c;}
M tr(M a){for(int i=0;i<n;i++)for(int j=0;j<i;j++)swap(a[i][j],a[j][i]);return a;}
M mul(const M&a,const M&b){auto t=tr(b);M c;for(int i=0;i<n;i++)for(int j=0;j<n;j++)c[i][j]=dot(a[i],t[j]);return c;}
int mod(int a,int p){return (a%p+p)%p;}
M eye(){M a{};for(int i=0;i<n;i++)a[i][i]=1;return a;}
void gso(const M&g,double (&mu)[n][n],double (&d)[n]){
 for(int i=0;i<n;i++){d[i]=g[i][i];for(int j=0;j<i;j++){double t=g[i][j];for(int k=0;k<j;k++)t-=mu[i][k]*mu[j][k]*d[k];mu[i][j]=t/d[j];d[i]-=mu[i][j]*mu[i][j]*d[j];}assert(d[i]>1e-8);}
}
void addcol(Rep&r,int k,int j,int q){
 for(int i=0;i<n;i++)r.G[i][k]+=q*r.G[i][j];
 for(int i=0;i<n;i++)r.G[k][i]+=q*r.G[j][i];
 for(int t=1;t<4;t++){
  for(int i=0;i<n;i++)r.R[t][i][k]+=q*r.R[t][i][j];
  for(int i=0;i<n;i++)r.R[t][j][i]-=q*r.R[t][k][i];
 }
}
void swapcol(Rep&r,int i,int j){
 swap(r.G[i],r.G[j]);for(auto &v:r.G)swap(v[i],v[j]);
 for(int t=1;t<4;t++){swap(r.R[t][i],r.R[t][j]);for(auto &v:r.R[t])swap(v[i],v[j]);}
}
void lll(Rep&r){
 double mu[n][n],d[n];gso(r.G,mu,d);int k=1,lim=0;
 while(k<n){assert(++lim<10000);for(int j=k-1;j>=0;j--){int q=round(mu[k][j]);if(q){addcol(r,k,j,-q);mu[k][j]-=q;for(int i=0;i<j;i++)mu[k][i]-=q*mu[j][i];}}
 if(d[k]>= (.77-mu[k][k-1]*mu[k][k-1])*d[k-1]-1e-10){k++;}else{
 swapcol(r,k,k-1);k=max(1,k-1);gso(r.G,mu,d);
 }}
}
struct SV{V x,gx;array<V,4> R;int s;};
vector<SV> minvec(const Rep&r,int bound){
 double mu[n][n],d[n];gso(r.G,mu,d);V x{};
 vector<SV> out;
 auto rec=[&](auto&self,int k,double b)->void{
  if(k<0){V gx=mul(r.G,x);int q=dot(x,gx);if(q && q<=bound){
    SV z{x,gx,{},q};for(int t=0;t<4;t++)z.R[t]=mul(r.R[t],x);out.push_back(z);
  }return;}
  double a=0;for(int j=k+1;j<n;j++)a+=mu[j][k]*x[j];
  double c=sqrt(max(0.,b+1e-6)/d[k]);
  int lo=ceil(-c-a),hi=floor(c-a);
  for(int j=lo;j<=hi;j++){x[k]=j;self(self,k-1,b-(j+a)*(j+a)*d[k]);}
 };
 rec(rec,n-1,bound);
 stable_sort(out.begin(),out.end(),[](auto&a,auto&b){return a.s<b.s;});
 return out;
}
int mrank(vector<V> a,int p){
 int i=0;for(int j=0;j<n&&i<(int)a.size();j++){
  int k=i;while(k<(int)a.size()&&!mod(a[k][j],p))k++;
  if(k==(int)a.size())continue;
  swap(a[k],a[i]);int u=mod(a[i][j],p),iv=1;while(mod(iv*u,p)!=1)iv++;
  for(int k=i+1;k<(int)a.size();k++){
   int c=mod(a[k][j]*iv,p);if(c)for(int l=j;l<n;l++)a[k][l]=mod(a[k][l]-c*a[i][l],p);
  }i++;
 }return i;
}
array<long long,10> fp(const vector<SV>&v){
 array<long long,10> s{};
 for(auto &z:v)s.at(z.s/2)++;
 if(v.empty())return s;
 int r=v[0].s;long long h=0,m=0;
 auto& a=v[0];
 for(auto &z:v)if(z.s==r){m=dot(z.gx,a.R[0]);h+=m*m;}
 // Do not use arbitrary first vector to reject isometries.
 (void)h;return s;
}
struct Frame{
 array<int,4> idx;
 M F{};
 long double Inv[n][n]{};
 array<array<array<int,4>,4>,4> products{};
};
int frame_rank(const vector<V>&v){return max({mrank(v,101),mrank(v,103),mrank(v,107)});}
Frame frame(const vector<SV>&v){
 Frame f;vector<V> g;
 int c=0;
 for(unsigned i=0;i<v.size()&&c<4;i++){
  auto h=g;for(auto&x:v[i].R)h.push_back(x);
  if(frame_rank(h)==4*(c+1)){f.idx[c++]=i;swap(g,h);}
 }
 assert(c==4);
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)f.F[i][j]=g[j][i];
 for(int i=0;i<4;i++)for(int j=0;j<i;j++)for(int t=1;t<4;t++)f.products[i][j][t]=dot(v[f.idx[i]].gx,v[f.idx[j]].R[t]);
 for(int i=0;i<4;i++)for(int j=0;j<i;j++)f.products[i][j][0]=dot(v[f.idx[i]].gx,v[f.idx[j]].x);
 long double y[n][2*n];for(int i=0;i<n;i++)for(int j=0;j<n;j++){y[i][j]=f.F[i][j];y[i][j+n]=(i==j);}
 for(int j=0;j<n;j++){
  int k=j;for(int i=j+1;i<n;i++)if(fabsl(y[i][j])>fabsl(y[k][j]))k=i;
  assert(fabsl(y[k][j])>1e-7L);for(int i=0;i<2*n;i++)swap(y[k][i],y[j][i]);
  auto d=y[j][j];for(int i=0;i<2*n;i++)y[j][i]/=d;
  for(int i=0;i<n;i++)if(i!=j){auto d=y[i][j];for(int k=0;k<2*n;k++)y[i][k]-=d*y[j][k];}
 }
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)f.Inv[i][j]=y[i][j+n];
 return f;
}
struct Class{Rep r; vector<SV> v;Frame f;array<long long,10> fingerprint;long long aut;};
long long isometries(const Class&a,const vector<SV>&v,bool all,vector<M>*mats=nullptr){
 const auto& f=a.f;
 array<const SV*,4> vs;long long cnt=0;
 auto rec=[&](auto&self,int t)->void{
 if(t==4){
  M B{},X{};for(int i=0;i<n;i++)for(int j=0;j<n;j++)B[i][j]=vs[j/4]->R[j%4][i];
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   long double q=0;for(int k=0;k<n;k++)q+=B[i][k]*f.Inv[k][j];
   X[i][j]=llround(q);
   if(fabsl(q-X[i][j])>1e-6)return;
  }
  // Exact check validates every candidate that passes rounding.
  if(mul(X,f.F)!=B)return;
  if(mats)mats->push_back(X);
  cnt++;return;
 }
 int s=a.v[f.idx[t]].s;
 for(auto& z:v)if(z.s==s){
  bool b=true;
  for(int h=0;h<t&&b;h++)for(int u=0;u<4;u++)if(dot(z.gx,vs[h]->R[u])!=f.products[t][h][u]){b=false;break;}
  if(b){vs[t]=&z;self(self,t+1);if(cnt&&!all)return;}
 }
 };
 rec(rec,0);return cnt;
}
V modv(V x,int p){for(auto &y:x)y=mod(y,p);return x;}
vector<int> echelon(vector<V>&a,int p){
 vector<int> piv;
 int i=0;for(int j=0;j<n&&i<(int)a.size();j++){
  int k=i;while(k<(int)a.size()&&!mod(a[k][j],p))k++;
  if(k==(int)a.size())continue;
  swap(a[k],a[i]);int u=mod(a[i][j],p),iv=1;while(mod(iv*u,p)!=1)iv++;
  for(int l=j;l<n;l++)a[i][l]=mod(iv*a[i][l],p);
  for(int k=0;k<(int)a.size();k++)if(k!=i){
   int c=mod(a[k][j],p);if(c)for(int l=j;l<n;l++)a[k][l]=mod(a[k][l]-c*a[i][l],p);
  }piv.push_back(j);i++;
 }a.resize(i);return piv;
}
Rep neighbor(const Rep&r,vector<V> z,int p,int scale){
 auto piv=echelon(z,p);
 M C{};array<bool,n> used{};
 for(unsigned j=0;j<piv.size();j++){int k=piv[j];used[k]=1;for(int i=0;i<n;i++)C[i][k]=z[j][i];}
 for(int i=0;i<n;i++)if(!used[i])C[i][i]=p;
 Rep b;b.R[0]=eye();b.G=mul(tr(C),mul(r.G,C));
 for(auto&x:b.G)for(auto &v:x){assert(v%scale==0);v/=scale;}
 for(int u=1;u<4;u++){
  auto Q=mul(r.R[u],C);
  for(int i=0;i<n;i++)if(!used[i])for(int j=0;j<n;j++){
   for(int k:piv)Q[i][j]-=C[i][k]*Q[k][j];
   assert(Q[i][j]%p==0);Q[i][j]/=p;
  }
  b.R[u]=Q;
 }
 lll(b); return b;
}
struct Morita{vector<V> w;M Rr{};array<array<int,8>,8> S;};
Morita morita(const Rep&r,int p){
 ifstream f("morita"+to_string(p)+".txt");V e{},s{};for(int i=0;i<4;i++)f>>e[i];for(int i=0;i<4;i++)f>>s[i];
 M Re{},Rs{};
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int t=0;t<4;t++){Re[i][j]+=e[t]*r.R[t][i][j];Rs[i][j]+=s[t]*r.R[t][i][j];}
 auto w=vector<V>();for(auto &v:tr(Re))w.push_back(modv(v,p));
 auto t=echelon(w,p);assert(t.size()==8);
 Morita d{w,Rs,{}};auto g=r.G;
 for(int i=0;i<8;i++)for(int j=0;j<8;j++)d.S[i][j]=mod(dot(w[i],mul(g,mul(Rs,w[j]))),p);
 for(int i=0;i<8;i++)for(int j=0;j<8;j++)assert((d.S[i][j]+d.S[j][i])%p==0);
 return d;
}
vector<V> lift(const Morita &m,const vector<array<int,8>>&ws,int p){
 vector<V> z;for(auto x:ws){
  V g{};for(int j=0;j<8;j++)for(int i=0;i<n;i++)g[i]+=m.w[j][i]*x[j];
  z.push_back(modv(g,p));z.push_back(modv(mul(m.Rr,g),p));
 }return z;
}
template<class F> void lagrangian(const Morita&m,F eval){
 for(int a=0;a<8;a++)for(int b=a+1;b<8;b++)for(int c=b+1;c<8;c++)for(int d=c+1;d<8;d++){
  array<int,4> piv{a,b,c,d};vector<pair<int,int>> f;
  for(int i=0;i<4;i++)for(int j=piv[i]+1;j<8;j++)if(find(piv.begin(),piv.end(),j)==piv.end())f.push_back({i,j});
  int lim=1<<f.size();
  for(int u=0;u<lim;u++){
   vector<array<int,8>> w(4);for(int i=0;i<4;i++)w[i][piv[i]]=1;
   for(unsigned i=0;i<f.size();i++)if((u>>i)&1)w[f[i].first][f[i].second]=1;
   bool ok=true;for(int i=1;i<4&&ok;i++)for(int j=0;j<i&&ok;j++){
    int q=0;for(int k=0;k<8;k++)if(w[i][k])for(int l=0;l<8;l++)q^=m.S[k][l]&w[j][l];if(q)ok=false;
   }
   if(ok)eval(w);
  }
 }
}
void save(const vector<Class>&v,string name){
 ofstream o(name);o<<v.size()<<'\n';
 for(auto &c:v){for(auto&m:{c.r.G,c.r.R[1],c.r.R[2],c.r.R[3]})for(auto &row:m){for(int x:row)o<<x<<' ';o<<'\n';}}
}
Rep load(istream&f){
 Rep r;r.R[0]=eye();
 for(M*p:{&r.G,&r.R[1],&r.R[2],&r.R[3]})for(auto &v:*p)for(int &x:v){f>>x;assert(f.good());}
 lll(r);return r;
}
int main(int argc,char**argv){
 vector<Class> Vc;
 map<array<long long,10>,vector<int>> Mfp;
 long double mass=0;
 auto test=[&](Rep r){
  int bound=8;
  auto vec=minvec(r,bound);auto sig=fp(vec);
  for(int j:Mfp[sig])if(isometries(Vc[j],vec,false))return;
  auto fr=frame(vec);
  Class z{r,move(vec),fr,sig,0};z.aut=isometries(z,z.v,true);assert(z.aut>0);
  mass+=1.L/z.aut;
  cout<<"new #"<<Vc.size()<<" aut "<<z.aut<<" sig ";for(auto x:sig)cout<<x<<',';cout<<" mass "<<double(mass)<<endl;
  Mfp[sig].push_back(Vc.size());Vc.push_back(move(z));save(Vc,"principal.txt");
 };
 ifstream fi("init.txt");auto r=load(fi);test(r);
 const long double goal=1.L/6*26.L/240*124.L/504*626.L/480;
 for(unsigned i=0;i<Vc.size()&&abs(mass-goal)>1e-13;i++){
  cout<<"parents "<<i<<endl;
  auto r=Vc[i].r;auto m=morita(r,2);int count=0;
  lagrangian(m,[&](auto &w){count++;if(abs(mass-goal)<1e-13)return;test(neighbor(r,lift(m,w,2),2,2));});
  cout<<"done parent "<<i<<" "<<count<<endl;assert(count==2295);
 }
 cout.precision(17);cout<<"found "<<Vc.size()<<" mass "<<double(mass)<<" goal "<<double(goal)<<endl;
}
