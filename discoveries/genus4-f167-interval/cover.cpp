#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <map>
#include <vector>
#include <tuple>
using namespace std;
constexpr int p=167,D=5,K=12;
int md(int x){return (x%p+p)%p;}
int iv[p],chi[p];
struct P{
 vector<int>a;
 P(){} P(initializer_list<int> u):a(u){trim();}
 void trim(){while(a.size()&&a.back()==0)a.pop_back();}
 int deg()const{return int(a.size())-1;}
 int operator[](int i)const{return 0<=i&&i<(int)a.size()?a[i]:0;}
 void set(int i,int x){if(i>deg())a.resize(i+1);a[i]=md(x);trim();}
 P der()const{P d;for(int i=1;i<=deg();i++)d.set(i-1,i*a[i]);return d;}
 int val(int x)const{int y=0;for(int i=deg();i>=0;--i)y=md(x*y+a[i]);return y;}
};
P add(P f,P g,int sg=1){for(int i=0;i<=g.deg();++i)f.set(i,f[i]+sg*g[i]);return f;}
P mul(P f,P g){P h;for(int i=0;i<=f.deg();++i)for(int j=0;j<=g.deg();++j)h.set(i+j,h[i+j]+f[i]*g[j]);return h;}
pair<P,P> qr(P f,P g){assert(g.deg()>=0);P q;int inv=iv[g[g.deg()]];while(f.deg()>=g.deg()){
 int i=f.deg()-g.deg(),c=md(f[f.deg()]*inv);q.set(i,c);for(int j=0;j<=g.deg();++j)f.set(i+j,f[i+j]-c*g[j]);}return {q,f};}
P gcd(P a,P b){while(b.deg()>=0){auto r=qr(a,b).second;a=b;b=r;}return mul(a,P{iv[a[a.deg()]]});}
P sh(P f,int i){P g;for(int j=0;j<=f.deg();++j)g.set(i+j,f[j]);return g;}
int binom[12][12];
using S=array<int,K>;
S sqrtseries(S f,int y0){
 S y{};y[0]=y0;assert(md(y0*y0-f[0])==0&&y0);int c=iv[md(2*y0)];
 for(int k=1;k<K;++k){int h=f[k];for(int i=1;i<k;++i)h-=y[i]*y[k-i];y[k]=md(md(h)*c);}
 return y;
}
struct R{int x,y;S s;};
struct Q{int x,y;int id()const{return x*p+y;}};
Q mul(Q a,Q b){return {md(a.x*b.x+D*a.y*b.y),md(a.x*b.y+a.y*b.x)};}
Q val(P f,Q x){Q z{0,0};for(int i=f.deg();i>=0;--i){z=mul(z,x);z.x=md(z.x+f[i]);}return z;}
Q sqext[p*p];bool isq[p*p];
struct Curve{
 P f; S inf; vector<R> rat; int total, best=0, nontrivial=0, trivial=0, checks=0,classes=0,two=0,targets=0;
 Curve(P z):f(z){
 S rev{};for(int j=0;j<=6;++j)rev[j]=f[6-j];inf=sqrtseries(rev,1);
 for(int x=0;x<p;++x){
  int fv=f.val(x);if(!fv){rat.push_back({x,0,S{}});continue;}if(chi[fv]!=1)continue;
  S s{};for(int j=0;j<=6;++j){int xp=1;for(int i=j;i<=6;++i){s[j]+=f[i]*binom[i][j]*xp;xp=md(xp*x);}s[j]=md(s[j]);}
  for(int y=1;y<p;++y)if(md(y*y)==fv)rat.push_back({x,y,sqrtseries(s,y)});
 }
 total=rat.size()+2;
 }
 
 // Independent local evaluator. Strip common factors, then obtain the vanishing
 // branch from A^2-F B^2 divided by the nonvanishing conjugate factor.
 int fromnorm(P A,P B,P F,int x,int y,int offset){
   P div{md(-x),1};
   while(!A.val(x)&&!B.val(x)){
    A=qr(A,div).first;B=qr(B,div).first;++offset;
   }
   int u=md(A.val(x)+B.val(x)*y);
   if(u) return (offset&1)?0:chi[u];
   int w=md(A.val(x)-B.val(x)*y);assert(w);
   P n=add(mul(A,A),mul(F,mul(B,B)),-1);assert(n.deg()>=0);
   while(!n.val(x)){n=qr(n,div).first;++offset;}
   return (offset&1)?0:chi[md(n.val(x)*iv[w])];
 }
 int ramified(P A,P B,int x){
   P div{md(-x),1};int ma=0,mb=0;
   while(A.deg()>=0&&!A.val(x)){A=qr(A,div).first;++ma;}
   while(B.deg()>=0&&!B.val(x)){B=qr(B,div).first;++mb;}
   if(A.deg()<0 || (B.deg()>=0 && ma>mb))return 0;
   int cf=A.val(x),df=iv[f.der().val(x)];assert(df);
   for(int i=0;i<ma;i++)cf=md(cf*df);
   return chi[cf];
 }
 int check_count(P a,P b,int M){
   int n=0;
   for(auto const &R:rat)n+=R.y?fromnorm(a,b,f,R.x,R.y,0):ramified(a,b,R.x);
   P ar,br,fr;
   for(int i=0;i<=M;++i)ar.set(i,a[M-i]);
   for(int i=0;i<=M-3;++i)br.set(i,b[M-3-i]);
   for(int i=0;i<=6;++i)fr.set(i,f[6-i]);
   n+=fromnorm(ar,br,fr,0,1,-M);n+=fromnorm(ar,br,fr,0,p-1,-M);
   return n;
 }
 int count(P a,P b,int M){
  int sum=0;
  for(auto R:rat){
   if(!R.y){sum+=ramified(a,b,R.x);continue;}
   int v=md(a.val(R.x)+b.val(R.x)*R.y);
   if(!v){
    int A[K]{},B[K]{};
    for(int j=0;j<=M;++j){
     int xp=1;for(int i=j;i<=M;++i){A[j]+=a[i]*binom[i][j]*xp; B[j]+=b[i]*binom[i][j]*xp;xp=md(xp*R.x);}
     A[j]=md(A[j]);B[j]=md(B[j]);
    }
    bool got=false;
    for(int k=1;k<K;++k){int v=A[k];for(int i=0;i<=k;++i)v+=B[i]*R.s[k-i];v=md(v);
     if(v){if(!(k&1))sum+=chi[v];got=true;break;}}
    assert(got);
   }else sum+=chi[v];
  }
  for(int sg:{1,-1}){
   bool got=false;
   for(int k=0;k<K;++k){
    int v=a[M-k];for(int j=0;j<=b.deg();++j){int t=k-(M-3-j);if(t>=0)v+=sg*b[j]*inf[t];}v=md(v);
    if(v){if(!((k-M)&1))sum+=chi[v];got=true;break;}
   }assert(got);
  }
  return sum;
 }
 void process(P u,P v,int m0,int m1){
  ++classes;int d=u.deg(),M=2*d+max(2*m0-2,2*m1);assert(d+m0+m1==2&&M>=0&&M<=4);
  int nA=M+1,nB=max(0,M-2),n=nA+nB;
  vector<vector<int>> A;
  P ram=gcd(f,u);
  if(ram.deg()>0){
   for(int j=0;j<2*ram.deg();j++)A.push_back(vector<int>(n));
   for(int j=0;j<n;j++){
    auto rem=qr(sh(P{1},j<nA?j:j-nA),ram).second;
    for(int k=0;k<ram.deg();k++)A[k+(j<nA?0:ram.deg())][j]=rem[k];
   }
   u=qr(u,ram).first;
   v=qr(v,u).second;
  }
  int unram_degree=u.deg();
  if(unram_degree){
   int start=A.size();
   P q=add(f,mul(v,v),-1);auto [x,r]=qr(q,u);assert(r.deg()<0);q=qr(x,u).second;
   P col0=qr(mul(P{2},v),u).second,w;
   if(unram_degree==1){assert(col0[0]);w=P{md(q[0]*iv[col0[0]])};}
   else {
    P col1=qr(sh(col0,1),u).second;
    int determinant=md(col0[0]*col1[1]-col1[0]*col0[1]);assert(determinant);
    w=P{md((q[0]*col1[1]-q[1]*col1[0])*iv[determinant]),md((q[1]*col0[0]-q[0]*col0[1])*iv[determinant])};
   }
   assert(qr(mul(col0,w),u).second.a==q.a);
   P W=add(v,mul(u,w));
   P U=mul(u,u);for(int k=0;k<2*unram_degree;++k)A.push_back(vector<int>(n));
   for(int j=0;j<n;++j){
    P poly=j<nA?sh(P{1},j):sh(W,j-nA);
    auto r=qr(poly,U).second;
    for(int k=0;k<2*unram_degree;++k)A[start+k][j]=md(r[k]*(j<nA?1:-1));
   }
  }
  for(int sg:{1,-1}){
   int cap=2*d+(sg==1?2*m0-2:2*m1);
   for(int i=M;i>cap;--i){
    vector<int> row(n);
    if(i>=0)row[i]=1;
    for(int j=0;j<nB;++j){int k=j+3-i;if(k>=0)row[nA+j]=md(sg*inf[k]);}
    A.push_back(row);
   }
  }
  vector<int> pivot;int r=0,R=A.size();
  for(int j=0;j<n;++j){
   int k=r;while(k<R&&!A[k][j])++k;if(k==R)continue;
   swap(A[k],A[r]);int u=iv[A[r][j]];
   for(int i=j;i<n;++i)A[r][i]=md(A[r][i]*u);
   for(int t=0;t<R;++t)if(t!=r&&A[t][j]){
    int v=A[t][j];for(int i=j;i<n;++i)A[t][i]=md(A[t][i]-v*A[r][i]);
   }
   pivot.push_back(j);++r;
  }
  vector<vector<int>> B;
  for(int j=0;j<n;++j)if(find(pivot.begin(),pivot.end(),j)==pivot.end()){
   vector<int> b(n);b[j]=1;
   for(int k=0;k<r;++k)b[pivot[k]]=md(-A[k][j]);
   B.push_back(b);
  }
  assert(B.size()==1||B.size()==2);
  if(B.size()==2)++two;
  for(int j=-1;j<(B.size()==2?p:0);++j){
   P a,b;for(int i=0;i<n;++i){int h=j<0?B[0][i]:B[1][i]+j*B[0][i];if(i<nA)a.set(i,h);else b.set(i-nA,h);}
   ++checks;
   int T=count(a,b,M);
   assert(T==check_count(a,b,M));
   if(abs(T)>best)best=abs(T);
   if(abs(T)==total) ++trivial;
   else if(abs(T)>nontrivial)nontrivial=abs(T);
   if(abs(T)>=265-total && abs(T)<total){++targets;printf(" TARGET %d A",T);for(auto x:a.a)printf(" %d",x);printf(" B");for(auto x:b.a)printf(" %d",x);puts("");}
  }
 }
 void run(){
  for(int i=0;i<(int)rat.size();++i)for(int j=i;j<(int)rat.size();++j){
   auto a=rat[i],b=rat[j];if(a.x==b.x&&(a.y!=b.y||!a.y))continue;
   int w=i==j?a.s[1]:md((b.y-a.y)*iv[md(b.x-a.x)]);int z=md(a.y-w*a.x);
   process(P{md(a.x*b.x),md(-a.x-b.x),1},P{z,w},0,0);
  }
  int prime=0;
  for(int a=0;a<p;++a)for(int b=1;b<=(p-1)/2;++b){
    Q x{a,b},g=val(f,x);
    if(!g.id()){process(P{md(a*a-D*b*b),md(-2*a),1},P{},0,0);++prime;continue;}
    if(!isq[g.id()])continue;
    Q y=sqext[g.id()];assert(y.id());
    for(int sg:{1,-1}){
     int w=md(sg*y.y*iv[b]),z=md(sg*y.x-w*a);
     process(P{md(a*a-D*b*b),md(-2*a),1},P{z,w},0,0);++prime;
    }
  }
  for(auto a:rat){process(P{md(-a.x),1},P{a.y},1,0);process(P{md(-a.x),1},P{a.y},0,1);}
  process(P{1},P{},2,0);process(P{1},P{},0,2);
  printf("base %d; ",total);
  printf("degree-two primes noncanonical %d; classes %d; pencils %d; checked %d; constant %d; nonconstant sections %d; max points %d; target %d\n",prime,classes,two,checks,trivial,checks-trivial,total+nontrivial,targets);fflush(stdout);
 }
};
P normalize(P F,bool alt){
 if(F[6]==1 && !alt)return F;
 int t=0, count=alt?2:1; for(;;++t)if(chi[F.val(t)]==1&&--count==0)break;
 P H;for(int j=0;j<=6;++j){
  P x{1};for(int i=0;i<j;++i)x=mul(x,P{1,t});
  H=add(H,mul(P{F[j]},sh(x,6-j)));
 }
 return mul(P{iv[F.val(t)]},H);
}
int main(int argc,char**){
 for(int x=1;x<p;++x)for(int y=1;y<p;++y)if(md(x*y)==1)iv[x]=y;
 fill(chi,chi+p,-1);chi[0]=0;for(int y=1;y<p;++y)chi[y*y%p]=1;
 assert(chi[D]==-1);
 for(int i=0;i<K;++i){binom[i][0]=binom[i][i]=1;for(int j=1;j<i;++j)binom[i][j]=md(binom[i-1][j-1]+binom[i-1][j]);}
 for(int a=0;a<p;++a)for(int b=0;b<p;++b){Q y{a,b};auto z=mul(y,y);sqext[z.id()]=y;isq[z.id()]=true;}
 for(int a,b,c,d,e,h,j,N;scanf("%d %d %d %d %d %d %d %d",&a,&b,&c,&d,&e,&h,&j,&N)==8;){
  printf("Model %d %d %d %d %d %d: ",a,b,c,d,e,h);fflush(stdout);
  P F=normalize(P{a,b,c,d,e,h,j},argc>1);
  Curve V(F);assert(V.total==N);V.run();
 }
}
