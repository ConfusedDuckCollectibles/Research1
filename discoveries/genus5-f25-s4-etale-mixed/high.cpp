#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using namespace std;
using P=array<int,2>;using R=array<int,5>;
constexpr P O={-1,-1};
int A[25][25],M[25][25],neg25[25],iv25[25],non2,non3,clbase[25],tw[3];
int power(int x,int n){int r=1;for(;n;n>>=1,x=M[x][x])if(n&1)r=M[r][x];return r;}
void base(int d){
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){
  A[a][b]=(a+b)%5+5*((a/5+b/5)%5);
  M[a][b]=(a%5*(b%5)+d*(a/5)*(b/5))%5+5*((a%5*(b/5)+a/5*(b%5))%5);
  if(A[a][b]==0)neg25[a]=b;if(M[a][b]==1)iv25[a]=b;
 }
 non2=1;while(power(non2,12)==1)++non2;
 non3=1;while(power(non3,8)==1)++non3;
 tw[0]=1;tw[1]=non3;tw[2]=M[non3][non3];
 for(int x=1;x<25;x++)for(int i=0;i<3;i++)if(power(x,8)==power(tw[i],8))clbase[x]=i;
}
template<int D> struct Field {
 int c,q;vector<array<unsigned char,D>> rep;
 vector<int> inv,root,fr; vector<array<int,25>> scl;
 Field(int coeff):c(coeff),q(1){
  for(int i=0;i<D;i++)q*=25;
  rep.resize(q); inv.resize(q);root.assign(q,-1);fr.resize(q);scl.resize(q);
  for(int i=0;i<q;i++){int x=i;for(int j=0;j<D;j++){rep[i][j]=x%25;x/=25;}}
  for(int i=0;i<q;i++){
   for(int x=0;x<25;x++){int z=0;for(int j=D-1;j>=0;j--)z=25*z+M[x][rep[i][j]];scl[i][x]=z;}
   root[mul(i,i)]=i;
   fr[i]=pw(i,25);
   if(i)inv[i]=pw(i,q-2);
  }
  assert(fr[25]!=25);
 }
 int add(int a,int b)const{int r=0;for(int i=D-1;i>=0;i--)r=25*r+A[rep[a][i]][rep[b][i]];return r;}
 int mul(int a,int b)const{
  int w[D]={};
  for(int i=0;i<D;i++)if(rep[a][i])for(int j=0;j<D;j++)if(rep[b][j]){
   int z=M[rep[a][i]][rep[b][j]],k=i+j;
   if(k>=D){z=M[z][c];k-=D;}w[k]=A[w[k]][z];
  }
  int r=0;for(int i=D-1;i>=0;i--)r=r*25+w[i];return r;
 }
 int pw(int a,int n)const{int r=1;for(;n;n>>=1,a=mul(a,a))if(n&1)r=mul(r,a);return r;}
 int sub(int a,int b)const{return add(a,scl[b][4]);}
 int poly(int x,int a,int b)const{return add(mul(x,add(mul(x,x),a)),b);}
 vector<P> pts(int a,int b,bool low=false)const{
  vector<P> out;
  for(int x=0;x<(low?25:q);x++){
   int v=poly(x,a,b);int y=root[v];
   if(low&&v){y=-1;for(int j=0;j<25;j++)if(M[j][j]==v){y=j;break;}}
   if(y<0)continue;
   out.push_back({x,y});if(y)out.push_back({x,scl[y][4]});
  }
  out.push_back(O); return out;
 }
 P translate(P p,P t,int a)const{
  if(p==O)return t;if(p==t)return O;
  int dx=sub(p[0],t[0]), slope;
  if(dx)slope=mul(p[1],inv[dx]);
  else {assert(p[1]);slope=mul(add(scl[mul(p[0],p[0])][3],a),inv[scl[p[1]][2]]);}
  int x=sub(sub(mul(slope,slope),p[0]),t[0]);
  return {x,mul(slope,sub(t[0],x))};
 }
 R eval(P p)const{if(p==O)return {0,0,0,0,1};return {1,p[0],p[1],mul(p[0],p[0]),mul(p[0],p[1])};}
 P frob(P p)const{return p==O?O:P{fr[p[0]],fr[p[1]]};}
};
R kernel(array<R,4> m){
 int r=0;vector<int> cols;
 for(int j=0;j<5;j++){
  int i=r;while(i<4&&!m[i][j])i++;if(i==4)continue;
  swap(m[r],m[i]);int x=iv25[m[r][j]];
  for(int k=j;k<5;k++)m[r][k]=M[x][m[r][k]];
  for(int s=0;s<4;s++)if(s!=r&&m[s][j]){
   int a=neg25[m[s][j]];for(int k=j;k<5;k++)m[s][k]=A[m[s][k]][M[a][m[r][k]]];
  }
  cols.push_back(j);r++;if(r==4)break;
 }
 assert(r==4);
 R ans{};int miss=10;for(int j:cols)miss-=j;ans[miss]=1;
 for(int j=0;j<4;j++)ans[cols[j]]=neg25[m[j][miss]];
 return ans;
}
// Independent 4-by-4 cofactor nullspace, used in the second replay.
R cofactors(const array<R,4>& m){
 R out{};
 for(int miss=0;miss<5;miss++){
  int s=0;array<int,4> cols{};int j=0;
  for(int c=0;c<5;c++)if(c!=miss)cols[j++]=c;
  do{
   int inv=miss,v=1;
   for(int a=0;a<4;a++){v=M[v][m[a][cols[a]]];for(int b=0;b<a;b++)inv+=(cols[b]>cols[a]);}
   s=A[s][(inv%2)?neg25[v]:v];
  }while(next_permutation(cols.begin(),cols.end()));
  out[miss]=s;
 }
 for(int x:out)if(x){for(int& y:out)y=M[y][iv25[x]];return out;}
 assert(false);return out;
}
bool usecof;
R nullspace(const array<R,4>& m){return usecof?cofactors(m):kernel(m);}
struct Point {P p;R eval,der;};
Field<2>* K;
vector<Point> prep(vector<P> pp,int a){
 vector<Point> z;
 for(P p:pp){
  R de{};if(p!=O){
   int x=p[0],y=p[1];
   if(y){
    int y1=K->mul(K->add(K->scl[K->mul(x,x)][3],a),K->inv[K->scl[y][2]]);
    de={0,1,y1,K->scl[x][2],K->add(y,K->mul(x,y1))};
   }else de={0,0,1,0,x};
  }
  z.push_back({p,K->eval(p),de});
 }
 return z;
}
int dot(const R& a,const R& b){int z=0;for(int i=0;i<5;i++)z=K->add(z,K->scl[b[i]][a[i]]);return z;}
int leading(const R& a){for(int i:{4,3,2,1,0})if(a[i])return i;assert(false);return 0;}
int ratio(const Point& p,const R& l,const R& r){
 if(p.p==O){
  int q=leading(l),z=leading(r);assert(q==z);
  return M[l[q]][iv25[r[z]]];
 }
 int x=dot(l,p.eval),y=dot(r,p.eval);
 if(!x&&!y){x=dot(l,p.der);y=dot(r,p.der);}
 assert(x&&y);return K->mul(x,K->inv[y]);
}
array<int,625> cl2;set<pair<int,int>> targets[2];
map<array<int,3>,long long> stats;
void match(int t,int a,int b,P T,P P0,P U,int eng,const R& l,const R& r,const vector<Point>& p,const vector<Point>& w,const vector<int>& tau){
 // First find the unique rational constant twist via tau-paired cube classes.
 int c=-1,n1=0,n2=0;
 array<int,32> ev{};
 for(int i=0;i<32;i++){
  if(p[i].p==P0||p[i].p==U){ev[i]=-1;continue;}
  ev[i]=clbase[ratio(p[i],l,r)];
 }
 for(int i=0;i<32;i++)if(ev[i]>=0&&ev[tau[i]]>=0){
  int d=(ev[i]+ev[tau[i]])%3;
  if(c<0)c=d;else assert(c==d);
 }
 for(int i:ev)n1+=i<0?1:((i+c)%3==0?3:0);
 stats[{t,1,n1}]++;
 auto it=targets[t].lower_bound({n1,-1});
 if(it==targets[t].end()||it->first!=n1)return;
 for(const auto& o:w){
  if(o.p==P0||o.p==U){n2++;continue;}
  n2+=((cl2[ratio(o,l,r)]+c)%3==0?3:0);
 }
 stats[{t,2,n1}]++;
 if(targets[t].count({n1,n2})){
  stats[{t,3,n1}]++;
  cout<<"PASS "<<t<<' '<<a<<' '<<b<<' '<<T[0]<<' '<<eng<<' '<<P0[0]<<' '<<P0[1]<<' '<<c<<' '<<n1<<' '<<n2;
  for(int x:l)cout<<' '<<x;for(int x:r)cout<<' '<<x;cout<<endl;
 }
}
template<int D> void run(Field<D>& F,int a,int b,P T,const vector<Point>& pr,const vector<Point>& wr,const vector<int>& tau){
 auto pts=F.pts(a,b);long long canon=0;
 for(auto P:pts){
  if(P==O)continue;
  auto Q=P;bool good=true;
  for(int j=1;j<D;j++){Q=F.frob(Q);if(Q<=P){good=false;break;}}
  if(!good)continue;
  Q=F.translate(P,T,a);auto U=Q;
  for(int j=0;j<D;j++){if(U<=P){good=false;break;}U=F.frob(U);}
  if(!good)continue;
  canon++;
  R v=F.eval(P),w=F.eval(Q);array<R,4> lv{},rv{};
  for(int j=0;j<D;j++)for(int k=0;k<5;k++){lv[j][k]=F.rep[v[k]][j];rv[j][k]=F.rep[w[k]][j];}
  if constexpr(D==4){
   match(0,a,b,T,{-2,-2},{-2,-2},P[0],nullspace(lv),nullspace(rv),pr,wr,tau);
  }else{
   for(int i=0;i<32;i++){
    lv[3]=pr[i].eval;rv[3]=pr[tau[i]].eval;
    match(1,a,b,T,pr[i].p,pr[tau[i]].p,P[0],nullspace(lv),nullspace(rv),pr,wr,tau);
   }
  }
 }
 if constexpr(D==3)assert(pts.size()==15392 && canon==2560);
 if constexpr(D==4)assert(pts.size()==391680 && canon==48800);
 cout<<"MODEL "<<D<<' '<<a<<' '<<b<<' '<<T[0]<<' '<<pts.size()<<' '<<canon<<endl;
}
int main(int argc,char**argv){
 base(atoi(argv[1])); usecof=atoi(argv[1])==3; Field<2> fld(non2);K=&fld;
 Field<3> f3(non3);Field<4> f4(non2);
 // Validate degree-four and degree-three field Frobenius orders on generators.
 assert(f3.fr[f3.fr[f3.fr[25]]]==25 && f3.fr[25]!=25);
 assert(f4.fr[f4.fr[f4.fr[f4.fr[25]]]]==25 && f4.fr[f4.fr[25]]!=25);
 for(int x=1;x<625;x++)for(int i=0;i<3;i++)if(K->pw(x,208)==K->pw(tw[i],208))cl2[x]=i;
 int t,n,m;ifstream f("high-targets.txt");while(f>>t>>n>>m)targets[t].emplace(n,m);
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){
  if(!A[M[4][M[M[a][a]][a]]][M[2][M[b][b]]])continue; // discriminant 4a^3+27b²
  bool canon=true;
  for(int u=1;u<25;u++)if(pair{M[a][power(u,4)],M[b][power(u,6)]}<pair{a,b})canon=false;
  if(!canon)continue;
  auto p=K->pts(a,b,true);if(p.size()!=32)continue;
  auto w=K->pts(a,b);assert(w.size()==640);
  auto pp=prep(p,a),ww=prep(w,a);
  for(P T:p)if(T[1]==0){
   vector<int> tau;for(P R:p){auto Q=K->translate(R,T,a);auto it=find(p.begin(),p.end(),Q);assert(it!=p.end());tau.push_back(it-p.begin());}
   if(argc<3||atoi(argv[2])==3)run(f3,a,b,T,pp,ww,tau);
   if(argc<3||atoi(argv[2])==4)run(f4,a,b,T,pp,ww,tau);
  }
 }
 for(auto [k,v]:stats)cout<<"TOTAL "<<k[0]<<' '<<k[1]<<' '<<k[2]<<' '<<v<<'\n';
}
