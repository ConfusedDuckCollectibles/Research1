#include <array>
#include <algorithm>
#include <vector>
#include <cstdint>
#include <cstdio>
#include <cassert>
#include <iostream>
#include <fstream>
#include <map>
#include <unordered_set>
#include <string>
using namespace std;
using U=uint16_t;using Row=array<U,8>;
constexpr int E=595,R=35,N=1225;
U a25[25][25],m25[25][25],ne[625],iv[25],A[625][625],M[625][625];
int scalar(int a,int b){return a%5+5*(b%5);}
U neg(U a){return ne[a];}
U fadd(U a,U b){return A[a][b];}
U sub(U a,U b){return A[a][ne[b]];}
U mul(U a,U b){return M[a][b];}
using P3=array<U,3>;
int nx,ny,ng,K,typ;
vector<U> cf,xf,yf,bg,om,der,frobpos,ux;
vector<Row> rr[6];vector<Row> fv;
vector<P3> p3; vector<array<int,26>> dual;
array<int,15625> idp{};
uint64_t dims[9]{},seeds[3]{},rawhits[3]{},fib[3]{},duplicates[3]{};
unordered_set<uint64_t> tested;
map<int,int> countq4;
uint64_t examined4=0,retained=0;
int which=3;
U lin(const Row &a,const Row &b) {
 U x=0;for(int k=0;k<8;k++)x=fadd(x,mul(a[k],b[k]));return x;
}
Row scaled(Row x,U a){for(auto &v:x)v=mul(v,a);return x;}
Row subr(Row x,const Row& y){for(int i=0;i<8;i++)x[i]=sub(x[i],y[i]);return x;}
vector<Row> kern(vector<Row> a){
 int k=0, piv[8];fill(piv,piv+8,-1);
 for(int i=0;i<8&&k<(int)a.size();i++){
  int j=k;while(j<(int)a.size()&&!a[j][i])j++;
  if(j==(int)a.size())continue;
  swap(a[k],a[j]);assert(a[k][i]<25);U u=iv[a[k][i]];a[k]=scaled(a[k],u);
  for(int l=0;l<(int)a.size();l++)if(l!=k&&a[l][i])a[l]=subr(a[l],scaled(a[k],a[l][i]));
  piv[i]=k++;
 }
 vector<Row> r;for(int i=0;i<8;i++)if(piv[i]<0){Row z{};z[i]=1;for(int j=0;j<8;j++)if(piv[j]>=0)z[j]=neg(a[piv[j]][i]);r.push_back(z);}
 return r;
}
Row func(int p,int q,int a,int b){
 Row out{};
 for(int k=0;k<8;k++){
  const U* x=&ux[((p*K+a)*8+k)*ny];
  const U* y=&yf[(q*ny)*K+b];
  U v=0;for(int i=0;i<ny;i++)v=fadd(v,mul(x[i],y[i*K]));
  out[k]=v;
 }return out;
}
int mult(int p,int q){int n=0;for(int i=0;i<ng;i++)n+=bg[q*ng+i]==p;return n;}
void init(const char* f){
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){
  a25[a][b]=scalar(a+b,a/5+b/5);
  m25[a][b]=scalar((a%5)*(b%5)+2*(a/5)*(b/5),a%5*(b/5)+(a/5)*(b%5));
  if(m25[a][b]==1)iv[a]=b;
 }
 bool sq[25]{};for(int a=0;a<25;a++)sq[m25[a][a]]=true;int e=1;while(sq[e])e++;
 for(int a=0;a<625;a++)for(int b=0;b<625;b++){
  int u=a%25,v=a/25,x=b%25,y=b/25;
  A[a][b]=a25[u][x]+25*a25[v][y];
  M[a][b]=a25[m25[u][x]][m25[e][m25[v][y]]]+25*a25[m25[u][y]][m25[v][x]];
  if(A[a][b]==0)ne[a]=b;
 }
 ifstream in(f,ios::binary);assert(in);auto next=[&](){U n;in.read((char*)&n,2);assert(in);return n;};
 auto read=[&](int n){vector<U> r(n);for(auto&v:r)v=next();return r;};
 nx=next();ny=next();ng=next();K=next();assert(next()==E);
 cf=read(8*nx*ny);xf=read(E*nx*K);yf=read(E*ny*K);bg=read(E*ng);
 om=read(R);der=read(ng);frobpos=read(E);assert(in.peek()==EOF);
 ux.resize(E*K*8*ny);
 for(int p=0;p<E;p++)for(int a=0;a<K;a++)for(int k=0;k<8;k++)for(int i=0;i<ny;i++){
  U x=0;for(int j=0;j<nx;j++)x=fadd(x,mul(xf[(p*nx+j)*K+a],cf[(k*nx+j)*ny+i]));
  ux[((p*K+a)*8+k)*ny+i]=x;
 }
 for(int p=0;p<R;p++)for(int q=0;q<R;q++){
  int k=mult(p,q);
  U u1=0,u2=0;for(int i=0;i<ng;i++)if(bg[q*ng+i]==p){
   U c=mul(der[i],mul(om[q],iv[om[p]])); // companion slope is -c; factor X+cY.
   u2=fadd(u2,mul(u1,c));u1=fadd(u1,c);
  }
  rr[0].push_back(func(p,q,k,0));
  rr[1].push_back(func(p,q,k+1,0));
  rr[2].push_back(func(p,q,k,1)); // Valid modulo the value and first P derivative.
  auto aa=func(p,q,k+2,0);
  auto bb=subr(func(p,q,k+1,1),scaled(aa,u1));
  auto cc=subr(subr(func(p,q,k,2),scaled(bb,u1)),scaled(aa,u2));
  rr[3].push_back(aa);rr[4].push_back(bb);rr[5].push_back(cc);
 }
 int i=0;
 for(int a=0;a<25;a++)for(int b=0;b<25;b++)for(int c=0;c<25;c++){
  if((a?a:b?b:c)!=1)continue;
  P3 p={U(a),U(b),U(c)};idp[a+25*b+625*c]=i++;p3.push_back(p);
 }
 assert(i==651);dual.resize(651);
 for(int j=0;j<651;j++){
  int k=0;for(int i=0;i<651;i++){
   U x=0;for(int g=0;g<3;g++)x=fadd(x,mul(p3[i][g],p3[j][g]));
   if(!x){assert(k<26);dual[j][k++]=i;}
  }assert(k==26);
 }
}
Row mix(const vector<Row>& z,const vector<U>& c){
 Row a{};for(int j=0;j<(int)z.size();j++)if(c[j])for(int k=0;k<8;k++)a[k]=fadd(a[k],mul(z[j][k],c[j]));return a;
}
Row mix(const vector<Row>& z,const P3& c){Row a{};for(int k=0;k<8;k++)for(int j=0;j<3;j++)a[k]=fadd(a[k],mul(z[j][k],c[j]));return a;}
void verify(Row c,int regime,int npair,int p,int q){
 rawhits[regime]++;U f=0;for(U a:c)if(a){f=a;break;}assert(f);c=scaled(c,iv[f]);uint64_t key=0;for(auto x:c)key=25*key+x;
 if(tested.count(key)){duplicates[regime]++;return;}
 tested.insert(key);
 int nr=0, r[35]{},s[35]{},sg=0;
 for(int i=0;i<N;i++)if(!lin(c,rr[0][i])){
  nr++;r[i/35]++;s[i%35]++;if(!lin(c,rr[1][i])&&!lin(c,rr[2][i]))sg++;
 }
 assert(nr==npair);
 int deg_first=typ==0?3:typ<=2?4:7,deg_second=typ==0?3:typ<=2?7:9;
 for(int i=0;i<35;i++)if(r[i]>deg_first||s[i]>deg_second){fib[regime]++;return;}
 if(sg>2||(regime==0&&sg)||(regime==1&&sg!=2)||(regime==2&&sg!=1))return;
 if(fv.empty()){
   fv.reserve(E*E);
   for(int i=0;i<E;i++)for(int j=0;j<E;j++)fv.push_back(func(i,j,mult(i,j),0));
 }
 int cnt=0;for(const auto& x:fv)cnt+=!lin(c,x);
 countq4[cnt]++;examined4++;
 if(cnt>=452&&cnt<=456){
  retained++;cout<<"retained "<<regime<<" "<<p<<" "<<q<<" "<<nr<<" "<<sg<<" "<<cnt;
  for(auto v:c)cout<<" "<<v;cout<<endl;
 }
}
void scan(const vector<Row>& b,int regime,int ip,int iq){
 seeds[regime]++;auto n=b.size();dims[n]++;
 if(n==0)return;
 auto good=[&](int c){return regime==0?c==86:regime==2?c>=85&&c<=87:c>=84&&c<=88;};
 if(n==2){
  int s[26]{},base=0;
  for(int i=0;i<N;i++){
   auto a=lin(b[0],rr[0][i]),d=lin(b[1],rr[0][i]);
   if(d)s[mul(neg(a),iv[d])]++;
   else if(a)s[25]++;
   else base++;
  }
  for(int i=0;i<26;i++)if(good(s[i]+base))verify(mix(b,i==25?vector<U>{0,1}:vector<U>{1,U(i)}),regime,s[i]+base,ip,iq);
 }else if(n==3){
  int hist[651]{},s[651]{},base=0;
  for(int i=0;i<N;i++){
   P3 a={lin(b[0],rr[0][i]),lin(b[1],rr[0][i]),lin(b[2],rr[0][i])};U k=a[0]?a[0]:a[1]?a[1]:a[2];
   if(!k){base++;continue;}
   auto z=iv[k];hist[idp[mul(a[0],z)+25*mul(a[1],z)+625*mul(a[2],z)]]++;
  }
  for(int i=0;i<651;i++)if(hist[i])for(int j:dual[i])s[j]+=hist[i];
  for(int i=0;i<651;i++)if(good(s[i]+base))verify(mix(b,p3[i]),regime,s[i]+base,ip,iq);
 }else{
  // Rare exceptional kernels; never skip them.
  assert(n<=4);
  vector<U> coeff(n);
  auto enumerate=[&](auto&& rec,int j,bool nz)->void{
   if(j==(int)n){if(!nz)return;auto c=mix(b,coeff);int s=0;for(const auto &r:rr[0])s+=!lin(c,r);
    if(good(s))verify(c,regime,s,ip,iq);return;}
   for(int i=0;i<(nz?25:2);i++){coeff[j]=i;rec(rec,j+1,nz||i);}
  };
  enumerate(enumerate,0,false);
 }
}
int main(int argc,char** argv){
 assert(argc>=4);typ=atoi(argv[2]);which=atoi(argv[3]);init(argv[1]);
 int pilot=argc>4?atoi(argv[4]):E*E;
 if(which==0||which==3){
  for(int idx=0;idx<pilot;idx++){
   int p=idx/E,q=idx%E,u=frobpos[p]*E+frobpos[q];if(idx>=u)continue;
   int k=mult(p,q);vector<Row>b;
   for(auto r:{func(p,q,k,0),func(p,q,k+1,0),func(p,q,k,1)}){
    Row x{},y{};for(int i=0;i<8;i++){x[i]=r[i]%25;y[i]=r[i]/25;}b.push_back(x);b.push_back(y);
   }scan(kern(b),0,p,q);
  }
 }
 if(which==1||which==3){
  for(int i=0;i<min(pilot,N);i++)for(int j=i+1;j<N;j++){
   if(typ==0&&(i/35==j/35||i%35==j%35))continue; // > fiber degree by multiplicity
   vector<Row>b;for(int k=0;k<3;k++){b.push_back(rr[k][i]);b.push_back(rr[k][j]);}
   scan(kern(b),1,i,j);
  }
 }
 if(which==2||which==3){
  for(int i=0;i<min(pilot,N);i++)for(int z=0;z<=25;z++){
   auto a=rr[3][i],b=rr[4][i],c=rr[5][i];
   Row L1,L2;
   if(z==25){L1=c;L2=b;}else{
    // F2(1,z)=0 and polarized F2 with (0,1)=0 iff a+bz+cz²=b+2cz=0.
    L1=subr(subr(a,scaled(b,neg(z))),scaled(c,neg(mul(z,z))));
    L2=subr(b,scaled(c,neg(mul(2,z))));
   }
   scan(kern({rr[0][i],rr[1][i],rr[2][i],L1,L2}),2,i,z);
  }
 }
 std::cerr<<"type "<<typ<<" regime "<<which<<" seeds "<<seeds[0]<<" "<<seeds[1]<<" "<<seeds[2]<<" dims";
 for(int i=0;i<=8;i++)if(dims[i])std::cerr<<" d"<<i<<"="<<dims[i];
 std::cerr<<" rawHits";for(auto x:rawhits)std::cerr<<" "<<x;
 std::cerr<<" fibers";for(auto x:fib)std::cerr<<" "<<x;
 std::cerr<<" duplicates";for(auto x:duplicates)std::cerr<<" "<<x;
 std::cerr<<" extension count tested "<<examined4<<" retained "<<retained<<" counts";
 for(auto [k,n]:countq4)std::cerr<<" "<<k<<":"<<n;
 std::cerr<<endl;
}

