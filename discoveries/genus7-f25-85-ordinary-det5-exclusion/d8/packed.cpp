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
#ifdef __AVX2__
#include <immintrin.h>
#endif
using namespace std;
using U=uint16_t;using Row=array<U,8>;
constexpr int E=595,R=35,N=1225;
U a25[25][25],m25[25][25],ne[625],iv[25],A[625][625],M[625][625];
int scalar(int a,int b){return a%5+5*(b%5);}
U neg(U a){return ne[a];}
U fadd(U a,U b){return A[a][b];}
U sub(U a,U b){return A[a][ne[b]];}
U mul(U a,U b){return M[a][b];}
using P3=array<U,3>; using P4=array<U,4>;
int nx,ny,ng,K,typ;
vector<U> cf,xf,yf,bg,om,der,frobpos,ux;
vector<Row> rr[6];vector<Row> fv;
uint32_t packmul[25][625];
uint32_t pack(U x){return (x%5)+((x/5%5)<<8)+((x/25%5)<<16)+((uint32_t(x/125))<<24);}
bool packed0(const Row& a,const Row& x){
 uint32_t u=0;for(int k=0;k<8;k++)u+=packmul[a[k]][x[k]];
 constexpr uint32_t m=0x00ff00ff;
 uint32_t q0=u&m,q1=(u>>8)&m;
 return q0==5*(((q0*13)>>6)&m)&&q1==5*(((q1*13)>>6)&m);
}
vector<P3> p3; vector<P4> p4; vector<array<uint16_t,651>> dual4; vector<int> sel4; vector<array<int,26>> dual;
array<int,15625> idp{};
uint64_t dims[9]{},seeds[3]{},rawhits[3]{},fib[3]{},duplicates[3]{};
unordered_set<uint64_t> tested;
map<int,int> countq4;
uint64_t examined4=0,retained=0;
int which=3;bool alt=false;
constexpr int PAD=(N+31)&~31;
alignas(32) uint8_t projection[8][25][2][PAD];
int select2[25][25],select3[15625];
void evaluate(const Row &v,uint8_t *out){
#ifdef __AVX2__
 const auto map=_mm256_setr_epi8(0,1,2,3,4,0,1,2,3,4,0,1,2,3,4,0,
  0,1,2,3,4,0,1,2,3,4,0,1,2,3,4,0);
 const auto f15=_mm256_set1_epi8(15), f14=_mm256_set1_epi8(14),f29=_mm256_set1_epi8(29),f30=_mm256_set1_epi8(30);
 for(int i=0;i<PAD;i+=32){
  auto a=_mm256_setzero_si256(), b=a;
  for(int j=0;j<8;j++){
   a=_mm256_add_epi8(a,_mm256_load_si256((const __m256i*)(projection[j][v[j]][0]+i)));
   b=_mm256_add_epi8(b,_mm256_load_si256((const __m256i*)(projection[j][v[j]][1]+i)));
  }
  auto rem=[&](__m256i x){x=_mm256_sub_epi8(x,_mm256_and_si256(f30,_mm256_cmpgt_epi8(x,f29)));
    x=_mm256_sub_epi8(x,_mm256_and_si256(f15,_mm256_cmpgt_epi8(x,f14)));return _mm256_shuffle_epi8(map,x);};
  a=rem(a);b=rem(b);auto c=_mm256_add_epi8(b,b);
  _mm256_storeu_si256((__m256i*)(out+i),_mm256_add_epi8(a,_mm256_add_epi8(b,_mm256_add_epi8(c,c))));
 }
#else
 for(int i=0;i<N;i++){U a=0;for(int j=0;j<8;j++)a=A[a][M[v[j]][rr[0][i][j]]];out[i]=a;}
#endif
}
U lin(const Row &a,const Row &b) {
 U x=0;for(int k=0;k<8;k++)x=fadd(x,mul(a[k],b[k]));return x;
}
Row scaled(Row x,U a){for(auto &v:x)v=mul(v,a);return x;}
Row subr(Row x,const Row& y){for(int i=0;i<8;i++)x[i]=sub(x[i],y[i]);return x;}
vector<Row> kern(vector<Row> a){
 if(alt){reverse(a.begin(),a.end());for(auto&v:a)reverse(v.begin(),v.end());}
 int k=0, piv[8];fill(piv,piv+8,-1);
 for(int i=0;i<8&&k<(int)a.size();i++){
  int j=k;while(j<(int)a.size()&&!a[j][i])j++;
  if(j==(int)a.size())continue;
  swap(a[k],a[j]);assert(a[k][i]<25);U u=iv[a[k][i]];a[k]=scaled(a[k],u);
  for(int l=0;l<(int)a.size();l++)if(l!=k&&a[l][i])a[l]=subr(a[l],scaled(a[k],a[l][i]));
  piv[i]=k++;
 }
 vector<Row> r;for(int i=0;i<8;i++)if(piv[i]<0){Row z{};z[i]=1;for(int j=0;j<8;j++)if(piv[j]>=0)z[j]=neg(a[piv[j]][i]);if(alt)reverse(z.begin(),z.end());r.push_back(z);}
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
 for(int a=0;a<25;a++)for(int b=0;b<625;b++)packmul[a][b]=pack(M[a][b]);
 for(int x=0;x<33;x++)assert(((x*13)>>6)==x/5);
 for(int i=0;i<50000;i++){
  Row a,b;for(int j=0;j<8;j++){a[j]=((int64_t(i)*i)%1723+7*j*j+5*j*i)%25;b[j]=((int64_t(i)*i)%619+36*j*j+i*j+9*i)%625;}
  assert(packed0(a,b)==!lin(a,b));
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
  if(alt){
   // Compute the same jets instead from a univariate restriction along
   // X=t, Y=z*t, testing several distinct transverse z values per point.
   int ix=p*35+q, count=0;
   const auto v0=rr[0][ix],v1=rr[1][ix],v2=rr[2][ix];
   auto singular=kern({v0,v1,v2});assert(singular.size()==5);
   for(int z=0;z<25&&count<6;z++){
    U zp[K];zp[0]=1;for(int j=1;j<K;j++)zp[j]=mul(zp[j-1],z);
    auto dir=[&](int n){
     Row r{};
     for(int j=0;j<=n;j++)r=subr(r,scaled(func(p,q,n-j,j),neg(zp[j])));
     return r;
    };
    auto a0=dir(k);int c=0;while(c<8&&!v0[c])c++;assert(c<8);
    if(!a0[c])continue;
    U sc=mul(a0[c],iv[v0[c]]);assert(a0==scaled(v0,sc));
    if(z)assert(kern({v0,v1,dir(k+1)})==singular);
    auto a2=dir(k+2);
    auto expected=subr(subr(aa,scaled(bb,neg(z))),scaled(cc,neg(zp[2])));
    auto off=subr(a2,scaled(expected,sc));
    for(auto b:singular)assert(!lin(b,off));
    count++;
   }
   assert(count==6);
  }
 }
 int i=0;
 for(int a=0;a<25;a++)for(int b=0;b<25;b++)for(int c=0;c<25;c++){
  if((a?a:b?b:c)!=1)continue;
  P3 p={U(a),U(b),U(c)};idp[a+25*b+625*c]=i++;p3.push_back(p);
 }
 assert(i==651);dual.resize(651);
 for(int j=0;j<8;j++)for(int a=0;a<25;a++)for(int i=0;i<N;i++){
    auto v=mul(a,rr[0][i][j]);projection[j][a][0][i]=v%5;projection[j][a][1][i]=v/5;
 }
 for(int a=0;a<25;a++)for(int b=0;b<25;b++)select2[a][b]=b?mul(neg(a),iv[b]):a?25:26;
 for(int a=0;a<25;a++)for(int b=0;b<25;b++)for(int c=0;c<25;c++){
    auto f=a?a:b?b:c;int id=a+25*b+625*c;
    select3[id]=!f?651:idp[mul(a,iv[f])+25*mul(b,iv[f])+625*mul(c,iv[f])];
 }
 for(int x=0;x<25;x++){
   Row z;for(int j=0;j<8;j++)z[j]=(x*x+3*j*j+x*j)%25;
   uint8_t v[PAD];evaluate(z,v);
   for(int i=0;i<N;i++) assert(v[i]==lin(z,rr[0][i]));
 }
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

int n4id(P4 z){return z[0]+25*z[1]+625*z[2]+15625*z[3];}
void init4(){
 if(!p4.empty())return;
 sel4.resize(390625);
 for(int k=0;k<390625;k++){P4 z={U(k%25),U(k/25%25),U(k/625%25),U(k/15625)};U v=0;
   for(U a:z)if(a){v=a;break;} if(v==1){sel4[k]=p4.size();p4.push_back(z);}
 }
 assert(p4.size()==16276);dual4.resize(p4.size());sel4[0]=16276;
 for(int k=1;k<390625;k++){
   P4 z={U(k%25),U(k/25%25),U(k/625%25),U(k/15625)};U v=0;for(U a:z)if(a){v=a;break;}
   for(auto &a:z)a=mul(a,iv[v]);sel4[k]=sel4[n4id(z)];
 }
 for(int j=0;j<(int)p4.size();j++){
  const auto a=p4[j];int seen=0;
  for(int first=0;first<4;first++){
   int dep=-1;
   for(int k=first+1;k<4;k++)if(a[k]){dep=k;break;}
   if(dep<0&&a[first])continue;
   P4 z{};z[first]=1;
   auto walk=[&](auto&& rec,int k,U s)->void{
    if(k==4){
     if(dep>=0)z[dep]=mul(ne[s],iv[a[dep]]);
     assert(seen<651);dual4[j][seen++]=sel4[n4id(z)];
     return;
    }
    if(k==dep){rec(rec,k+1,s);return;}
    for(int v=0;v<25;v++){z[k]=v;rec(rec,k+1,fadd(s,mul(a[k],v)));}
   };walk(walk,first+1,a[first]);
  }
  assert(seen==651);
 }
}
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
 int cnt=0;for(const auto& x:fv)if(packed0(c,x)&&++cnt==470)break;
 countq4[cnt]++;examined4++;
 if(cnt>=465&&cnt<=469){
  retained++;cout<<"retained "<<regime<<" "<<p<<" "<<q<<" "<<nr<<" "<<sg<<" "<<cnt;
  for(auto v:c)cout<<" "<<v;cout<<endl;
 }
}
void scan(const vector<Row>& b,int regime,int ip,int iq){
 seeds[regime]++;auto n=b.size();dims[n]++;
 if(n==0)return;
 auto good=[&](int c){return regime==0?c==85:regime==2?c>=84&&c<=86:c>=83&&c<=87;};
 if(n==2){
  int s[27]{};uint8_t a[PAD],d[PAD];evaluate(b[0],a);evaluate(b[1],d);
  for(int i=0;i<N;i++)s[select2[a[i]][d[i]]]++;
  for(int i=0;i<26;i++)if(good(s[i]+s[26]))verify(mix(b,i==25?vector<U>{0,1}:vector<U>{1,U(i)}),regime,s[i]+s[26],ip,iq);
 }else if(n==3){
  int hist[652]{},s[651]{};uint8_t a[PAD],d[PAD],c[PAD];evaluate(b[0],a);evaluate(b[1],d);evaluate(b[2],c);
  for(int i=0;i<N;i++)hist[select3[a[i]+25*d[i]+625*c[i]]]++;
  for(int i=0;i<651;i++)if(hist[i])for(int j:dual[i])s[j]+=hist[i];
  for(int i=0;i<651;i++)if(good(s[i]+hist[651]))verify(mix(b,p3[i]),regime,s[i]+hist[651],ip,iq);
 }else if(n==4){
  init4();vector<int> hist(16277),s(16276);uint8_t a[4][PAD];
  for(int i=0;i<4;i++)evaluate(b[i],a[i]);
  for(int i=0;i<N;i++)hist[sel4[a[0][i]+25*a[1][i]+625*a[2][i]+15625*a[3][i]]]++;
  for(int i=0;i<16276;i++)if(hist[i])for(int j:dual4[i])s[j]+=hist[i];
  for(int i=0;i<16276;i++)if(good(s[i]+hist[16276])){
   const auto &z=p4[i];verify(mix(b,vector<U>(z.begin(),z.end())),regime,s[i]+hist[16276],ip,iq);
  }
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
 assert(argc>=4);typ=atoi(argv[2]);which=atoi(argv[3]);alt=argc>5;init(argv[1]);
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


