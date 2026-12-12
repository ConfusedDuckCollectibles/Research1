#include <immintrin.h>
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
using U=uint8_t;const int q=25;
struct Task{int k,b,w,p;array<int,7> a;array<int,6>s;int v[45][6];};
struct Col{alignas(32) U ac[64];array<int,3> id;};
int mul(int a,int b){int x=a%5,y=a/5,u=b%5,v=b/5;return (x*u+2*y*v)%5+5*((x*v+y*u)%5);}
int add(int a,int b){return (a%5+b%5)%5+5*((a/5+b/5)%5);}
U enc(int a){return a%5+16*(a/5);}
alignas(32) U aL[32],bL[32],cL[32];
void init(){for(int i=0;i<32;i++){int j=i%16;aL[i]=j*j%5;bL[i]=5-(2*j*j%5);int v=j%5;cL[i]=(v==0?0:v==1||v==4?1:2);}}
inline __m256i cls(__m256i p,__m256i q){
 auto x=_mm256_add_epi8(p,q),mask=_mm256_set1_epi8(15);
 auto a=_mm256_and_si256(x,mask);
 auto b=_mm256_and_si256(_mm256_srli_epi16(x,4),mask);
 auto z=_mm256_add_epi8(_mm256_shuffle_epi8(_mm256_load_si256((__m256i*)aL),a),_mm256_shuffle_epi8(_mm256_load_si256((__m256i*)bL),b));
 return _mm256_shuffle_epi8(_mm256_load_si256((__m256i*)cL),z);
}
inline pair<unsigned,unsigned> cnt(__m256i c,unsigned m){
 auto a=(unsigned)_mm256_movemask_epi8(_mm256_cmpeq_epi8(c,_mm256_set1_epi8(1)))&m;
 auto b=(unsigned)_mm256_movemask_epi8(_mm256_cmpeq_epi8(c,_mm256_set1_epi8(2)))&m;
 unsigned z=__builtin_popcount(m)-__builtin_popcount(a|b);
 return {2*__builtin_popcount(b)+z,2*__builtin_popcount(a)+z};
}

struct W{int k,w,v[46][7];};
struct B4{alignas(32) U ac[64];array<int,4> id;};
int main(int argc,char**argv){
 init();ifstream f("alltasks");int n,d,nr,eta;f>>n>>d>>nr>>eta;assert(n==46&&d==1296&&eta==5);
 vector<W>T(nr);for(auto&t:T){f>>t.k>>t.w;for(auto &r:t.v)for(int &x:r)f>>x;}
 assert(f.good());int lo=argc>1?atoi(argv[1]):0,hi=argc>2?atoi(argv[2]):nr;
 #pragma omp parallel for schedule(dynamic)
 for(int x=lo;x<hi;x++){
  auto&t=T[x];
  auto make=[&](int off,int a,int b,int c,int d){B4 C{};C.id={a,b,c,d};for(int j=0;j<46;j++){
    int e=off==0?0:mul(d,t.v[j][off+3]);
    C.ac[j]=enc(add(add(mul(a,t.v[j][off]),mul(b,t.v[j][off+1])),add(mul(c,t.v[j][off+2]),e)));}return C;};
  vector<B4>L,R,R2;R.reserve(390625);
  for(int i=0;i<q;i++)for(int j=0;j<q;j++)for(int k=0;k<q;k++)for(int z=0;z<q;z++)R.push_back(make(3,i,j,k,z));
  for(int a=0;a<q;a++)for(int b=0;b<q;b++)L.push_back(make(0,1,a,b,0));
  for(int a=0;a<q;a++)L.push_back(make(0,0,1,a,0));L.push_back(make(0,0,0,1,0));
  for(int a=0;a<q;a++)for(int b=0;b<q;b++)for(int c=0;c<q;c++)R2.push_back(make(3,1,a,b,c));
  for(int a=0;a<q;a++)for(int b=0;b<q;b++)R2.push_back(make(3,0,1,a,b));
  for(int a=0;a<q;a++)R2.push_back(make(3,0,0,1,a));R2.push_back(make(3,0,0,0,1));
  assert(L.size()*R.size()+R2.size()==254313151);
  vector<string>w;
  auto check=[&](const B4&A,const B4&B){
   auto a0=_mm256_load_si256((__m256i*)A.ac),b0=_mm256_load_si256((__m256i*)B.ac);
   auto [p,m]=cnt(cls(a0,b0),0xffffffffu);if(p>8&&m>8)return;
   auto [p2,m2]=cnt(cls(_mm256_load_si256((__m256i*)(A.ac+32)),_mm256_load_si256((__m256i*)(B.ac+32))),16383);
   p+=p2;m+=m2;if(p>8&&m>8)return;
   ostringstream s;s<<"hit "<<x<<' '<<t.k<<' '<<(p<m?1:-1)<<' '<<92-min(p,m);
   for(int i=0;i<3;i++)s<<' '<<A.id[i];for(int i:B.id)s<<' '<<i;
   w.push_back(s.str());
  };
  for(const auto&a:L)for(const auto&b:R)check(a,b);
  auto zero=make(0,0,0,0,0);for(const auto&b:R2)check(zero,b);
  #pragma omp critical
  {cout<<x<<' '<<t.k<<" orbit "<<t.w<<" count "<<w.size()<<endl;for(auto &s:w)cout<<s<<endl;}
 }
}
