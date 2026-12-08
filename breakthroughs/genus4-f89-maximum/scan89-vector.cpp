#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <omp.h>
#include <immintrin.h>
using namespace std;
#ifndef TARGET
#define TARGET 162
#endif
constexpr int p=89,n=108,T=p*p*p,F=T*p;
using U=uint32_t;
using W=array<int,3>;
using Mat=array<array<int,6>,6>;
W image(const Mat& m,W x,int base){W r{};for(int i=0;i<3;i++)for(int j=0;j<3;j++)r[i]+=m[i+base][j+base]*x[j];for(auto& v:r)v%=p;return r;}
int norm(W& x){for(int v:x)if(v){int t=1;while(v*t%p!=1)++t;for(int& u:x)u=u*t%p;return t;}return 0;}
alignas(64) std::array<uint32_t,(F+15)/16> counts;
U raw[n][6][p];
static inline U id(U v){return (v&255)+p*((v>>8&255)+p*((v>>16&255)+p*(v>>24)));}
static inline U addp(U a,U b){U s=a+b;return s-89u*(((s+0x27272727u)&0x80808080u)>>7);}
static inline U pack(int a,int b,int c,int d){return U(a)|(U(b)<<8)|(U(c)<<16)|(U(d)<<24);}
static inline int num(U v){U x=id(v);return (counts[x>>4]>>(2*(x&15)))&3;}
static inline void set(U key,int val){counts[key>>4]|=(uint32_t(val)<<(2*(key&15)));}
struct alignas(64) Dat{U x[112];};
static inline __m512i packed_sum(__m512i a,__m512i b){
 auto s=_mm512_add_epi32(a,b);
 auto adjust = _mm512_srli_epi32(_mm512_and_si512(_mm512_add_epi32(s,_mm512_set1_epi32(0x27272727)),_mm512_set1_epi32(0x80808080)),7);
 return _mm512_sub_epi32(s,_mm512_mullo_epi32(adjust,_mm512_set1_epi32(89)));
}
static inline __m512i lookup(__m512i w){
 auto mask=_mm512_set1_epi32(0x00ff00ff);
 auto k=_mm512_add_epi32(_mm512_and_si512(w,mask),_mm512_mullo_epi32(_mm512_and_si512(_mm512_srli_epi32(w,8),mask),_mm512_set1_epi32(89)));
 auto key=_mm512_add_epi32(_mm512_and_si512(k,_mm512_set1_epi32(0xffff)),_mm512_mullo_epi32(_mm512_srli_epi32(k,16),_mm512_set1_epi32(7921)));
 auto v=_mm512_i32gather_epi32(_mm512_srli_epi32(key,4),counts.data(),4);
 return _mm512_and_si512(_mm512_srlv_epi32(v,_mm512_slli_epi32(_mm512_and_si512(key,_mm512_set1_epi32(15)),1)),_mm512_set1_epi32(3));
}
int main(int argc,char**argv){
 if(argc<3)return 1;
 int a0=atoi(argv[1]),b0=atoi(argv[2]),beg=argc>3?atoi(argv[3]):0,end=argc>4?atoi(argv[4]):100000;
 vector<Mat> syms;
 char sy[24];snprintf(sy,sizeof(sy),"sym%d%d.txt",a0,b0);FILE*sf=fopen(sy,"r");assert(sf);
 int nm;assert(fscanf(sf,"%d",&nm)==1);for(int j=0;j<nm;++j){Mat m{};for(auto& row:m)for(auto& t:row)assert(fscanf(sf,"%d",&t)==1);syms.push_back(m);}fclose(sf);
 char s[40];snprintf(s,sizeof(s),"m%d%d.txt",a0,b0);FILE*fp=fopen(s,"r");assert(fp);
 for(int j=0;j<n;j++)for(int i=0;i<6;i++){
  int a,b,c,d;assert(fscanf(fp,"%d%d%d%d",&a,&b,&c,&d)==4);
  for(int t=0;t<p;t++)raw[j][i][t]=pack(a*t%p,b*t%p,c*t%p,d*t%p);
 }
 fclose(fp);
 int invcube[p];for(int z=1;z<p;++z){int c=z*z*z%p;int i=1;while(i*c%p!=1)++i;invcube[z]=i;}
 for(int d=0;d<p;d++)for(int c=0;c<p;c++)for(int b=0;b<p;b++){
  unsigned char roots[p];for(int a=0;a<p;a++)roots[a]=(a==0);
  // With leading a as the fastest-varying coefficient; z=0 is a root iff d==0.
  if(d==0)for(auto &a:roots)++a;
  for(int z=1;z<p;z++){
   int iv=invcube[z];
   int u=(-(b*z*z+c*z+d)*iv)%p;
   ++roots[u<0?u+p:u];
  }
  for(int a=0;a<p;a++)if(a||b||c||d){assert(roots[a]<=3);set(id(pack(a,b,c,d)),roots[a]);}
 }
 vector<Dat> right(T);
 for(int a=0;a<p;a++)for(int b=0;b<p;b++)for(int c=0;c<p;c++){
  auto& V=right[(a*p+b)*p+c];
  for(int j=0;j<n;j++)V.x[j]=addp(raw[j][3][a],addp(raw[j][4][b],raw[j][5][c]));
 }
 vector<array<int,3>> left;
 left.push_back({0,0,0});
 for(int a=0;a<p;a++)for(int b=0;b<p;b++)for(int c=0;c<p;c++)if((a?a:(b?b:c))==1)left.push_back({a,b,c});
 if(end>(int)left.size())end=left.size();
 long long tested=0,hits=0;int vmax=0;
 #pragma omp parallel for schedule(dynamic) reduction(+:tested,hits) reduction(max:vmax)
 for(int l=beg;l<end;l++){
   auto [a,b,c]=left[l];
   vector<pair<int,int>> stab;bool skip=false;
   for(int j=0;j<(int)syms.size();++j){W rr=image(syms[j],left[l],0);int alpha=norm(rr);if(rr<left[l]){skip=true;break;}if(rr==left[l])stab.push_back({j,alpha});}
   if(skip)continue;
   Dat L{}; for(int j=0;j<n;j++)L.x[j]=addp(raw[j][0][a],addp(raw[j][1][b],raw[j][2][c]));
   for(int r=0;r<T;r++){
    int d=r/(p*p),e=r/p%p,f=r%p;
    if(!l&&(d?d:(e?e:f))!=1)continue;
    if(stab.size()>1){bool xskip=false;for(auto [j,alpha]:stab){W g=image(syms[j],W{d,e,f},3);if(!l)norm(g);else for(int& h:g)h=h*alpha%p;if(g<W{d,e,f}){xskip=true;break;}}if(xskip)continue;}
    const Dat &R=right[r];
    tested++;
    __m512i sum=_mm512_setzero_si512();__mmask16 bad=0;
    for(int i=0;i<80;i+=16){
      auto w=packed_sum(_mm512_load_si512(L.x+i),_mm512_load_si512(R.x+i));
      sum=_mm512_add_epi32(sum,lookup(w));
      bad|=_mm512_cmpeq_epi32_mask(w,_mm512_setzero_si512());
    }
    int v=_mm512_reduce_add_epi32(sum);
    if(bad||v+84<TARGET||v>TARGET)continue;
    sum=_mm512_setzero_si512();
    for(int i=80;i<112;i+=16){
     auto w=packed_sum(_mm512_load_si512(L.x+i),_mm512_load_si512(R.x+i));
     auto mask=i==96?0xfff:0xffff;
     sum=_mm512_add_epi32(sum,_mm512_maskz_mov_epi32(mask,lookup(w)));
     bad|=mask&_mm512_cmpeq_epi32_mask(w,_mm512_setzero_si512());
    }
    if(bad)continue;
    v+=_mm512_reduce_add_epi32(sum);
    if(v>vmax)vmax=v;
    if(v==TARGET){
      hits++;
      #pragma omp critical
      printf("HIT base %d bundle %d c=%d,%d,%d,%d,%d,%d\n",a0,b0,a,b,c,d,e,f);
    }
   }
 }
 printf("base %d bundle %d charts [%d,%d) tested=%lld hits=%lld nonzero-model maximum=%d\n",a0,b0,beg,end,tested,hits,vmax);
}
