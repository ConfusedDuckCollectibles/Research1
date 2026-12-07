#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <cstdint>
#include <cstdio>
#include <immintrin.h>
#include <omp.h>
using namespace std;
constexpr int p=101,N=64;
int a,b,u,v,d,w,NP;
int Chi[p],inv[p],T[N],Y[N],IT2[N],X1[p][N],X2[p][N];
alignas(64) signed char Shift[p][128];
int md(int i){return (i%p+p)%p;}
int fx(int x){return md(x*x*x+a*x+b);}
struct Result{long long groups=0,hits=0;};
Result run(int B,int cutoff){
 Result stats;
 int b2=(B<101), b1=B<101?B:(B==101?1:0);
 int l=B==102?1:0,h=B==102?1:100;
 for(int b0=l;b0<=h;++b0){
  alignas(64) signed char L[N][128]{};
  for(int i=0;i<NP;++i){
   int t=T[i],y=Y[i];
   int B=md((b2*t+b1)*t+b0), num=md(b0*v+(b0*d+b1*v)*t);
   int g=md((num+B*y)*IT2[i]),hh=md((num-B*y)*IT2[i]);
   for(int j=0;j<p;++j)L[i][j]=Chi[md(j+g)]+(y?Chi[md(j+hh)]:0);
  }
  int offs=md(b0*w+b1*d+b2*v);
  int atP=Chi[md(2*b0*v)];
  alignas(64) signed char atM[128];
  for(int j=0;j<128;++j)atM[j]=Chi[md(j-offs)];
#if defined(__AVX512VBMI__)
  auto MM0=_mm512_load_si512(atM),MM1=_mm512_load_si512(atM+64);
#endif
  for(int c2=b2?0:1;c2<p;++c2){
#if defined(__AVX512VBMI__)
   auto base=_mm512_set1_epi8(Chi[c2]+atP);
#endif
   for(int c1=0;c1<p;++c1){
    alignas(64) signed char out[128];
#if defined(__AVX512VBMI__)
    auto S0=_mm512_add_epi8(base,MM0),S1=_mm512_add_epi8(base,MM1);
    for(int i=0;i<NP;++i){
     int k=X1[c1][i]+X2[c2][i];if(k>=p)k-=p;
     auto U=_mm512_load_si512(L[i]),V=_mm512_load_si512(L[i]+64);
     auto R=_mm512_permutex2var_epi8(U,_mm512_load_si512(Shift[k]),V);
     auto S=_mm512_permutex2var_epi8(U,_mm512_load_si512(Shift[k]+64),V);
     S0=_mm512_add_epi8(S0,R);S1=_mm512_add_epi8(S1,S);
    }
    _mm512_store_si512(out,S0); _mm512_store_si512(out+64,S1);
    auto lim=_mm512_set1_epi8(cutoff);
    uint64_t h0=_mm512_cmpge_epi8_mask(_mm512_abs_epi8(S0),lim);
    uint64_t h1=_mm512_cmpge_epi8_mask(_mm512_abs_epi8(S1),lim)&((1ULL<<37)-1);
#else
    for(int j=0;j<128;++j)out[j]=Chi[c2]+atP+atM[j];
    for(int i=0;i<NP;++i){
     int k=X1[c1][i]+X2[c2][i];if(k>=p)k-=p;
     for(int j=0;j<128;++j)out[j]+=L[i][int(Shift[k][j])];
    }
    uint64_t h0=0,h1=0;
    for(int j=0;j<101;++j)if(abs(out[j])>=cutoff){
     if(j<64)h0|=1ULL<<j;else h1|=1ULL<<(j-64);
    }
#endif
    if(b0==l&&c2==(b2?0:1)&&(c1==1||c1==51)){
     for(int c0=0;c0<p;++c0){
      int q=Chi[c2]+atP+Chi[md(c0-b0*w-b1*d-b2*v)];
      for(int i=0;i<NP;++i){
       int t=T[i],y=Y[i],n=md(((c2*t+c1)*t+c0)*t*t+b0*v+(b0*d+b1*v)*t);
       int by=md(((b2*t+b1)*t+b0)*y);
       q+=Chi[md(n+by)]+(y?Chi[md(n-by)]:0);
      }
      assert(q==out[c0]);
     }
    }
    ++stats.groups;
    if(h0||h1){
     for(int g=0;g<2;++g){
      auto pending=g?h1:h0;
      while(pending){
       int c0=g*64+__builtin_ctzll(pending);pending &= pending-1;++stats.hits;
       #pragma omp critical
       {printf("HIT %d %d %d %d %d %d %d\n",b2,b1,b0,c2,c1,c0,out[c0]);}
      }
     }
    }
   }
  }
 }
 return stats;
}
int main(int argc,char**argv){
 assert(argc>=5);
 a=atoi(argv[1]);b=atoi(argv[2]);u=atoi(argv[3]);v=atoi(argv[4]);
 int lo=argc>5?atoi(argv[5]):0,hi=argc>6?atoi(argv[6]):103,cut=argc>7?atoi(argv[7]):50;
 assert(v&&md(v*v-fx(u))==0);
 for(int i=1;i<p;++i)for(int j=1;j<p;++j)if(i*j%p==1)inv[i]=j;
 fill(Chi,Chi+p,-1);Chi[0]=0;for(int y=1;y<p;++y)Chi[y*y%p]=1;
 d=md((3*u*u+a)*inv[md(2*v)]);w=md((3*u-d*d)*inv[md(2*v)]);
 NP=0;
 for(int x=0;x<p;++x)if(x!=u)for(int y=0;y<=50;++y)if(md(y*y-fx(x))==0){
  T[NP]=md(x-u);Y[NP]=y;IT2[NP++]=inv[md((x-u)*(x-u))];
 }
 for(int j=0;j<p;++j){
  for(int k=0;k<128;++k)Shift[j][k]=(j+k)%p;
  for(int i=0;i<NP;++i){X1[j][i]=md(j*T[i]);X2[j][i]=md(j*T[i]*T[i]);}
 }
 printf("BASE %d %d %d %d\n",a,b,u,v);
 #pragma omp parallel for schedule(dynamic)
 for(int k=lo;k<hi;++k){
  auto r=run(k,cut);
  #pragma omp critical
  {printf("DONE %d %lld %lld\n",k,r.groups,r.hits);fflush(stdout);}
 }
}
