#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <immintrin.h>
#include <omp.h>
using namespace std;
constexpr int p=101, n=60;
int X[n],Y[n],ch[p],X1[p][n],X2[p][n],X3[p][n];
alignas(64) signed char Shift[p][128];
int md(int x){return (x%p+p)%p;}
int F(int x){return md(x*x*x+x+35);}
int plain(int s,int c3,int c2,int c1,int c0){
 // s==101 means B=1; s==102 means B=0; otherwise B=x+s.
 int T=ch[c3];
 for(int i=0;i<n;++i){
  int x=X[i],u=md(((c3*x+c2)*x+c1)*x+c0);
  int v=md(Y[i]*(s==102?0:s==101?1:x+s));
  T+=ch[md(u+v)]+ch[md(u-v)];
 }
 return T;
}
struct Result{long long groups=0, hits=0; int best=0;array<int,4> coeff;};
Result scan(int s, int mode, int cutoff){
 Result ret;
 alignas(64) signed char table[n][p][128], lut[n][128]{};
 for(int i=0;i<n;++i){
  int x=X[i],v=md(Y[i]*(s==102?0:s==101?1:x+s));
  for(int a=0;a<p;++a)lut[i][a]=ch[md(a+v)]+ch[md(a-v)];
  if(mode==0)for(int k=0;k<p;++k)for(int j=0;j<128;++j)table[i][k][j]=lut[i][(k+j)%p];
 }
 const int lo=(s>=101?1:0), hi=(s==102?1:50);
 for(int c3=lo;c3<=hi;++c3){
  auto origin=_mm512_set1_epi8(ch[c3]);
  for(int c2=0;c2<p;++c2){
   int B[n];for(int i=0;i<n;++i){int w=X3[c3][i]+X2[c2][i];B[i]=w>=p?w-p:w;}
   for(int c1=0;c1<p;++c1){
    auto S0=origin,S1=origin;
    for(int i=0;i<n;++i){
     int k=B[i]+X1[c1][i]; k=k>=p?k-p:k;
     __m512i L0,L1;
     if(mode==0){
      L0=_mm512_load_si512(table[i][k]);
      L1=_mm512_load_si512(table[i][k]+64);
     }else{
      auto U=_mm512_load_si512(lut[i]),V=_mm512_load_si512(lut[i]+64);
      L0=_mm512_permutex2var_epi8(U,_mm512_load_si512(Shift[k]),V);
      L1=_mm512_permutex2var_epi8(U,_mm512_load_si512(Shift[k]+64),V);
     }
     S0=_mm512_add_epi8(S0,L0);S1=_mm512_add_epi8(S1,L1);
    }
    if(c3==lo && (c2==0||c2==59) && c1%8==0){
     alignas(64) signed char vals[128];_mm512_store_si512(vals,S0);_mm512_store_si512(vals+64,S1);
     for(int j=0;j<p;++j)assert(vals[j]==plain(s,c3,c2,c1,j));
    }
    ++ret.groups;
    auto R0=_mm512_abs_epi8(S0),R1=_mm512_abs_epi8(S1);
    auto crit=_mm512_set1_epi8(min(cutoff,ret.best+1));
    uint64_t h0=_mm512_cmpge_epi8_mask(R0,crit),h1=_mm512_cmpge_epi8_mask(R1,crit)&((1ULL<<37)-1);
    if(h0||h1){
     alignas(64) signed char vals[128];_mm512_store_si512(vals,S0);_mm512_store_si512(vals+64,S1);
     for(int j=0;j<2;++j){
      uint64_t H=(j?h1:h0);
      while(H){
       int c0=j*64+__builtin_ctzll(H);H &= H-1;
       int T=vals[c0];assert(T==plain(s,c3,c2,c1,c0));
       if(abs(T)>ret.best){ret.best=abs(T);ret.coeff={c3,c2,c1,c0};}
       if(abs(T)>=cutoff){
        ++ret.hits;
        #pragma omp critical
        {printf("HIT B %d A %d %d %d %d score %d\n",s,c3,c2,c1,c0,T);fflush(stdout);}
       }
      }
     }
    }
   }
  }
 }
 return ret;
}
int main(int argc,char** argv){
 int mode=argc>1?atoi(argv[1]):0, l=argc>2?atoi(argv[2]):0,u=argc>3?atoi(argv[3]):103,cut=argc>4?atoi(argv[4]):56;
 assert(0<=l&&l<u&&u<=103&&(mode==0||mode==1));
 fill(ch,ch+p,-1);ch[0]=0;for(int i=1;i<p;++i)ch[i*i%p]=1;
 int m=0;for(int x=0;x<p;++x){
  assert(F(x));
  for(int y=1;y<=50;++y)if(y*y%p==F(x)){assert(m<n);X[m]=x;Y[m++]=y;}
 }assert(m==n);
 for(int a=0;a<p;++a){
   for(int j=0;j<128;++j)Shift[a][j]=(a+j)%p;
   for(int i=0;i<n;++i){int x=X[i];X1[a][i]=md(a*x);X2[a][i]=md(a*x*x);X3[a][i]=md(a*x*x*x);}
 }
 #pragma omp parallel for schedule(dynamic)
 for(int b=l;b<u;++b){
  auto r=scan(b,mode,cut);
  auto c=r.coeff;
  #pragma omp critical
  {printf("DONE B %d groups %lld high %lld max %d A %d %d %d %d\n",b,r.groups,r.hits,r.best,c[0],c[1],c[2],c[3]);fflush(stdout);}
 }
}
