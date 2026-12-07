#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <immintrin.h>
using namespace std;
constexpr int q=167;
int ch[q],X[100],Y[100],n,L[q][100],Q[q][100],C[q][100];
int md(int x){return (x%q+q)%q;}
int score(int b,int a3,int a2,int a1,int a0){
 int s=ch[a3];
 for(int i=0;i<n;i++){int x=X[i],y=Y[i],t=md((b==168?0:b==167?1:x+b)*y),r=md(((a3*x+a2)*x+a1)*x+a0);s+=ch[md(r+t)]+(y?ch[md(r-t)]:0);}
 return s;
}
int main(int argc,char**argv){
 assert(argc==6);
 int A=atoi(argv[1]),B=atoi(argv[2]),lo=atoi(argv[3]),hi=atoi(argv[4]),cut=atoi(argv[5]);
 assert((4*A*A*A+27*B*B)%q && lo>=0 && hi<=169&&lo<hi&&cut>0);
 fill(ch,ch+q,-1);ch[0]=0;for(int a=1;a<q;++a)ch[a*a%q]=1;
 int points=1;
 for(int x=0;x<q;++x)for(int y=0;y<=83;++y)if(y*y%q==md((x*x+A)*x+B)){assert(n<100);X[n]=x;Y[n++]=y;points+=1+(y>0);}
 for(int z=0;z<q;++z)for(int i=0;i<n;++i){int x=X[i];L[z][i]=z*x%q;Q[z][i]=L[z][i]*x%q;C[z][i]=Q[z][i]*x%q;}
 printf("ELL %d %d points %d\n",A,B,points);
 #pragma omp parallel for schedule(dynamic)
 for(int b=lo;b<hi;++b){
  // 167 columns in three aligned blocks; pad remaining lanes.
  alignas(64) signed char T[100][q][192];
  for(int i=0;i<n;++i){
   int x=X[i],y=Y[i],t=md((b==168?0:b==167?1:x+b)*y);
   signed char v[q];for(int j=0;j<q;++j)v[j]=ch[md(j+t)]+(y?ch[md(j-t)]:0);
   for(int k=0;k<q;++k)for(int j=0;j<192;++j)T[i][k][j]=v[(k+j)%q];
  }
  using I = __m512i;
  int best=0,nh=0;long long seen=0; array<int,4> w{};
  for(int a3=b>=167?1:0;a3<=(b==168?1:83);++a3)for(int a2=0;a2<q;++a2){
   int U[100];
   for(int i=0;i<n;++i){int v=C[a3][i]+Q[a2][i];U[i]=v>=q?v-q:v;}
   for(int a1=0;a1<q;++a1){
    I S0=_mm512_set1_epi8(ch[a3]),S1=S0,S2=S0;
    I V0=_mm512_setzero_si512(),V1=V0,V2=V0;
    auto get=[&](int i){int k=U[i]+L[a1][i];return (const __m512i*)T[i][k>=q?k-q:k];};
    for(int i=0;i<n/2;++i){
     auto s=get(i),v=get(i+n/2);
     S0=_mm512_add_epi8(S0,s[0]); S1=_mm512_add_epi8(S1,s[1]); S2=_mm512_add_epi8(S2,s[2]);
     V0=_mm512_add_epi8(V0,v[0]); V1=_mm512_add_epi8(V1,v[1]); V2=_mm512_add_epi8(V2,v[2]);
    }
    if(n%2){auto v=get(n-1);V0=_mm512_add_epi8(V0,v[0]);V1=_mm512_add_epi8(V1,v[1]);V2=_mm512_add_epi8(V2,v[2]);}
    // Saturating final sum preserves all comparisons through threshold 127.
    // Scores over that limit are replayed in scalar integer arithmetic.
    I vs[3]={_mm512_adds_epi8(S0,V0),_mm512_adds_epi8(S1,V1),_mm512_adds_epi8(S2,V2)};
    int origin=b>=167?1:0;
    bool check=a3==origin&&a2%83==0&&a1%83==0;
    for(int j=0;j<3;++j){
     uint64_t mask=(j<2 ? ~0ULL:(1ULL<<39)-1);
     int lim=min({cut,best+1,127});
     auto v=vs[j];auto upper=_mm512_set1_epi8(lim), lower=_mm512_set1_epi8(-lim);
     uint64_t hits=(_mm512_cmpge_epi8_mask(v,upper)|_mm512_cmple_epi8_mask(v,lower))&mask;
     if(check){
      alignas(64) signed char a[64];_mm512_store_si512(a,v);
      for(int k=0;k<(j<2?64:39);++k)assert(a[k]==clamp(score(b,a3,a2,a1,j*64+k),-128,127));
     }
     while(hits){int a0=j*64+__builtin_ctzll(hits);hits&=hits-1;int s=score(b,a3,a2,a1,a0);
      // Constant square class can only happen for B=0, which is retained
      // for algebraic checks but does not define a geometrically connected cover.
      if(abs(s)>best){best=abs(s);w={a3,a2,a1,a0};}
      if(abs(s)>=cut){++nh;
       #pragma omp critical
       {printf("HIT %d %d %d %d %d %d\n",b,a3,a2,a1,a0,s);}
      }
     }
    }
    seen+=q;
   }
  }
  #pragma omp critical
  {printf("DONE %d candidates %lld high %d maximum %d A %d %d %d %d\n",b,seen,nh,best,w[0],w[1],w[2],w[3]);fflush(stdout);}
 }
}
