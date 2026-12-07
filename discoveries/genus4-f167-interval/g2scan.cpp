#include <algorithm>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <immintrin.h>
using namespace std;
constexpr int p=167;
alignas(64) signed char T[p][192];
int chi[p],v2[p],v3[p],v4[p],v6[p];
int main(int argc,char **argv){
 assert(argc==2||argc==3);int a4=atoi(argv[1]), cut=argc==3?atoi(argv[2]):46;
 assert(a4>=0&&a4<p&&cut>=0&&cut<=127);
 fill(chi,chi+p,-1);chi[0]=0;for(int x=1;x<p;++x)chi[x*x%p]=1;
 for(int a=0;a<p;++a)for(int j=0;j<192;++j)T[a][j]=chi[(a+j)%p];
 for(int x=0;x<p;++x){v2[x]=x*x%p;v3[x]=v2[x]*x%p;v4[x]=v2[x]*v2[x]%p;v6[x]=v3[x]*v3[x]%p;}
 const __m512i target=_mm512_set1_epi8(cut);
 #pragma omp parallel for schedule(dynamic)
 for(int a3=0;a3<(a4? p:2);++a3){
  for(int a2=0;a2<p;++a2){
   int U[p];for(int x=0;x<p;++x)U[x]=(v6[x]+a4*v4[x]+a3*v3[x]+a2*v2[x])%p;
   for(int a1=0;a1<p;++a1){
    using V=__m512i;
    V s[3]={},t[3]={};
    for(int x=0;x<83;++x){
     int a=U[x]+a1*x%p,b=U[x+83]+a1*(x+83)%p;
     auto u=(const V*)T[a>=p?a-p:a],v=(const V*)T[b>=p?b-p:b];
     for(int i=0;i<3;++i){s[i]=_mm512_add_epi8(s[i],u[i]);t[i]=_mm512_add_epi8(t[i],v[i]);}
    }
    int d=(U[166]+166*a1)%p;
    for(int i=0;i<3;++i){
     V v=_mm512_adds_epi8(s[i],_mm512_add_epi8(t[i],((const V*)T[d])[i]));
     uint64_t mask=_mm512_cmpge_epi8_mask(v,target)&(i<2?~0ULL:(1ULL<<39)-1);
     while(mask){
      int a0=64*i+__builtin_ctzll(mask);mask&=mask-1;int z=0;
      for(int x=0;x<p;++x)z+=chi[(U[x]+a1*x+a0)%p];
      assert(z>=cut);
      #pragma omp critical
      {printf("%d %d %d %d %d %d\n",a4,a3,a2,a1,a0,169+z);}
     }
    }
   }
  }
 }
}
