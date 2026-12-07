// Necessary rational-point gate for genus-four double covers of maximal-CM base.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <immintrin.h>
#include <vector>
using namespace std;
constexpr int p=89;
int IV[p],chi[p];
int mod(int n){return (n%p+p)%p;}
struct Fib{int x,x2;vector<array<int,3>> tail;};
int main(int argc,char **argv){
 assert(argc==6||argc==7);int twist=atoi(argv[1]),top=atoi(argv[2]),z=atoi(argv[3]),c3=atoi(argv[4]),c4=atoi(argv[5]);
 assert(twist==0||twist==1);assert(top==4||top==5);
 const int k=argc==7?atoi(argv[6]):0; assert(k>=0&&k<3);
 const int av[]={3,1,13},bv[]={34,8,32},qv[]={37,39,11};
 const int a=av[k],b=bv[k],yQ=qv[k];
 for(int j=1;j<p;j++)for(int k=1;k<p;k++)if(j*k%p==1)IV[j]=k;
 fill(chi,chi+p,-1);chi[0]=0;for(int j=1;j<p;j++)chi[j*j%p]=1;
 assert(chi[3]==-1);
 if(top==4)assert(c4==z);
 int c5=top==5?z:0;
 vector<Fib> rows;int count=0;
 for(int x=0;x<p;x++){
  Fib r{x,x*x%p,{}};
  for(int y=0;y<p;y++)if(mod(y*y-x*x*x-a*x-b)==0){
   ++count;
   if(twist&&x==0&&y==yQ)continue;
   int g=x?mod((y+yQ)*IV[x]):mod(a*IV[mod(2*y)]);
   r.tail.push_back({y,twist?g:x*y%p,twist?g*g%p:x*x*x%p});
  }
  if(!r.tail.empty())rows.push_back(r);
 }
 assert(count==107);
 alignas(32) unsigned char tab[p][192]{};
 for(int j=0;j<(int)rows.size();j++)for(int t=0;t<192;t++)
    for(auto h:rows[j].tail)tab[j][t]+=1+chi[mod(t+c3*h[0]+c4*h[1]+c5*h[2])];
 int infinity=twist?(c3?1:0):(c5?1+chi[c5]:1);
 int extra=twist?(c5?1+chi[c5]:1):0;
 // In the shifted line-bundle chart c2*x² controls infinity if c2 is nonzero.
 long long tried=0,hits=0;
 for(int c2=0;c2<p;c2++){
  if(twist&&!c2&&!c3)continue;
  int inf=(twist&&c2)?1+chi[c2]:infinity;
  unsigned target=130-inf-extra;
  __m256i tv=_mm256_set1_epi8((char)target);
  array<int,p> pos{};
  for(int j=0;j<(int)rows.size();j++)pos[j]=mod(c2*rows[j].x2);
  for(int c1=0;c1<p;c1++){
   __m256i q[3]={_mm256_setzero_si256(),_mm256_setzero_si256(),_mm256_setzero_si256()};
   for(int j=0;j<(int)rows.size();j++){
    auto R=tab[j]+pos[j];
    for(int k=0;k<3;k++)q[k]=_mm256_add_epi8(q[k],_mm256_loadu_si256((const __m256i*)(R+32*k)));
    pos[j]+=rows[j].x;if(pos[j]>=p)pos[j]-=p;
   }
   for(int k=0;k<3;k++){
    unsigned m=(unsigned)_mm256_movemask_epi8(_mm256_cmpeq_epi8(q[k],tv));
    if(k==2)m&=(1U<<(p-64))-1;
    for(;m;m&=m-1){
      int c0=32*k+__builtin_ctz(m);
      printf("target %d %d %d %d %d %d\n",c0,c1,c2,c3,c4,c5);
      ++hits;
    }
   }
   tried+=p;
  }
 }
 printf("shard %d %d %d %d %d tried %lld hits %lld\n",twist,top,z,c3,c4,tried,hits);
}
