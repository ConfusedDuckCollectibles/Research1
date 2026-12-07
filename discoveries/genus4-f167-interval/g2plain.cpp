#include <algorithm>
#include <cassert>
#include <cstdio>
#include <cstdlib>
using namespace std;
constexpr int p=167;
int main(int argc,char**argv){
 assert(argc==2);
 int a4=atoi(argv[1]);int chi[p];fill(chi,chi+p,-1);chi[0]=0;
 for(int t=1;t<p;++t)chi[t*t%p]=1;
 alignas(64) short tab[p][192];
 for(int j=0;j<p;++j)for(int k=0;k<192;++k)tab[j][k]=chi[(j+k)%p];
 #pragma omp parallel for schedule(dynamic)
 for(int a3=0;a3<(a4?p:2);++a3)for(int a2=0;a2<p;++a2){
  alignas(64) short sum[p][192]={};
  for(int x=0;x<p;++x){
   int o=(((x*x+a4)*x+a3)*x+a2)%p*x%p*x%p;
   for(int a1=0;a1<p;++a1){
    for(int a0=0;a0<192;++a0)sum[a1][a0]+=tab[o][a0];
    o+=x;if(o>=p)o-=p;
   }
  }
  for(int j=0;j<p;++j)for(int k=0;k<p;++k)if(sum[j][k]>=46){
   #pragma omp critical
   {printf("%d %d %d %d %d %d\n",a4,a3,a2,j,k,169+sum[j][k]);}
  }
 }
}
