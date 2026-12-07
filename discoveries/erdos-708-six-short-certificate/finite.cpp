#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <cassert>
#include <cstdio>
#include <numeric>
#include <vector>
using namespace std;
using u=uint64_t;
int M,a[6],pool[72],poolsize;bool in[72];long long groups[3]={};
bool prime(int p){if(p<2)return false;for(int i=2;i*i<=p;i++)if(p%i==0)return false;return true;}
const int g[]={0,1,2,4,5,6};
bool split(u d,int j,int k){
 if(d==1)return true;
 if(j>k)return false;
 for(int v=2;v<=M/j;v++)if(d%v==0&&split(d/v,j+1,k))return true;
 return false;
}
bool subset(){
 int D[64]; fill(D,D+64,99); D[0]=0;
 u P[64];P[0]=1;
 for(int m=1;m<64;m++){
  int j=__builtin_ctz(m);
  P[m]=P[m^(1<<j)]*a[j];
  if(__builtin_popcount((unsigned)m)<=5) D[m]=g[__builtin_popcount((unsigned)m)];
  for(int k=0;k<6;k++)if(m>>k&1){
   int old=m^(1<<k);
   for(int sz=D[old]+1;sz<D[m]&&sz<=8;sz++)
    if(split(gcd(P[old],u(a[k])),D[old]+1,sz)){D[m]=sz;break;}
  }
 }
 return D[63]<=8;
}
bool pp(){
 int ex[72]={};
 for(int k=0;k<6;k++)for(int p=2,x=a[k];p<=x;p++)while(x%p==0){ex[p]++;x/=p;}
 for(int i=-1;i<6;i++)for(int j=i+1;j<7;j++){
  auto test=[&](bool overlap){int count=(i>=0)+(j<6)-overlap,cap=8-count;
  for(int p=2;p<=M&&cap>=0;p++)if(ex[p]){
   int t=0;
   for(;t<=cap;t++){
    int val=0;
    for(int z=p;z<=M;z*=p){
     int c=(i>=0&&a[i]%z==0)+(j<6&&a[j]%z==0); if(overlap&&c==2)c=1;
     val+=max(c,min(c+t,M/z));
    }
    if(val>=ex[p])break;
   }
   cap-=t;
  }
  return cap>=0;};
  if(test(false)&&(!(i>=0&&j<6)||M/a[i]>=2||M/a[j]>=2||test(true)))return true;
 }
 return false;
}
void rec(int n,int ci){
 if(n==6){
  for(int p=11;p<=M/3;p++)if(prime(p)){
   int k=0;for(int v:a)if(v%p==0)k++;
   if(k>0&&k<3)return;
  }
  groups[0]++;
  if(pp()){groups[1]++;return;}
  if(subset()){groups[2]++;return;}
  printf("%d",M);for(int v:a)printf(" %d",v);puts("");
  return;
 }
 for(int i=ci;i<=poolsize-(6-n);i++){
  int v=pool[i];bool ok=true;
  for(int t=2*v;t<=M;t+=v)if(!in[t]){ok=false;break;}
  if(!ok)continue;
  in[v]=true;a[n]=v;rec(n+1,i+1);in[v]=false;
 }
}
int main(){
 for(M=9;M<=71;M++){
  poolsize=0;
  for(int v=M-1;v>=2&&v>M/8;v--){
   bool bad=false;
   for(int p=max(11,M/3+1);p<=M;p++)if(prime(p)&&v%p==0){bad=true;break;}
   if(!bad)pool[poolsize++]=v;
  }
  bool bad=false;for(int p=max(11,M/3+1);p<=M;p++)if(prime(p)&&M%p==0){bad=true;break;}
  if(bad)continue;
  a[0]=M;in[M]=true;rec(1,0);in[M]=false;
 }
 fprintf(stderr,"sets %lld primes %lld subset %lld\n",groups[0],groups[1],groups[2]);
}
