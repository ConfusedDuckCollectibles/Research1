#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
using namespace std;
constexpr int p=29;
int mod(int x){return (x%p+p)%p;}
struct P{int x,y,x2,xy,x3;};
int main(){
 const uint32_t all=(1u<<29)-1u;
 uint32_t sq=0;
 for(int s=1;s<p;s++)sq|=1u<<(s*s%p);
 // Independently derive cost masks for possible constant term c at each base value t.
 uint32_t good[p]{},zero[p]{},bad[p]{};
 for(int t=0;t<p;t++)for(int c=0;c<p;c++){
    int z=mod(t+c);uint32_t bit=1u<<c;
    if(!z)zero[t]|=bit;
    else if(sq>>z&1)good[t]|=bit;
    else bad[t]|=bit;
 }
 for(auto [a,b]:array<pair<int,int>,2>{{{1,6},{4,12}}}){
   vector<P> pts;
   for(int x=0;x<p;x++)for(int y=0;y<p;y++)
     if(mod(y*y-x*x*x-a*x-b)==0)pts.push_back({x,y,x*x%p,x*y%p,x*x*x%p});
   assert(pts.size()==37);
   for(int pole:{6,5})for(int lead:{1,2}){
     int budget=8-(pole==5?1:lead==2?2:0);
     long long tested=0,found=0;
     for(int e=0;e<(pole==6?p:1);e++)for(int d=0;d<p;d++)for(int c=0;c<p;c++)for(int m=0;m<p;m++){
       array<uint32_t,9> U;U.fill(all);
       tested+=p;
       for(auto r:pts){
         const int t=(lead*(pole==6?r.x3:r.xy)+e*r.xy+d*r.x2+c*r.y+m*r.x)%p;
         for(int k=budget;k>=0;k--){
           U[k]=(U[k]&good[t])|(k>=1?(U[k-1]&zero[t]):0u)|(k>=2?(U[k-2]&bad[t]):0u);
         }
         if(!U[budget])break;
       }
       for(uint32_t z=U[budget];z;z&=z-1){
          int constant=__builtin_ctz(z);
          assert(pole==6&&lead==1);
          int u=mod(15*e),v=mod(15*c);
          assert(d==mod(u*u)&&m==mod(a+2*u*v)&&constant==mod(b+v*v));
          found++;
       }
     }
     printf("%d %d pole %d lead %d %lld vectors %lld squares\n",a,b,pole,lead,tested,found);fflush(stdout);
   }
 }
}
