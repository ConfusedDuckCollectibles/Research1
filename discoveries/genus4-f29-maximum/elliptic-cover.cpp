#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <set>
#include <vector>
using namespace std;
constexpr int p=29;
int mod(int v){return (v%p+p)%p;}
int powmod(int a,int n){int m=1;while(n--)m=m*a%p;return m;}
int main(){
 int chi[p];fill(chi,chi+p,-1);chi[0]=0;for(int x=1;x<p;x++)chi[x*x%p]=1;
 assert(chi[2]==-1);
 set<pair<int,int>> curves;
 for(int a=0;a<p;a++)for(int b=0;b<p;b++){
   if(!mod(4*a*a*a+27*b*b))continue;
   int N=1;for(int x=0;x<p;x++)N+=1+chi[mod(x*x*x+a*x+b)];
   if(N!=38)continue;
   pair<int,int> best{a,b};
   for(int u=1;u<p;u++)best=min(best,{a*powmod(u,4)%p,b*powmod(u,6)%p});
   curves.insert(best);
 }
 for(auto [a,b]:curves){
   vector<array<int,6>> pts;
   // Order x,y deliberately out of arithmetic progression for quick rejects.
   for(int i=0;i<p;i++){int x=i*11%p;for(int y=0;y<p;y++)
     if(mod(y*y)==mod(x*x*x+a*x+b))pts.push_back({1,x,y,x*x%p,x*y%p,x*x*x%p});}
   assert(pts.size()==37);
   int v[6][29][37],cost[29]; // repeated evaluation transfers.
   for(int j=0;j<6;j++)for(int c=0;c<p;c++)for(int k=0;k<37;k++)v[j][c][k]=c*pts[k][j]%p;
   for(int c=0;c<p;c++)cost[c]=1-chi[c];
   for(auto [j,head]:vector<pair<int,int>>{{5,1},{5,2},{4,1},{4,2}}){
     long long tried=0,survivors=0;
     const int upper=j==5?8:7; // 2N_E-68=8; infinity costs 0/2 at pole6, 1 at pole5.
     const int budget=upper-(j==5?cost[head]:0);
     int V[37],W[37],U[37];
     for(int e=0;e<(j==5?p:1);e++)for(int d=0;d<p;d++)for(int c=0;c<p;c++){
       for(int k=0;k<37;k++)V[k]=v[j][head][k]+v[4][e][k]+v[3][d][k]+v[2][c][k];
       for(int bb=0;bb<p;bb++){
         for(int k=0;k<37;k++)W[k]=(V[k]+v[1][bb][k])%p;
         for(int aa=0;aa<p;aa++){
           ++tried;
           int penalty=0;
           for(int k=0;k<37&&penalty<=budget;k++){
              int u=W[k]+aa; if(u>=p)u-=p;
              penalty+=cost[u];
           }
           if(penalty<=budget){++survivors;printf("candidate %d %d %d %d %d %d %d %d %d %d\n",a,b,j,head,e,d,c,bb,aa,penalty);fflush(stdout);}
         }
       }
     }
     printf("summary %d %d %d %d tried %lld survivors %lld\n",a,b,j,head,tried,survivors);fflush(stdout);
   }
 }
 printf("curves %zu\n",curves.size());
}
