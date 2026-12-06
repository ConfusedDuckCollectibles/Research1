#include <cstdlib>
#include <algorithm>
#include <array>
#include <cstdio>
#include <set>
#include <vector>
using namespace std;
int md(int a){return (a%19+19)%19;}int pw(int a,int n){int b=1;for(;n;n>>=1,a=a*a%19)if(n&1)b=b*a%19;return b;}
int main(){
 int chi[19]{},isq[19]{};for(int i=1;i<19;i++)isq[i*i%19]=1;for(int i=1;i<19;i++)chi[i]=isq[i]?1:-1;
 set<pair<int,int>> reps;
 for(int a=0;a<19;a++)for(int b=0;b<19;b++){
  if(md(4*a*a*a+27*b*b)==0)continue;
  int t=0;for(int x=0;x<19;x++)t+=chi[md(x*x*x+a*x+b)];if(t!=8)continue;
  pair<int,int> p{a,b};for(int u=1;u<19;u++)p=min(p,{a*pw(u,4)%19,b*pw(u,6)%19});
  reps.insert(p);
 }
 for(auto [a,b]:reps){
  vector<array<int,6>> p;
  for(int x=0;x<19;x++)for(int y=0;y<19;y++)if(md(y*y-x*x*x-a*x-b)==0)p.push_back({1,x,y,x*x%19,x*y%19,x*x*x%19});
  if(p.size()!=27)abort();
  long long ct=0,hist[60]{};
  for(int top:{4,5})for(int z:{1,2}){
   if(top==5)for(int c0=0;c0<19;c0++)for(int c1=0;c1<19;c1++)for(int c2=0;c2<19;c2++)for(int c3=0;c3<19;c3++)for(int c4=0;c4<19;c4++){
    int nz=0,rs=0;for(auto [j,x,y,x2,xy,x3]:p){int f=md(c0+c1*x+c2*y+c3*x2+c4*xy+z*x3);rs+=1+chi[f];nz+=f==0;}
    int n=rs+1+chi[z];ct++;hist[n]++;
    if(n==49)printf("%d %d %d %d %d %d %d %d %d %d\n",a,b,top,c0,c1,c2,c3,c4,z,n);
   }
   else for(int c0=0;c0<19;c0++)for(int c1=0;c1<19;c1++)for(int c2=0;c2<19;c2++)for(int c3=0;c3<19;c3++){
    int rs=0;for(auto [j,x,y,x2,xy,x3]:p)rs+=1+chi[md(c0+c1*x+c2*y+c3*x2+z*xy)];
    int n=rs+1;ct++;hist[n]++;
    if(n==49)printf("%d %d %d %d %d %d %d %d %d %d\n",a,b,top,c0,c1,c2,c3,z,0,n);
   }
  }
  fprintf(stderr,"%d %d %lld",a,b,ct);
  for(int i=47;i<60;i++)if(hist[i])fprintf(stderr," %d:%lld",i,hist[i]);
  fprintf(stderr,"\n");
 }
}

