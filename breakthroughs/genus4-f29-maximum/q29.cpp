#include <cstdio>
#include <array>
#include <vector>
#include <set>
#include <algorithm>
using namespace std;
constexpr int p=29;
int mod(int x){return (x%p+p)%p;}
int pw(int x,int j){int y=1;for(;j;j>>=1,x=x*x%p)if(j&1)y=y*x%p;return y;}
int ch[p],inv[p],m[6][p][45],der[6][45];
int main(){
 for(int i=1;i<p;i++){ch[i]=pw(i,14)==1?1:-1;inv[i]=pw(i,27);}
 set<pair<int,int>> seen;
 for(int a=0;a<p;a++)for(int b=0;b<p;b++){
  if(seen.count({a,b})||mod(4*a*a*a+27*b*b)==0)continue;
  for(int u=1;u<p;u++) seen.insert({a*pw(u,4)%p,b*pw(u,6)%p});
  int n=0;
  for(int x=0;x<p;x++)for(int y=0;y<p;y++)if(mod(y*y-x*x*x-a*x-b)==0){
   int v[6]={1,x,y,x*x,x*y,x*x*x}, dx=2*y,dy=3*x*x+a;
   int d[6]={0,dx,dy,2*x*dx,(x*dy+y*dx),3*x*x*dx};
   for(int i=0;i<6;i++){der[i][n]=mod(d[i]);for(int j=0;j<p;j++)m[i][j][n]=mod(v[i]*j);}
   n++;
  }
  if(n!=37&&n!=39) continue;
  int upper[2]={0,0},hits=0; long long scanned=0;
  for(int k=0;k<6;k++){
   int lim[6],c[6]={};for(int i=0;i<6;i++)lim[i]=(i<k?p:1);c[k]=1;
   while(1){
    scanned++;
    // Branch sections must have six simple zeros. If at infinity,
    // highest nonzero pole degree must be five, not four or less.
    if(k>=4){
     int defect[2]={1-ch[c[5]],1+ch[c[5]]};
     bool valid=true;
     for(int i=0;i<n;i++){
      int w=ch[(m[0][c[0]][i]+m[1][c[1]][i]+m[2][c[2]][i]+m[3][c[3]][i]+m[4][c[4]][i]+m[5][c[5]][i])%p];
      if(!w){int d=0;for(int j=1;j<6;j++)d+=c[j]*der[j][i];if(d%p==0){valid=false; break;}}
      defect[0]+=1-w;defect[1]+=1+w;
      if(defect[0]>2*(n+1)-68&&defect[1]>2*(n+1)-68){valid=false;break;}
     }
     if(valid)for(int t=0;t<2;t++)if(2*(n+1)-defect[t]>=68){
      printf("candidate %d %d N=%d twist=%d coeff",a,b,2*(n+1)-defect[t],t);for(int j:c)printf(" %d",j);puts("");hits++;
     }
    }
    int i=0;for(;i<k;i++)if(++c[i]<lim[i])break;else c[i]=0;if(i==k)break;
   }
  }
  printf("done a=%d b=%d #E=%d scanned=%lld hits=%d\n",a,b,n+1,scanned,hits);fflush(stdout);
 }
}
