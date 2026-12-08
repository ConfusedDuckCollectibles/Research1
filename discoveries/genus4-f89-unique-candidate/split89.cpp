#include <cstdio>
#include <cassert>
#include <vector>
#include <set>
using namespace std;
const int q=89;
int mu(int x){return (x%q+q)%q;}
int powm(int x,int k){int r=1;for(;k;k>>=1,x=x*x%q)if(k&1)r=r*x%q;return r;}
int R[q][q],linear[q][q][q];
int main(){
 for(int a=0;a<q;a++)for(int z=0;z<q;z++)R[a][mu(-z*z*z-a*z)]++;
 for(int k=0;k<q;k++)for(int x=0;x<q;x++)for(int y=0;y<q;y++)linear[k][x][y]=(k*x+y)%q;
 set<pair<int,int>> seen; int bases=0;
 for(int A=0;A<q;A++)for(int B=0;B<q;B++){
  if(seen.count({A,B})||mu(4*A*A*A+27*B*B)==0)continue;
  for(int u=1;u<q;u++)seen.insert({A*powm(u,4)%q,B*powm(u,6)%q});
  vector<pair<int,int>> pts;
  for(int x=0;x<q;x++)for(int y=0;y<q;y++)if(mu(y*y-x*x*x-A*x-B)==0)pts.push_back({x,y});
  if(pts.size()!=107)continue;
  bases++; set<int> dd;int hits=0;long long models=0;
  for(int d=0;d<q;d++){if(dd.count(d))continue;
   for(int u=1;u<q;u++)dd.insert(d*powm(u,3)%q);
   int Y[107];for(int k=0;k<107;k++)Y[k]=d*pts[k].second%q;
   for(int b=0;b<q;b++)for(int c=0;c<q;c++){
    const int *rr[107];for(int k=0;k<107;k++)rr[k]=R[linear[b][pts[k].first][c]];
    for(int e=0;e<q;e++){
     int cc[107];for(int k=0;k<107;k++)cc[k]=linear[e][pts[k].first][Y[k]];
     for(int f=0;f<q;f++){
      int n=R[b][d];for(int k=0;k<107;k++){int t=cc[k]+f;n+=rr[k][t>=q?t-q:t];}
      models++;
      if(n==162){printf("candidate A=%d B=%d b=%d c=%d d=%d e=%d f=%d\n",A,B,b,c,d,e,f);hits++;}
     }
    }
   }
  }
  printf("base A=%d B=%d checked=%lld hits=%d\n",A,B,models,hits);
  assert(models==2LL*q*q*q*q && hits==0);
 }
 assert(bases==3);
}
