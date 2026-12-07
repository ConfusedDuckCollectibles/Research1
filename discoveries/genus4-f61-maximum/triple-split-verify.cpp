#include <cstdio>
#include <cassert>
#include <cstdlib>
#include <vector>
#include <array>
#include <algorithm>
using namespace std;
constexpr int p=61;
int mod(int v){return (v%p+p)%p;}
int main(int argc,char **argv){
 assert(argc==3);
 int A=atoi(argv[1]),B=atoi(argv[2]);
 vector<array<int,2>> points;
 for(int x=0;x<p;x++)for(int y=0;y<p;y++)if(!mod(y*y-x*x*x-A*x-B))points.push_back({x,y});
 assert(points.size()==73);
 // Make the table by direct enumeration of roots for each cubic.
 unsigned char T[p][p]{};
 for(int u=0;u<p;u++)for(int v=0;v<p;v++)for(int z=0;z<p;z++)
  if(!mod(z*z*z+u*z+v))T[u][v]++;
 // Every nonzero coefficient has a unique class representative in this list.
 vector<int> cls;
 bool seen[p]{};
 for(int v=1;v<p;v++)if(!seen[v]){
   cls.push_back(v);
   for(int k=1;k<p;k++)seen[v*k*k*k%p]=true;
 }
 assert(cls.size()==3);
 long long checked=0,hits=0;
 for(int b0=0;b0<p;b0++)for(int b1=0;b1<p;b1++){
   vector<const unsigned char*> row;
   for(auto [x,y]:points)row.push_back(T[mod(b0+b1*x)]);
   auto check=[&](int c0,int c1,int c2){
    int n=T[b1][c2];
    for(int i=0;i<73;i++){
      auto [x,y]=points[i];
      n+=row[i][mod(c0+c1*x+c2*y)];
    }
    ++checked;
    if(n==119){++hits;printf("hit %d %d %d %d %d\n",b0,b1,c0,c1,c2);}
   };
   for(int c2:cls)for(int c1=0;c1<p;c1++)for(int c0=0;c0<p;c0++)check(c0,c1,c2);
   for(int c1:cls)for(int c0=0;c0<p;c0++)check(c0,c1,0);
   for(int c0:cls)check(c0,0,0);
   check(0,0,0);
 }
 assert(checked==42233350);
 printf("direct base %d %d %lld hits %lld\n",A,B,checked,hits);
}
