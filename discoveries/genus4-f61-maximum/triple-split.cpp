#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <vector>
#include <array>
#include <set>
#include <immintrin.h>
using namespace std;
constexpr int p=61;
int mod(int x){return (x%61+61)%61;}
alignas(32) unsigned char roots[p][128];
int main(int n,char**v){
 assert(n==3);
 int a=atoi(v[1]), d=atoi(v[2]);
 vector<array<int,2>> pts;
 for(int x=0;x<p;x++)for(int y=0;y<p;y++)if(mod(y*y-x*x*x-a*x-d)==0)pts.push_back({x,y});
 assert(pts.size()==73);
 for(int b=0;b<p;b++)for(int c=0;c<p;c++)for(int z=0;z<p;z++)if(!mod(z*z*z+b*z+c))roots[b][c]++;
 for(int b=0;b<p;b++)for(int c=p;c<128;c++)roots[b][c]=roots[b][c%p];
 set<int> cubes;
 for(int z=1;z<p;z++)cubes.insert(z*z*z%p);
 vector<int> reps;
 for(int c=1;c<p;c++){
  bool newcos=true;
  for(int r:reps)for(int k:cubes)if(r*k%p==c)newcos=false;
  if(newcos)reps.push_back(c);
 }
 assert(reps.size()==3);
 long long settings=0,hits=0;
 int maxpts=0;
 for(int b1=0;b1<p;b1++)for(int b0=0;b0<p;b0++){
  vector<const unsigned char*> tab;
  for(auto [x,y]:pts)tab.push_back(roots[mod(b0+b1*x)]);
  // Leading nonzero coefficient among c2,c1,c0 is taken modulo cubes.
  for(int leading=0;leading<3;leading++)for(int z:reps)
  for(int free1=0;free1<(leading==2?p:1);free1++){
    int c2=leading==2?z:0;
    int c1=leading==2?free1:leading==1?z:0;
    int inf=roots[b1][c2];
    __m256i N0=_mm256_setzero_si256(), N1=N0;
    for(int j=0;j<(int)pts.size();j++){
      auto [x,y]=pts[j];int offset=mod(c1*x+c2*y);
      N0=_mm256_add_epi8(N0,_mm256_loadu_si256((const __m256i*)(tab[j]+offset)));
      N1=_mm256_add_epi8(N1,_mm256_loadu_si256((const __m256i*)(tab[j]+offset+32)));
    }
    alignas(32) unsigned char Q[64];
    _mm256_store_si256((__m256i*)Q,N0);_mm256_store_si256((__m256i*)(Q+32),N1);
    int begin=leading?0:z,end=leading?p:z+1;
    for(int c0=begin;c0<end;c0++){
      ++settings;
      maxpts=max(maxpts,inf+Q[c0]);
      if(inf+Q[c0]==119){
        ++hits;
        printf("candidate %d %d %d %d %d\n",b0,b1,c0,c1,c2);
      }
    }
  }
  int N=roots[b1][0];for(auto row:tab)N+=row[0];++settings;
  maxpts=max(maxpts,N);
  if(N==119){++hits;printf("candidate %d %d 0 0 0\n",b0,b1);}
 }
 assert(settings==(3LL*(61*61+61+1)+1)*61*61);
 printf("base %d %d settings %lld rawmax %d hits119 %lld\n",a,d,settings,maxpts,hits);
}
