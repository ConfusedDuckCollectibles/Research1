#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <sstream>
#include <string>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using namespace std;
constexpr int p=61;
using V=array<int,7>;
int md(int x){return (x%p+p)%p;}
V mul(V a,V b){V c{};for(int j=0;j<=6;j++)for(int k=0;k<=6-j;k++)c[j+k]=md(c[j+k]+a[j]*b[k]);return c;}
int main(){
 int sq[p]{},inv[p]{};
 for(int j=1;j<p;j++){sq[j*j%p]=1;for(int k=1;k<p;k++)if(k*j%p==1)inv[j]=k;}
 vector<array<int,4>> mats;
 for(int A=0;A<p;A++)for(int B=0;B<p;B++)for(int C=0;C<p;C++)for(int D=0;D<p;D++)
  if(md(A*D-B*C) && (A?A:B?B:C?C:D)==1)mats.push_back({A,B,C,D});
 assert(mats.size()==226920);
 map<V,pair<int,int>> models;
 string s;
 while(getline(cin,s)){
   if(s.rfind("base ",0))continue;
   istringstream f(s); string w;int t,z,a,b,c,d,n1,n2;
   f>>w>>t>>z>>a>>b>>c>>d>>w>>n1>>w>>n2;
   V v=t==5?V{a,b,c,d,0,1,0}:mul(V{a,b,c,1,0,0,0},V{3,1,0,1,0,0,0});
   for(int&x:v)x=md(x*z);
   assert(models.emplace(v,make_pair(n1,n2)).second);
 }
 int count=0;
 while(!models.empty()){
   auto [f,stat]=*models.begin();set<V> ids;
   for(auto [A,B,C,D]:mats){
     V x{B,A}, y{D,C}, u[7]{{1}},v[7]{{1}};
     for(int i=1;i<=6;i++){u[i]=mul(u[i-1],x);v[i]=mul(v[i-1],y);}
     V res{};
     for(int j=0;j<=6;j++)if(f[j]){
       V w=mul(u[j],v[6-j]);
       for(int k=0;k<=6;k++)res[k]=md(res[k]+f[j]*w[k]);
     }
     int head=6;while(!res[head])--head;
     int factor=md((sq[res[head]]?1:2)*inv[res[head]]);
     assert(sq[factor]);
     for(int &x:res)x=md(x*factor);
     auto it=models.find(res);
     if(it!=models.end()){assert(it->second==stat);ids.insert(res);}
   }
   assert(ids.count(f));
   for(V v:ids)models.erase(v);
   printf("rep");for(int x:f)printf(" %d",x);printf(" points %d %d covered %zu\n",stat.first,stat.second,ids.size());count++;
 }
 printf("distinct genus2 models %d\n",count);
}
