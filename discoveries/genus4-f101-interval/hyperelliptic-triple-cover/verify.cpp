#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <tuple>
#include <vector>
using namespace std;
constexpr int q=101;
int pw(int x,int n){int a=1;for(;n;n>>=1,x=x*x%q)if(n&1)a=a*x%q;return a;}
int main(){
 array<int,q> chi{},iv{},iv2{};
 for(int x=0;x<q;x++){int h=pw(x,50);chi[x]=(h==100?-1:h);iv[x]=pw(x,99);iv2[x]=iv[x]*iv[x]%q;}
 bool seen[q][q]={};
 vector<tuple<int,int,int>> tests;
 for(int A=0;A<q;A++)for(int B=0;B<q;B++){
  if(seen[A][B]||(4*A*A*A+27*B*B)%q==0)continue;
  for(int u=1;u<q;u++)seen[A*pw(u,4)%q][B*pw(u,6)%q]=true;
  int score=0;for(int x=0;x<q;x++)score+=chi[(x*x*x+A*x+B)%q];
  if(score>=0)tests.emplace_back(score,A,B);
 }
 vector<array<int,2>> res(tests.size());
 #pragma omp parallel for schedule(dynamic)
 for(size_t i=0;i<tests.size();i++){
  auto [_,A,B]=tests[i];
  array<int,q> G;
  for(int x=0;x<q;x++)G[x]=chi[(x*x*x+A*x+B)%q];
  int ans0=-999,ans1=-999;
  for(int C=0;C<q;C++){
    array<int,q> arg;
    for(int j=0;j<q;j++)arg[j]=(j*j*j+C*j)%q;
    for(int k=0;k<q;k++){
      int x=0;
      for(int j:arg){int a=j+k; x+=G[a>=q?a-q:a];}
      ans0=max(ans0,x);
    }
    for(int D=1;D<q;D++){
      for(int j=1;j<q;j++)arg[j]=(j+C*iv[j]+D*iv2[j])%q;
      for(int k=0;k<q;k++){
       int x=chi[D];
       for(int j=1;j<q;j++){int a=arg[j]+k; x+=G[a>=q?a-q:a];}
       ans1=max(ans1,x);
      }
    }
  }
  res[i]={ans0+102,ans1+102};
 }
 vector<array<int,5>> out;
 for(size_t k=0;k<tests.size();k++){
   auto [s,a,b]=tests[k];
   for(int f=0;f<2;f++)out.push_back({s,a,b,f,res[k][f]});
 }
 sort(out.begin(),out.end());
 for(auto a:out)cout<<a[0]<<" "<<a[1]<<" "<<a[2]<<" "<<a[3]<<" "<<a[4]<<"\n";
}
