#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
#include <tuple>
using namespace std;
constexpr int q=101;
struct Test {int score,a,b;};
struct Case{int score=-999, C=0,B=0,D=0;};
int main() {
 array<int,q> chi{},inv{};
 chi.fill(-1);chi[0]=0;
 for(int x=1;x<q;x++){chi[x*x%q]=1;for(int y=1;y<q;y++)if(x*y%q==1)inv[x]=y;}
 vector<Test> tests;
 int s,a,b,n,roots;
 while(cin>>s>>a>>b>>n>>roots)tests.push_back({s,a,b});
 vector<array<Case,2>> results(tests.size());
 #pragma omp parallel for schedule(dynamic)
 for(size_t i=0;i<tests.size();i++) {
   auto [score,A,B]=tests[i];
   array<int,2*q> g; for(int x=0;x<2*q;x++){int t=x%q;g[x]=chi[(t*t*t+A*t+B)%q];}
   for(int form=0;form<2;form++) {
    Case ans;
    for(int c=0;c<q;c++)for(int d=form;d<(form?q:1);d++){
      array<int,q> hist{};
      for(int x=form;x<q;x++)hist[form?(x+c*inv[x]+d*inv[x]*inv[x])%q:(x*x*x+c*x)%q]++;
      for(int b=0;b<q;b++){
       int s=form?chi[d]:0;
       for(int j=0;j<q;j++)s+=hist[j]*g[j+b];
       if(s>ans.score)ans={s,c,b,d};
      }
    }
    results[i][form]=ans;
   }
 }
 for(size_t i=0;i<tests.size();i++){
  auto [score,A,B]=tests[i];
  for(int form=0;form<2;form++){
   auto [s,c,b,d]=results[i][form];
   cout<<score<<" "<<A<<" "<<B<<" "<<form<<" "<<102+s<<" "<<b<<" "<<c<<" "<<d<<"\n";
  }
 }
}
