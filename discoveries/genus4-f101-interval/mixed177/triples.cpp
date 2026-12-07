#include <array>
#include <iostream>
#include <tuple>
using namespace std;
constexpr int q=101;
int md(int x){return (x%q+q)%q;}
struct Q{int a,b;};
Q operator+(Q x,Q y){return {md(x.a+y.a),md(x.b+y.b)};}
Q operator*(Q x,Q y){return {md(x.a*y.a-8*x.b*y.b),md(x.a*y.b+x.b*y.a)};}
bool bad(Q x){return x.a!=0||x.b!=0;}
int main(int argc,char**){
 array<int,q> chi,iv{};
 chi.fill(-1);chi[0]=0;
 for(int x=1;x<q;x++) {chi[x*x%q]=1;for(int y=1;y<q;y++)if(x*y%q==1)iv[x]=y;}
 array<int,q> ch;
 for(int u=0;u<q;u++)ch[u]=chi[(u*u*u+8*u)%q];
 for(int form=0;form<2;form++)for(int b=0;b<q;b++)for(int c=0;c<q;c++)for(int d=form;d<(form?q:1);d++){
   // Independent prefilter: view the discriminant of R(x)-u over F101[u]/(u²+8).
   if(argc>1){
     Q A=form?Q{b,-1}:Q{0,0}, B{c,0}, C=form?Q{d,0}:Q{b,-1};
     Q delta=A*A*B*B + Q{-4,0}*B*B*B + Q{-4,0}*A*A*A*C
                  + Q{-27,0}*C*C + Q{18,0}*A*B*C;
     if(bad(delta))continue;
   }
   int s=form?chi[d]:0,z=0;
   for(int x=form;x<q;x++){
     int r=form?(x+b+c*iv[x]+d*iv[x]*iv[x])%q:(x*x*x+c*x+b)%q;
     s+=ch[r];z+=ch[r]==0;
   }
   if(s==37&&z==0) cout<<"pick "<<form<<" "<<b<<" "<<c<<" "<<d<<"\n";
 }
}
