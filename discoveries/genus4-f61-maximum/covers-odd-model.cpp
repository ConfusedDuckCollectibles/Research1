#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <vector>
using namespace std;
constexpr int p=61;
using V=vector<int>;
int md(int x){return (x%p+p)%p;}
int I[p],ch[p];
void trim(V&f){while(!f.empty()&&f.back()==0)f.pop_back();}
V deriv(const V&f){V g;for(int j=1;j<(int)f.size();j++)g.push_back(md(j*f[j]));trim(g);return g;}
V gcd(V a,V b){while(b.size()){
 while(a.size()>=b.size()){
  int c=md(a.back()*I[b.back()]),d=a.size()-b.size();
  for(int j=0;j<(int)b.size();j++)a[j+d]=md(a[j+d]-c*b[j]);trim(a);
 }
 swap(a,b);
}return a;}
int eval(const V&f,int x){int y=0;for(auto i=f.rbegin();i!=f.rend();++i)y=md(y*x+*i);return y;}
int pw(int x,int n){int z=1;while(n--)z=md(z*x);return z;}
int odddegree(V f){trim(f);assert(f.size());int sign=1,res=0;while(f.size()>1){
  V g=gcd(f,deriv(f));res+=sign*(int(f.size())-int(g.size()));sign=-sign;f.swap(g);
}return res;}
int leadat(V f,int x,int&ord){ord=0;int y;while(!(y=eval(f,x))){f=deriv(f);ord++;assert(f.size());}
 int fac=1;for(int j=2;j<=ord;j++)fac=md(fac*j);return md(y*I[fac]);}
int main(){
 fill(ch,ch+p,-1);ch[0]=0;for(int v=1;v<p;v++)ch[v*v%p]=1;
 for(int v=1;v<p;v++)for(int w=1;w<p;w++)if(v*w%p==1)I[v]=w;
 for(V F:{V{1,1,50,3,0,2},V{1,3,12,3,0,1},V{3,1,51,7,0,1},V{7,12,37,18,0,2}}){
  V Fd=deriv(F);
  vector<array<int,4>> points;
  for(int x=0;x<p;x++)for(int y=0;y<p;y++)if(md(y*y)==eval(F,x))points.push_back({x,y,x*x%p,x*x*x%p});
  long long tried=0,gates=0,branch2=0,hit=0;int highest=0;
  for(int term=0;term<5;term++)for(int z:{1,2})for(int a0=0;a0<(term>0?p:1);a0++)
  for(int a1=0;a1<(term>1?p:1);a1++)for(int a2=0;a2<(term>2?p:1);a2++)for(int b0=0;b0<(term>3?p:1);b0++){
    int br=0,c[5]={a0,a1,a2,b0,0};c[term]=z;
    const bool oddpole=term==3;
    // At infinity, t=x^2/y gives x~1/F_lead*t^-2 and y~F_lead^-2*t^-5.
    int extra=oddpole?1:1+ch[md(z*pw(I[F.back()],term==4?3:term))];
    int possible=extra;
    for(auto [x,y,x2,x3]:points){
      int f=md(c[0]+c[1]*x+c[2]*x2+c[3]*y+c[4]*x3);
      possible+=f?1+ch[f]:2;
    }
    ++tried;
    if(possible<119)continue;
    ++gates;
    V A={c[0],c[1],c[2],c[4]};trim(A);
    V H;
    if(c[3]){
       H.assign(7,0);
       for(int j=0;j<(int)A.size();j++)for(int k=0;k<(int)A.size();k++)H[j+k]=md(H[j+k]+A[j]*A[k]);
       for(int j=0;j<(int)F.size();j++)H[j]=md(H[j]-c[3]*c[3]*F[j]);
       trim(H);
       br=odddegree(H)+oddpole;
    } else {
       // At Weierstrass points a root of A has doubled (hence even) valuation.
       V W=gcd(A,F);
       br=2*(odddegree(A)-(W.size()>1?odddegree(W):0));
       // gcd(A,F) is squarefree, so subtract only Weierstrass roots of odd multiplicity.
       if(W.size()>1){
          V reduced=A;int sg=1,oddW=0;
          while(reduced.size()>1){
             V w=gcd(reduced,F);oddW+=sg*(int(w.size())-1);sg=-sg;
             reduced=gcd(reduced,deriv(reduced));
          }
          br=2*(odddegree(A)-oddW);
       }
    }
    if(br!=2)continue;
    ++branch2;
    int N=extra;
    for(auto [x,y,x2,x3]:points){
      int f=md(c[0]+c[1]*x+c[2]*x2+c[3]*y+c[4]*x3);
      if(f){N+=1+ch[f];continue;}
      int m,an;
      if(c[3]){
         if(!y){N++;continue;}
         an=leadat(H,x,m);an=md(an*I[md(2*eval(A,x))]);
      } else {
         an=leadat(A,x,m);
         if(!y){an=md(an*pw(I[eval(Fd,x)],m));m*=2;}
      }
      N+=(m&1)?1:1+ch[an];
    }
    assert(N<=possible);
    highest=max(highest,N);
    if(N>=119){++hit;printf("target points %d, coeffs %d %d %d %d %d\n",N,c[0],c[1],c[2],c[3],c[4]);}
  }
  printf("base constant %d: %lld tried, %lld gates, %lld branch2, highest among gates %d, %lld hit\n",F[0],tried,gates,branch2,highest,hit);
 }
}
