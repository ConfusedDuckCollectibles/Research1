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
 V F={1,57,42,2,47,19,1};
 array<int,12> series{1};
 for(int j=1;j<12;j++){
   int v=j<=6?F[6-j]:0;for(int k=1;k<j;k++)v-=series[k]*series[j-k];series[j]=md(v*I[2]);
 }
 vector<array<int,3>> points;
 for(int x=0;x<p;x++)for(int y=0;y<p;y++)if(md(y*y)==eval(F,x))points.push_back({x,y,x*x%p});
 assert(points.size()==90);
 long long tried=0,gates=0,branch2=0,hit=0;int highest=0;
 for(int term=0;term<5;term++)for(int z:{1,2})for(int a0=0;a0<(term>0?p:1);a0++)
 for(int a1=0;a1<(term>1?p:1);a1++)for(int a2=0;a2<(term>2?p:1);a2++)for(int b0=0;b0<(term>3?p:1);b0++){
   int c[5]={a0,a1,a2,b0,0};c[term]=z;
   V A={c[0],c[1],c[2],md(-c[3]-c[4]*series[1]),md(-c[4])}; trim(A);
   V B={c[3],c[4]}; trim(B);
   int inf=0,br=0;
   for(int sign:{1,-1}){
     bool done=false;
     for(int j=4;j>=-7;j--){
       int v=j>=0&&j<(int)A.size()?A[j]:0;
       if(3-j>=0&&3-j<12)v+=sign*c[3]*series[3-j];
       if(4-j>=0&&4-j<12)v+=sign*c[4]*series[4-j];
       v=md(v);
       if(v){if(j%2){br++;inf++;}else inf+=1+ch[v];done=true;break;}
     }
     assert(done);
   }
   int bound=inf;
   for(auto [x,y,x2]:points){
      int f=md(eval(A,x)+eval(B,x)*y);
      bound+=f?1+ch[f]:2;
   }
   tried++;if(bound<119)continue;gates++;
   int root=-1; V U=A,Vv=B;
   if(B.size()==2){
     int r=md(-B[0]*I[B[1]]);
     if(!eval(A,r)){
        assert(eval(F,r));root=r;
        V h(A.empty()?0:A.size()-1);int carry=0;
        for(int j=(int)A.size()-1;j>=1;j--){carry=md(A[j]+r*carry);h[j-1]=carry;}
        assert(A.empty()||md(A[0]+r*carry)==0);U=h;Vv={B[1]};
     }
   }
   V H;
   if(Vv.size()){
      H.assign(9,0);
      for(int i=0;i<(int)U.size();i++)for(int j=0;j<(int)U.size();j++)H[i+j]=md(H[i+j]+U[i]*U[j]);
      for(int i=0;i<(int)Vv.size();i++)for(int j=0;j<(int)Vv.size();j++)for(int k=0;k<(int)F.size();k++)H[i+j+k]=md(H[i+j+k]-Vv[i]*Vv[j]*F[k]);
      trim(H);assert(H.size());
      br+=odddegree(H);
      if(root>=0){int m;leadat(H,root,m);if(!(m&1))br+=2;}
   }else{ // This base has no rational branch; possible nonrational shared roots still matter.
      V g=gcd(A,F);int b=0,sign=1;V h=A;
      while(h.size()>1){V u=gcd(h,F);b+=sign*(int(u.size())-1);sign=-sign;h=gcd(h,deriv(h));}
      br+=2*(odddegree(A)-b);
   }
   if(br!=2)continue;branch2++;
   int N=inf;
   for(auto [x,y,x2]:points){
      int f=md(eval(A,x)+eval(B,x)*y);
      if(f){N+=1+ch[f];continue;}
      int m,an;
      if(Vv.size()){
         if(md(eval(U,x)+eval(Vv,x)*y)){assert(root==x);N++;continue;}
         // At a rational zero after common-factor removal, the conjugate factor is nonzero.
         assert(eval(U,x));an=leadat(H,x,m);an=md(an*I[md(2*eval(U,x))]);
         if(root==x)m++;
         else if(root>=0)an=md(an*(x-root)); // restore the removed factor in the local unit
      } else an=leadat(A,x,m);
      N+=(m&1)?1:1+ch[an];
   }
   assert(N<=bound);highest=max(highest,N);
   if(N>=119){hit++;printf("target %d %d %d %d %d %d\n",N,c[0],c[1],c[2],c[3],c[4]);}
 }
 printf("even base %lld tried %lld gates %lld branch2 highest %d targets %lld\n",tried,gates,branch2,highest,hit);
}
