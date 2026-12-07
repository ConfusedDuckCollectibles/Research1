#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <vector>
using namespace std;
constexpr int p=61;
int md(int x){return (x%p+p)%p;}
struct F{
 int a,b;
 F operator+(const F&z)const{return {md(a+z.a),md(b+z.b)};}
 F operator*(const F&z)const{return {md(a*z.a+2*b*z.b),md(a*z.b+b*z.a)};}
};
int chi[p],inv[p];
bool squarefree(vector<int> f){
 vector<int> d;
 for(int j=1;j<(int)f.size();j++)d.push_back(md(f[j]*j));
 auto trim=[](vector<int>&a){while(!a.empty()&&!a.back())a.pop_back();};
 trim(d);
 while(!d.empty()){
   int a=inv[d.back()];
   while(f.size()>=d.size()){
     int c=f.back()*a%p,delta=(int)(f.size()-d.size());
     for(int j=0;j<(int)d.size();j++)f[j+delta]=md(f[j+delta]-c*d[j]);
     trim(f);
   }
   swap(f,d);
 }
 return f.size()==1;
}
int main(){
 fill(chi,chi+p,-1); chi[0]=0;
 for(int i=1;i<p;i++)chi[i*i%p]=1;
 for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(i*j%p==1)inv[i]=j;
 assert(chi[2]==-1);
 for(int type=5;type<=6;type++){
   int power[p][7];
   const int degree=type==5?5:3;
   for(int x=0;x<p;x++){power[x][0]=1;for(int j=1;j<=6;j++)power[x][j]=power[x][j-1]*x%p;}
   long long ntest=0,n1ok=0,bad=0,hit=0;
   for(int aa=0;aa<p;aa++)for(int bb=0;bb<p;bb++)for(int cc=0;cc<p;cc++)for(int dd=0;dd<(type==5?p:1);dd++){
     vector<int> coeff;
     if(type==5)coeff={aa,bb,cc,dd,0,1};
     else{
       // fixed irreducible cubic x^3+x+k, and arbitrary monic cubic.
       static int k=0;
       if(!k)for(int c=1;c<p;c++){
         bool ok=true;for(int x=0;x<p;x++)if(md(x*x*x+x+c)==0)ok=false;
         if(ok){k=c;printf("cubic %d\n",k);break;}
       }
       int h[4]={aa,bb,cc,1};coeff.resize(7);
       for(int i=0;i<4;i++){
         coeff[i]=md(coeff[i]+k*h[i]);coeff[i+1]=md(coeff[i+1]+h[i]);
         coeff[i+3]=md(coeff[i+3]+h[i]);
       }
     }
     if(type==6 && !squarefree(coeff))continue;
     int N=0;
     for(int x=0;x<p;x++){
       int y=0;for(int j=(int)coeff.size()-1;j>=0;j--)y=md(y*x+coeff[j]);
       N+=chi[y];
     }
     if(type==6)++N;
     for(int z:{1,2}){
      ++ntest;
      const int n1=62+chi[z]*N;
      if(n1!=(type==5?89:92))continue;
      ++n1ok;
      if(!squarefree(coeff)){++bad;continue;}
      int n2=3722+(type==6);
      for(int x=0;x<p;x++)for(int y=0;y<p;y++){
        F t{x,y},v{1,0};
        for(int j=(int)coeff.size()-2;j>=0;j--)v=v*t+F{coeff[j],0};
        n2+=chi[md(v.a*v.a-2*v.b*v.b)];
      }
      if((n1==89&&n2==3593)||(n1==92&&n2==3516)){
        printf("base %d %d %d %d %d %d n1 %d n2 %d\n",type,z,aa,bb,cc,dd,n1,n2); ++hit;
      }
     }
   }
   printf("summary %d tested %lld n1ok %lld bad %lld hits %lld\n",type,ntest,n1ok,bad,hit);
 }
}
