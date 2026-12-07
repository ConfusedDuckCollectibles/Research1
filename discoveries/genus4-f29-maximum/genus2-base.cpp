#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <vector>
using namespace std;
constexpr int p=29;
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
   const int degree=type==5?5:4;
   for(int x=0;x<p;x++){power[x][0]=1;for(int j=1;j<=6;j++)power[x][j]=power[x][j-1]*x%p;}
   long long ntest=0,n1ok=0,bad=0,hit=0;
   for(int aa=0;aa<p;aa++)for(int bb=0;bb<p;bb++)for(int cc=0;cc<p;cc++)for(int dd=0;dd<p;dd++){
     vector<int> coeff;
     if(type==5)coeff={aa,bb,cc,dd,0,1};
     else{
       int h[5]={aa,bb,cc,dd,1};
       coeff.resize(7);
       for(int i=0;i<5;i++){coeff[i]=md(coeff[i]-2*h[i]);coeff[i+2]=md(coeff[i+2]+h[i]);}
     }
     int N=0;
     for(int x=0;x<p;x++){
       int y=power[x][degree]+aa+bb*power[x][1]+cc*power[x][2]+dd*power[x][3];
       if(type==6)y=md(y)*md(power[x][2]-2);
       N+=chi[md(y)];
     }
     if(type==6)++N;
     for(int z:{1,2}){
      ++ntest;
      const int n1=30+chi[z]*N;
      if(n1!=48&&n1!=50)continue;
      ++n1ok;
      if(!squarefree(coeff)){++bad;continue;}
      int n2=842+(type==6);
      for(int x=0;x<p;x++)for(int y=0;y<p;y++){
        F t{x,y},v{1,0};
        for(int j=(int)coeff.size()-2;j>=0;j--)v=v*t+F{coeff[j],0};
        n2+=chi[md(v.a*v.a-2*v.b*v.b)];
      }
      if((n1==48&&n2==790)||(n1==50&&n2==758)){
        printf("base %d %d %d %d %d %d n1 %d n2 %d\n",type,z,aa,bb,cc,dd,n1,n2); ++hit;
      }
     }
   }
   printf("summary %d tested %lld n1ok %lld bad %lld hits %lld\n",type,ntest,n1ok,bad,hit);
 }
}
