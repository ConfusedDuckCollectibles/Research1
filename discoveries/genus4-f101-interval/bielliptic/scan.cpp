// Portable blocked table scan; outputs all coefficients with absolute score >=50.
// Compile using C++17. OpenMP, when available, processes different B parameters.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
int mod(int r){return (r%101+101)%101;}
int main(int argc,char**argv){
 assert(argc>=3);
 int alpha=atoi(argv[1]), beta=atoi(argv[2]), from=argc>3?atoi(argv[3]):0,until=argc>4?atoi(argv[4]):103;
 int cutoff=argc>5?atoi(argv[5]):50;
 assert(from>=0&&from<until&&until<=103);
 int chi[101];fill(chi,chi+101,-1);chi[0]=0;
 for(int w=1;w<101;++w)chi[w*w%101]=1;
 vector<pair<int,int>> p;
 for(int x=0;x<101;++x)for(int y=0;y<=50;++y)if(y*y%101==mod(x*x*x+alpha*x+beta))p.emplace_back(x,y);
 assert(p.size()<=63);
 printf("BASE %d %d\n",alpha,beta);
 #pragma omp parallel for schedule(dynamic)
 for(int b=from;b<until;++b){
  alignas(64) signed char tab[63][101][128];
  for(int i=0;i<(int)p.size();++i){
   auto [x,y]=p[i];int tau=mod((b==102?0:b==101?1:x+b)*y);
   for(int u=0;u<101;++u)for(int a=0;a<128;++a)
    tab[i][u][a]=chi[mod(u+a+tau)]+(y?chi[mod(u+a-tau)]:0);
  }
  long long groups=0,hits=0; int best=0; array<int,4> coeff{};
  for(int a3=b>=101?1:0;a3<=(b==102?1:50);++a3)for(int a2=0;a2<101;++a2){
   alignas(64) signed char s[101][128];
   for(int a1=0;a1<101;++a1)fill(s[a1],s[a1]+128,chi[a3]);
   for(int i=0;i<(int)p.size();++i){
    int x=p[i].first,c=mod((a3*x+a2)*x*x);
    for(int a1=0;a1<101;++a1){
     for(int j=0;j<128;++j)s[a1][j]+=tab[i][c][j];
     c+=x;if(c>=101)c-=101;
    }
   }
   for(int a1=0;a1<101;++a1){
    ++groups;
    for(int j=0;j<101;++j){
     int T=s[a1][j];
     if(a3==(b>=101?1:0)&&a2==0&&(a1==1||a1==51)){
      int q=chi[a3];
      for(auto [x,y]:p){
       int r=mod(((a3*x+a2)*x+a1)*x+j), t=mod((b==102?0:b==101?1:x+b)*y);
       q+=chi[mod(r+t)]+(y?chi[mod(r-t)]:0);
      }
      assert(q==T);
     }
     if(abs(T)>best){best=abs(T);coeff={a3,a2,a1,j};}
     if(abs(T)>=cutoff){
      ++hits;
      #pragma omp critical
      {printf("HIT B %d A %d %d %d %d score %d\n",b,a3,a2,a1,j,T);}
     }
    }
   }
  }
  #pragma omp critical
  {printf("DONE B %d groups %lld high %lld max %d A %d %d %d %d\n",b,groups,hits,best,coeff[0],coeff[1],coeff[2],coeff[3]);fflush(stdout);}
 }
}
