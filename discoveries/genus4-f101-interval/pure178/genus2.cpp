#include <cstdio>
#include <vector>
#include <array>
#include <algorithm>
using namespace std;
const int p=101;
int mod(int x){return (x%p+p)%p;}
using Cub=array<int,3>;
int main(){
 int chi[p]; fill(chi,chi+p,-1); for(int j=1;j<p;++j)chi[j*j%p]=1;chi[0]=0;
 auto val=[](Cub f,int x){return mod(((x+f[0])*x+f[1])*x+f[2]);};
 auto irr=[&](Cub f){for(int x=0;x<p;++x)if(!val(f,x))return false;return true;};
 Cub f={0,1,0};while(!irr(f))++f[2];
 printf("fixed %d %d %d\n",f[0],f[1],f[2]);
 int chif[p];for(int x=0;x<p;++x)chif[x]=chi[val(f,x)];
 int n=0,n38=0;
 for(int a=0;a<p;++a)for(int b=0;b<p;++b)for(int c=0;c<p;++c){
  Cub g={a,b,c};if(g==f||!irr(g))continue;++n;
  int S=1;for(int x=0;x<p;++x)S+=chif[x]*chi[val(g,x)];
  if(abs(S)!=38)continue;++n38;
  printf("candidate %d %d %d %d\n",a,b,c,S);
 }
 printf("n %d first %d\n",n,n38);
}
