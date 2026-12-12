#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
int mul(int a,int b){return ((a%5)*(b%5)+2*(a/5)*(b/5))%5+5*((a%5*(b/5)+a/5*(b%5))%5);}
int add(int a,int b){return (a%5+b%5)%5+5*((a/5+b/5)%5);}
int exp8(int a){int w=1;for(int i=0;i<8;i++)w=mul(w,a);return w;}
int main(int argc,char**argv){bool alt=argc>1;ifstream f("deg5.in");int c,t,v,w;f>>c>>t>>v>>w;int cats[25];
 cats[0]=-1;for(int i=1;i<25;i++){int k=exp8(i);cats[i]=k==1?0:k==w?1:2;}
 int basis[36][35][5],s[36];for(int i=0;i<36;i++){int j;f>>j>>s[i];assert(i==j);for(auto &r:basis[i])for(int &u:r)f>>u;}
 assert(f.good());
 #pragma omp parallel for schedule(dynamic)
 for(int ip=0;ip<36;ip++){
  vector<int> idx;for(int j=0;j<5;j++)if(j!=s[ip])idx.push_back(j);
  int maximum=0,total=0,count85=0;array<int,5> winner{};
  for(int a=0;a<25;a++)for(int b=0;b<25;b++)for(int c=0;c<25;c++)for(int d=0;d<25;d++){
   int w[5]{};w[s[ip]]=1;w[idx[0]]=a;w[idx[1]]=b;w[idx[2]]=c;w[idx[3]]=d;
   int co[3]={};bool ok=true;
   for(int j=0;j<35;j++){
    auto &r=basis[ip][alt?34-j:j];int x=0;for(int k=0;k<5;k++)x=add(x,mul(w[k],r[k]));
    int col=cats[x];if(col<0){ok=false;break;}co[col]++;
   }
   if(ok){total++;for(int j=0;j<3;j++){int n=1+3*co[j];if(n>maximum){maximum=n;winner={a,b,c,d,j};}count85+=n==85;}}
  }
  #pragma omp critical
  {cout<<ip<<" "<<total<<" "<<maximum<<" "<<count85;for(auto k:winner)cout<<' '<<k;cout<<endl;}
 }
}
