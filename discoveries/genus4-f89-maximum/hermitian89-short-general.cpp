#include <array>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
struct Z{int a=0,b=0;Z operator+(Z x)const{return {a+x.a,b+x.b};}Z operator-(Z x)const{return {a-x.a,b-x.b};}Z operator*(Z x)const{return {a*x.a-2*b*x.b,a*x.b+b*x.a};}Z co()const{return {a,-b};}int N()const{return a*a+2*b*b;}};
using Bits=array<int,4>;
using H4=array<array<Z,4>,4>;
using Vec=array<Z,4>;
H4 H;Vec v;
Bits A,lim;
int r,detVal;
vector<array<int,3>> shortResidues;
int juxtapose(Bits u,int k){int a=0;for(int j=0;j<4;j++)if(k>>j&1)a^=u[j];return a;}
Z determinant(int exclude){
 int K[3],k=0;for(int i=0;i<4;i++)if(i!=exclude)K[k++]=i;
 Z answer=Z{};
 int S[]={0,1,2};
 do{
  int sign=1;for(int i=0;i<3;i++)for(int j=i+1;j<3;j++)if(S[i]>S[j])sign=-sign;
  answer=answer+Z{sign,0}*H[K[0]][K[S[0]]]*H[K[1]][K[S[1]]]*H[K[2]][K[S[2]]];
 }while(next_permutation(S,S+3));
 return answer;
}
void walk(int j,int q){
 if(j==4){
  if(q<1||q>4)return;
  int a=0,b=0;for(int i=0;i<4;i++){a|=(v[i].a&1)<<i;b|=(v[i].b&1)<<i;}
  shortResidues.push_back({q,a,b});
  return;
 }
 Z L{};for(int k=0;k<j;k++)L=L+v[k].co()*H[k][j];
 int d=H[j][j].a;
 int s=(int)sqrt(lim[j]);
 if(j==3 && d*(4-q)+L.N()<0)return;
 for(int x=-s;x<=s;x++)for(int y=-s;y<=s;y++){
  int N=x*x+2*y*y;
  if(N>lim[j])continue;
  int t=q+d*N+2*(L.a*x-2*L.b*y);
  if(j==3&&(t<1||t>4))continue;
  v[j]={x,y};walk(j+1,t);
 }
}
bool good(const Bits&C){
 for(int i=0;i<4;i++)for(int j=0;j<i;j++)if((C[i]>>j^C[j]>>i^H[i][j].b)&1)return false;
 return true;
}
int main(int argc,char**v){
 assert(argc==2);r=atoi(v[1]);detVal=1<<(4-r);
 long long hist[6]={};
 int idx=-1, covered=0, minleft=100;
 while(scanf("%d",&idx)==1){
  for(auto &row:H)for(auto &z:row)assert(scanf("%d%d",&z.a,&z.b)==2);
  for(int i=0;i<4;i++){
   A[i]=0;for(int j=0;j<4;j++)A[i]|=(H[j][i].a&1)<<j;
   auto d=determinant(i);assert(!d.b&&d.a>0);lim[i]=4*d.a/detVal;
  }
  vector<int> im;bool seen[16]={};for(int b=0;b<16;b++){int c=juxtapose(A,b);if(!seen[c])im.push_back(c);seen[c]=true;}
  assert(im.size()==(1u<<r));
  shortResidues.clear();walk(0,0);sort(shortResidues.begin(),shortResidues.end());shortResidues.erase(unique(shortResidues.begin(),shortResidues.end()),shortResidues.end());
  for(int x:im)for(int y:im)for(int z:im)for(int w:im){
   Bits C{x,y,z,w};if(!good(C))continue;
   bool c1=0,c2=0,n2=0,o2=0;
   for(auto p:shortResidues){
    int q=p[0],a=p[1],b=p[2];
    bool raw=juxtapose(A,b)==juxtapose(C,a);
    bool other=juxtapose(A,a^b)==juxtapose(C,a);
    if(q==1&&(raw||other))c1=1;
    if(q==2){if(raw)n2=1;if(other)o2=1;}
    if(raw&&juxtapose(A,a)==0){if(q==2)c1=1;if(q==4)c2=1;}
   }
   int k=c1?1:c2?2:n2?3:o2?4:5;
   hist[k]++;
   if(k==5)printf("left %d %d %d %d %d\n",idx,x,y,z,w);
  }
 }
 printf("r %d counts degree1 %lld maximal2 %lld R12 %lld R22 %lld leftover %lld\n",r,hist[1],hist[2],hist[3],hist[4],hist[5]);
}
