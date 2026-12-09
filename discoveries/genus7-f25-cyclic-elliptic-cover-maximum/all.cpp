#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <bit>
using namespace std;
using U=uint8_t;
#ifndef NS
#define NS 2
#endif
static_assert(NS==2||NS==3);
using B=uint64_t;
U A[25][25],M[25][25],I[25],N[25],C[25];
int prod(int a,int b){return (a%5*(b%5)+NS*(a/5)*(b/5))%5+5*((a%5*(b/5)+(a/5)*(b%5))%5);}
U powf(int a,int n){int r=1;while(n){if(n&1)r=M[r][a];a=M[a][a];n/=2;}return r;}
struct P{int x,y;};
vector<P> p;
int EA=0,EB=1,O;
int der(int x){return A[M[3][M[x][x]]][EA];}
int rhs(int x){return A[A[powf(x,3)][M[EA][x]]][EB];}
void curve(int a,int b){EA=a;EB=b;p.clear();for(int x=0;x<25;x++)for(int y=0;y<25;y++)if(M[y][y]==rhs(x)) p.push_back({x,y});O=p.size();p.push_back({-1,0});}
void init(){
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){
   A[a][b]=(a%5+b%5)%5+5*((a/5+b/5)%5);
   M[a][b]=prod(a,b);
   if(a&&M[a][b]==1)I[a]=b;
   if(A[a][b]==0)N[a]=b;
 }
 int x=1,g=2;while(powf(g,12)==1||powf(g,8)==1)++g;assert(g<25);
 for(int i=0;i<24;i++){C[x]=i%3;x=M[x][g];}
 C[0]=3;
 
}
struct Uniform{
 U b[6][25][36]{};
 int coeff[6]{};
 long long tested=0, high=0;
 int best=0;
 int type;
 vector<array<int,6>> cube;
 long long excluded=0;
 array<long long,109> hist{};
 Uniform(int m):type(m){
 auto [a,d]=p[m];
 for(int k=0;k<=25;k++){
  int a0=k==25?0:1,b0=k==25?1:k;
  array<int,6> c{};
  c[0]=powf(a0,3);c[m==O?1:3]=M[3][M[M[a0][a0]][b0]];
  c[4-(m==O)]=M[3][M[a0][M[b0][b0]]];
  c[5]=powf(b0,3);cube.push_back(c);
 }

 for(int j=0;j<(int)p.size();j++){
  auto [x,y]=p[j];
  array<int,6> e{};
  if(m==O){
   if(x<0)e[5]=1;
   else e={1,x,y,M[x][x],M[x][y],powf(x,3)};
  }else{
   if(x<0){e[2]=4;e[5]=4;}
   else if(x==a&&y==d)e[5]=powf(d?A[d][d]:der(a),3);
   else{
    int g=x==a ? M[der(a)][I[A[y][y]]] : M[A[y][d]][I[A[x][N[a]]]];
    e={1,x,y,g,M[g][g],powf(g,3)};
   }
  }
  for(int h=0;h<6;h++)for(int k=0;k<25;k++)b[h][k][j]=M[k][e[h]];
 }
 }
 void dfs(int k, const array<U,36>& v){
  if(k==6){
   ++tested; int count[4]{};
   for(int i=0;i<(int)p.size();i++)count[C[v[i]]]++;
   for(int i=0;i<3;i++){
    int n=3*count[i]+count[3];
    if(count[3]>6)continue;
    hist[n]++; best=max(best,n);
    if(n>=85 && n<=96){
     array<int,6> c{};copy(coeff,coeff+6,c.begin());
     if(find(cube.begin(),cube.end(),c)!=cube.end()){++excluded;continue;}
     ++high;
     cout<<"uniform "<<type<<" z "<<count[3]<<" residue "<<i<<" n "<<n<<" :";
     for(int x:coeff)cout<<" "<<x;
     cout<<"\n";
    }
   }
   return;
  }
  array<U,36> w;
  for(int a=0;a<25;a++){
   coeff[k]=a;
   for(int j=0;j<(int)p.size();j++)w[j]=A[v[j]][b[k][a][j]];
   dfs(k+1,w);
  }
 }
 void run(){
  for(int k=0;k<6;k++){
   fill(coeff,coeff+6,0);
   coeff[k]=1;
   array<U,36> v{}; copy(b[k][1],b[k][1]+36,v.begin());
   dfs(k+1,v);
  }
  assert(tested==10172526);
  best=0;for(int n=0;n<=96;n++)if(hist[n])best=n;
  cout<<"uniform summary "<<type<<" tested "<<tested<<" best "<<best<<" noncube high "<<high<<" cube high "<<excluded;
  for(int n=81;n<=108;n++) if(hist[n])cout<<" "<<n<<":"<<hist[n];
  cout<<"\n";
 }
};
struct Mask{B cl[4]{}; B malformed=0; array<int,3> coeff{};};
vector<Mask> masks(P q){
 int a=q.x,b=q.y;
 int eval[36][3]{},de[36][3]{};
 for(int j=0;j<(int)p.size();j++){
  auto [x,y]=p[j];
  if(a<0){
   if(x<0){eval[j][2]=4;de[j][1]=1;}
   else {
     eval[j][0]=1;eval[j][1]=x;eval[j][2]=y;
     de[j][1]=y?1:0;de[j][2]=y?M[der(x)][I[A[y][y]]]:1;
   }
  }else if(x<0){eval[j][1]=1;de[j][2]=4;}
  else if(x==a&&y==b){
   eval[j][2]=b?A[b][b]:der(a);
   de[j][0]=1;de[j][1]=a;de[j][2]=b?M[der(a)][I[A[b][b]]]:0;
  }
  else{
   int g=x==a ? M[der(a)][I[A[y][y]]] : M[A[y][b]][I[A[x][N[a]]]];
   eval[j][0]=1;eval[j][1]=x;eval[j][2]=g;
   de[j][1]=y?1:0;
   int dy=y?M[der(x)][I[A[y][y]]]:1;
   if(x==a){assert(y);de[j][2]=M[A[M[3][x]][N[M[dy][dy]]]][I[A[y][y]]];}
   else de[j][2]=M[A[dy][y?N[g]:0]][I[A[x][N[a]]]];

  }
 }
 vector<Mask> out;
 for(int s=0;s<3;s++){
  array<int,3> a{};a[s]=1;
  for(int n=0;n<(s==0?625:s==1?25:1);n++){
   for(int j=s+1,d=n;j<3;j++,d/=25)a[j]=d%25;
   Mask z;z.coeff=a;
   for(int j=0;j<(int)p.size();j++){
    int v=A[A[M[a[0]][eval[j][0]]][M[a[1]][eval[j][1]]]][M[a[2]][eval[j][2]]];
    z.cl[C[v]]|=B(1)<<j;
    if(!v && !A[A[M[a[0]][de[j][0]]][M[a[1]][de[j][1]]]][M[a[2]][de[j][2]]]) z.malformed|=B(1)<<j;

   }
   assert(popcount(z.cl[3])<=3);
   out.push_back(z);
  }
 }
 assert(out.size()==651);
 return out;
}
#include "ell.inc"
int main(int argc,char** argv){
 init();
 bool seen[25][25]{};
 int eligible=0,total=0;
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){
  if(seen[a][b])continue;
  for(int u=1;u<25;u++) seen[M[a][powf(u,4)]][M[b][powf(u,6)]]=true;
  if(A[M[4][powf(a,3)]][M[2][M[b][b]]]==0)continue;
  total++;
  curve(a,b);
  if(p.size()<29)continue;
  eligible++;
  cout<<"model "<<a<<" "<<b<<" points "<<p.size()<<endl;
  if(argc>1&&string(argv[1])=="models")continue;
  vector<int> two;
  for(int i=0;i<(int)p.size();i++){
   int j=ell(i,i).r;
   if(find(two.begin(),two.end(),j)==two.end())two.push_back(j);
  }
  bool used[36]{};
  for(int i=0;i<(int)p.size();i++)if(!used[i]){
   for(int j:two)used[ell(i,j).r]=true;
   Uniform(i).run();
  }
  twisted();
 }
 cout<<"total isomorphism classes "<<total<<" eligible "<<eligible<<"\n";
}
