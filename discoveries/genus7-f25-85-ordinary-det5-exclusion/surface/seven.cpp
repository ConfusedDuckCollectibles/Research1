#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#ifdef __AVX2__
#include <immintrin.h>
#endif
using U=uint8_t;
constexpr int N=35*35,P=(N+31)&~31,L=15625;
U A[25][25],M[25][25],neg[25];
int F(int a,int b){return (a%5)+5*(b%5);}
int ev(const U* a,const U* b,int n){
 int s=0;for(int i=0;i<n;i++)s=A[s][M[a[i]][b[i]]];
 return s;
}
std::array<U,3> vec(int j){return {U(j%25),U(j/25%25),U(j/625)};}
bool canon(const std::array<U,3>& a){for(auto x:a)if(x)return x==1;return false;}
std::vector<U> rd(const char* s,size_t n){
 std::ifstream f(s,std::ios::binary);assert(f);std::vector<U>a(n);
 f.read(reinterpret_cast<char*>(a.data()),n);assert(size_t(f.gcount())==n&&f.peek()==EOF);return a;
}
int eq(const U* a,const U* b){
 int s=0;
#ifdef __AVX2__
 for(int i=0;i<P;i+=32){auto x=_mm256_loadu_si256((const __m256i*)(a+i));auto y=_mm256_loadu_si256((const __m256i*)(b+i));s+=std::popcount((unsigned)_mm256_movemask_epi8(_mm256_cmpeq_epi8(x,y)));}
 return s;
#else
 for(int i=0;i<N;i++)s+=a[i]==b[i];
 return s;
#endif
}
using Row=std::array<U,7>;
std::vector<Row> kernel(std::array<Row,3> g){
 int k=0;int idx[7];std::fill(idx,idx+7,-1);
 for(int j=0;j<7;j++){
  int b=k;while(b<3&&!g[b][j])b++;
  if(b==3)continue;
  std::swap(g[k],g[b]);U z=1;while(M[g[k][j]][z]!=1)z++;
  for(int c=0;c<7;c++)g[k][c]=M[g[k][c]][z];
  for(int r=0;r<3;r++)if(r!=k){
   U b=neg[g[r][j]];
   for(int c=0;c<7;c++)g[r][c]=A[g[r][c]][M[b][g[k][c]]];
  }
  idx[j]=k++;
 }
 std::vector<Row> out;
 for(int j=0;j<7;j++)if(idx[j]<0){
  Row x{};x[j]=1;
  for(int i=0;i<7;i++)if(idx[i]>=0)x[i]=neg[g[idx[i]][j]];
  out.push_back(x);
 }
 return out;
}
int main(int argc,char** argv){
 assert(argc>=3);
 int typ=atoi(argv[2]);bool alternate=argc>=4;
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){
  A[a][b]=F(a+b,a/5+b/5);M[a][b]=F((a%5)*(b%5)+2*(a/5)*(b/5),a%5*(b/5)+(a/5)*(b%5));
  if(!A[a][b])neg[a]=b;
 }
 auto dat=rd(argv[1],5+N*42); const U* j=dat.data()+5;
 std::vector<U> p(size_t(625)*P,255),q(size_t(625)*P,0);
 U t0[625][2];bool cn[625]{};
 for(int i=0;i<625;i++){t0[i][0]=i%25;t0[i][1]=i/25;cn[i]=t0[i][0]?t0[i][0]==1:t0[i][1]==1;}
 uint64_t seen=0,cnt[100]{},more=0,maybe=0,ranks[8]{};
 for(int v=0;v<5;v++)for(int w=0;w<35;w++){
  const int ix=dat[v]*35+w;
  auto jv=j+42*ix;
  std::array<Row,3> local{};for(int k=0;k<3;k++)std::copy(jv+7*k,jv+7*k+7,local[k].begin());
  auto kb=kernel(local);ranks[kb.size()]++;
  assert(kb.size()==4);
  if(alternate)std::swap(kb[1],kb[2]);
  std::vector<std::array<U,4>> b;
  for(int i=0;i<N;i++){
   std::array<U,4> a;for(int k=0;k<4;k++)a[k]=ev(kb[k].data(),j+42*i,7);b.push_back(a);
  }
  for(int i=0;i<625;i++)for(int k=0;k<N;k++){
    p[size_t(i)*P+k]=ev(t0[i],b[k].data(),2);q[size_t(i)*P+k]=neg[ev(t0[i],b[k].data()+2,2)];
  }
  for(int x=0;x<625;x++)if(!x||cn[x])for(int y=0;y<625;y++)if(x||cn[y]){
   seen++;
   int n=eq(p.data()+size_t(x)*P,q.data()+size_t(y)*P);
   if(n<84||n>86)continue;
   cnt[n]++;
   U u[4]={t0[x][0],t0[x][1],t0[y][0],t0[y][1]};Row z{};
   for(int k=0;k<7;k++)for(int a=0;a<4;a++)z[k]=A[z[k]][M[u[a]][kb[a][k]]];
   int singular=0,check=0,fx[35]{},fy[35]{};
   for(int i=0;i<N;i++){
    auto s=j+42*i;
    if(ev(z.data(),s,7))continue;
    check++;
    fx[i/35]++;fy[i%35]++;
    singular+=!ev(z.data(),s+7,7)&&!ev(z.data(),s+14,7);
   }
   assert(check==n&&singular>=1);
   bool comp=false;for(int i=0;i<35;i++)comp|=(fx[i]>(typ<2?3:5)||fy[i]>(typ<2?4:6));
   if(singular>1||comp){more++;continue;}
   maybe++;
   U f=0;for(U a:z)if(a){f=a;break;}assert(f);
   U inv=1;while(M[f][inv]!=1)inv++;
   std::cout<<ix<<" "<<n;for(U a:z)std::cout<<" "<<int(M[a][inv]);std::cout<<"\n";
  }
 }
 assert(seen==2848300);
 std::cerr<<"tested "<<seen<<" target84 "<<cnt[84]<<" target85 "<<cnt[85]<<" target86 "<<cnt[86]<<" multi-singular or fiber "<<more<<" residual "<<maybe<<" rank4 "<<ranks[4]<<"\n";
}

