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
int main(int argc,char** argv){
 bool other=argc>1;
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){
  A[a][b]=F(a+b,a/5+b/5);M[a][b]=F((a%5)*(b%5)+2*(a/5)*(b/5),a%5*(b/5)+(a/5)*(b%5));
  // The first product's %5 grouping is checked against the literal form below.
  assert(M[a][b]==F((a%5)*(b%5)+2*(a/5)*(b/5),(a%5)*(b/5)+(a/5)*(b%5)));
  if(!A[a][b])neg[a]=b;
 }
 auto t=rd("ord-surface-rows.bin",N*6),j=rd("ord-surface-jets.bin",N*18);
 std::vector<U> p(size_t(L)*P,255),q(size_t(L)*P,0);
 for(int z=0;z<L;z++){
  auto v=vec(z);
  for(int i=0;i<N;i++){if(other){
   const U* zt=t.data()+6*i;
   U a[3]={zt[0],zt[2],zt[4]}, b[3]={zt[1],zt[3],zt[5]};
   p[size_t(z)*P+i]=ev(v.data(),a,3);q[size_t(z)*P+i]=neg[ev(v.data(),b,3)];
  }else{
   p[size_t(z)*P+i]=ev(v.data(),t.data()+6*i,3);q[size_t(z)*P+i]=neg[ev(v.data(),t.data()+6*i+3,3)];
  }}
 }
 uint64_t seen=0,at86=0,cmp=0,sing=0,ret=0;
 for(int x=0;x<L;x++)if(x==0||canon(vec(x))){
  auto a=vec(x);
  for(int y=0;y<L;y++)if(x||canon(vec(y))){
   seen++;
   if(eq(p.data()+size_t(x)*P,q.data()+size_t(y)*P)!=86)continue;
   at86++;auto b=vec(y);U z[6]={a[0],a[1],a[2],b[0],b[1],b[2]};
   if(other){const U zt[6]={a[0],b[0],a[1],b[1],a[2],b[2]};std::copy(zt,zt+6,z);}
   U f=0;for(auto v:z)if(v){f=v;break;}assert(f);
   U w=1;while(M[f][w]!=1)++w;
   const int c=M[z[0]][w]+25*M[z[1]][w]+625*M[z[2]][w],
             d=M[z[3]][w]+25*M[z[4]][w]+625*M[z[5]][w];
   std::cout<<c<<" "<<d<<"\n";
   int n=0,c1[35]={},c2[35]={};bool bad=false;
   for(int i=0;i<N;i++){
    const U* j0=j.data()+18*i;
    for(int k=0;k<6;k++)assert(j0[k]==t[6*i+k]);
    if(ev(z,j0,6))continue;
    n++;c1[i/35]++;c2[i%35]++;
    bad|=!ev(z,j0+6,6)&&!ev(z,j0+12,6);
   }
   assert(n==86);
   bool comp=false;
   for(int a=0;a<35;a++)comp|=c1[a]>5||c2[a]>5;
   cmp+=comp;sing+=bad;
   if(!comp&&!bad)ret++;
  }
 }
 assert(seen==10172526);
 std::cerr<<"sections "<<seen<<" rational count 86 "<<at86<<" fiber component "<<cmp<<" rational singular "<<sing<<" no obstruction here "<<ret<<"\n";
}
