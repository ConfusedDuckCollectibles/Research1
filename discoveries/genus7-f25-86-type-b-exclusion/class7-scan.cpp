#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#ifdef __BMI2__
#include <immintrin.h>
#endif
#include <iostream>
#include <vector>
using B=uint8_t;
const int Q=25,L=15625;
B A[25][25],M[25][25];
unsigned pd[25];
unsigned pack(B a,B b,B c){return pd[a]|(pd[b]<<8)|(pd[c]<<16);}
unsigned idx(unsigned a){
#ifdef __BMI2__
    return _pext_u32(a,0x777777u);
#else
    return (a&7u)|((a>>1)&56u)|((a>>2)&448u)|((a>>3)&3584u)|((a>>4)&28672u)|((a>>5)&229376u);
#endif
}
unsigned addp(unsigned a,unsigned b){unsigned u=a+b;unsigned h=((u+0x333333u)&0x888888u)>>3;return idx(u-5u*h);}
int eg(int x,int y){return (x%5)+5*(y%5);}
int dot(const B* a,const B* b,int n){int s=0;for(int i=0;i<n;i++)s=A[s][M[a[i]][b[i]]];return s;}
std::array<B,3> vec(int c){return {B(c%25),B((c/25)%25),B(c/625)};}
bool projective(std::array<B,3> a){for(B c:a)if(c)return c==1;return false;}
int main(int argc,char** argv){
 assert(argc==2);
 for(int a=0;a<25;a++){pd[a]=(a%5)|((a/5)<<4);for(int b=0;b<25;b++){
  A[a][b]=eg(a+b,a/5+b/5);
  M[a][b]=eg((a%5)*(b%5)+2*(a/5)*(b/5),(a%5)*(b/5)+(a/5)*(b%5));
 }}
 for(int a=0;a<25;a++)for(int b=0;b<25;b++)assert(addp(pack(a,b,a),pack(b,a,b))==idx(pack(A[a][b],A[a][b],A[a][b])));
 std::ifstream f(argv[1],std::ios::binary);
 const int block=18+36*3;std::vector<B> table(block*36);f.read(reinterpret_cast<char*>(table.data()),table.size());assert(f.gcount()==int(table.size()));assert(f.peek()==EOF);
 std::vector<unsigned> p0(36*L),p1(36*L);
 std::vector<uint16_t> zero(36*(1<<18));
 for(int i=0;i<36;i++){
  const B* b=table.data()+i*block;
  for(int j=0;j<L;j++){
   auto v=vec(j);
   p0[i*L+j]=pack(dot(b+0,v.data(),3),dot(b+6,v.data(),3),dot(b+12,v.data(),3));
   p1[i*L+j]=pack(dot(b+3,v.data(),3),dot(b+9,v.data(),3),dot(b+15,v.data(),3));
   unsigned n=0;for(int t=0;t<36;t++)n+=dot(b+18+3*t,v.data(),3)==0;
   assert((j==0&&n==36)||(j!=0&&n<=3));
   zero[(i<<18)+idx(pack(v[0],v[1],v[2]))]=j==0?256:n;
  }
 }
 std::array<uint16_t,L> total{};
 uint64_t tested=0,noncomponent=0;std::array<uint64_t,109> hist{};
 for(int a=0;a<L;a++)if(a==0||projective(vec(a))){
  total.fill(0);
  for(int i=0;i<36;i++){
   const unsigned x=p0[i*L+a];const auto* p=p1.data()+i*L;const auto* h=zero.data()+(i<<18);
   for(int b=0;b<L;b++) total[b]+=h[addp(x,p[b])];
  }
  for(int b=0;b<L;b++) if(a||projective(vec(b))){
   tested++;unsigned z=total[b];
   if(z<256){noncomponent++;assert(z<=108);hist[z]++; if(z==86) printf("%d %d\n",a,b);}
  }
 }
 assert(tested==10172526);
 std::cerr<<"tested "<<tested<<" no vertical component "<<noncomponent<<" 86-points "<<hist[86]<<" range ";
 for(unsigned i=0;i<hist.size();i++)if(hist[i])std::cerr<<i<<':'<<hist[i]<<',';
 std::cerr<<'\n';
}
