#ifndef COVER5BASE_CPP
#define COVER5BASE_CPP
#define main cover_main
#include "cover.cpp"
#undef main
#include <immintrin.h>
#include <cstdint>
#include <omp.h>
using R8=array<int,8>;
constexpr int Q4=390625;
R8 co(int a,int b){
 return {a/15625,a/625%25,a/25%25,a%25,b/15625,b/625%25,b/25%25,b%25};
}
vector<R8> basis(Pt p,const Ext& e){
 vector<R8> out;
 for(auto q:points(e)){
  if(q==O){out.push_back(p==O?R8{0,0,0,0,0,0,0,1}:R8{0,0,0,0,0,1,0,0});continue;}
  if(q==p){out.push_back({0,0,0,0,0,0,1,0});continue;}
  auto [x,y]=q;int x2=e.mul(x,x),x3=e.mul(x2,x),xy=e.mul(x,y);
  if(p==O)out.push_back({1,x,y,x2,xy,x3,e.mul(x2,y),e.mul(x,x3)});
  else {
   int u=e.pow(e.add(x,1),e.size-2);
   out.push_back({1,x,y,x2,xy,x3,u,e.mul(y,u)});
  }
 }
 return out;
}
int ev(const R8& m,const R8& z,const Ext& e){
 int v=0;for(int i=0;i<8;i++)v=e.add(v,e.scalar(m[i],z[i]));return v;
}
struct alignas(64) Byte{unsigned char z[64]{};};
alignas(64) unsigned char signs[64];
inline pair<int,int> count(const Byte& l,const Byte& r,bool shift0){
#ifdef __AVX512VBMI__
 auto z=_mm512_add_epi8(_mm512_load_si512(l.z),_mm512_load_si512(r.z));
 auto lo=_mm512_and_si512(z,_mm512_set1_epi8(15));
 auto hi=_mm512_and_si512(_mm512_srli_epi16(z,4),_mm512_set1_epi8(15));
 // Digit sums are 0..8. One subtract-five reduction each is enough.
 lo=_mm512_mask_sub_epi8(lo,_mm512_cmpgt_epi8_mask(lo,_mm512_set1_epi8(4)),lo,_mm512_set1_epi8(5));
 hi=_mm512_mask_sub_epi8(hi,_mm512_cmpgt_epi8_mask(hi,_mm512_set1_epi8(4)),hi,_mm512_set1_epi8(5));
 auto idx=_mm512_add_epi8(lo,_mm512_add_epi8(hi,_mm512_slli_epi16(hi,2)));
 auto sig=_mm512_permutexvar_epi8(idx,_mm512_load_si512(signs));
 auto sums=_mm512_sad_epu8(sig,_mm512_setzero_si512());
 return {int(_mm512_reduce_add_epi64(sums))-64,
          shift0?int(__builtin_popcountll(_mm512_testn_epi8_mask(idx,idx)&((1ULL<<36)-1))):0};
#else
 int sum=0,zeros=0;
 for(int i=0;i<36;i++){
  unsigned v=l.z[i]+r.z[i];
  int d=(v%16)%5+5*((v/16)%5);
  sum+=k.chi[d];zeros+=d==0;
 }
 return {sum,shift0?zeros:0};
#endif
}
#ifndef G5_LIBRARY
int main(int ac,char**av){
 assert(ac>=3);int id=stoi(av[1]),least=stoi(av[2]);Pt p=id?Pt{4,0}:O;
 Ext e(1),w(2);auto mat=basis(p,e),m2=basis(p,w);
 assert(mat.size()==36&&m2.size()==576);
 for(int i=0;i<25;i++)signs[i]=k.chi[i]+1;
 map<int,set<pair<int,int>>> lookup;ifstream f("allow.txt");int n1,n2,z1;while(f>>n1>>n2>>z1)lookup[n1].insert({n2,z1});
 assert(!lookup.empty());
 set<int> want;for(auto& [n,_]:lookup)if(n>=least)want.insert(n);
 vector<Byte> right(Q4),left(Q4);
 #pragma omp parallel for
 for(int i=0;i<Q4;i++){
  R8 l=co(i,0),r=co(0,i);
  for(int j=0;j<36;j++){int a=ev(mat[j],l,e),b=ev(mat[j],r,e);left[i].z[j]=a%5+16*(a/5);right[i].z[j]=b%5+16*(b/5);}
 }
 vector<int> prefix;
 for(int a=0;a<Q4;a++){int u=a;while(u>=25)u/=25;if(u==1||a==0)prefix.push_back(a);}
 // Store normalized field digits in four nibbles, so adding two
 // encoded field values never carries between coordinates.
 auto p2=points(w);vector<R8> orbits;
 for(int i=1;i<(int)p2.size();i++){
  auto [x,y]=p2[i];if(p2[i]<Pt{w.pow(x,25),w.pow(y,25)})orbits.push_back(m2[i]);
 }
 assert(orbits.size()==270);
 using WordRow=array<uint16_t,270>;
 vector<WordRow> el(prefix.size()),er(Q4);
 auto packed=[](int z){uint32_t r=0;for(int j=0;j<4;j++,z/=5)r|=uint32_t(z%5)<<(5*j);return r;};
 array<array<array<uint32_t,25>,8>,270> tab{};
 for(int j=0;j<270;j++)for(int k=0;k<8;k++)for(int c=0;c<25;c++)tab[j][k][c]=packed(w.scalar(orbits[j][k],c));
 uint16_t normalize[1024];for(int j=0;j<1024;j++)normalize[j]=(j%32%5)+16*((j/32)%5);
 signed char score[65536];
 for(int j=0;j<65536;j++){
  int z=j%16%5+5*((j>>4)%16%5)+25*((j>>8)%16%5)+125*((j>>12)%5);
  score[j]=w.leg[z];
 }
 auto fillrow=[&](WordRow& row,int which,int off){
  auto z=co(which,0);
  for(int j=0;j<270;j++){
   auto& t=tab[j];uint32_t v=t[off][z[0]]+t[off+1][z[1]]+t[off+2][z[2]]+t[off+3][z[3]];
   row[j]=normalize[v&1023]+256*normalize[v>>10];
  }
 };
 #pragma omp parallel for
 for(int j=0;j<Q4;j++)fillrow(er[j],j,4);
 #pragma omp parallel for
 for(int j=0;j<(int)prefix.size();j++)fillrow(el[j],prefix[j],0);
 long long tested=0,before=0,after=0,wrong=0;
 int plen=prefix.size();
 if(ac>3)plen=min(plen,stoi(av[3]));
 #pragma omp parallel for schedule(dynamic,1) reduction(+:tested,before,after,wrong)
 for(int j=0;j<plen;j++){
  int a=prefix[j];
  for(int b=0;b<Q4;b++){
   if(!a){
    int u=b;while(u>=25)u/=25;if(u!=1)continue;
   }
   tested++;
   auto [s,q]=count(left[a],right[b],true);
   const int nn=36+abs(s);
   if(!want.contains(nn))continue;
   assert(q<=8&&q>=0);
   R8 coeff=co(a,b);
   if(tested%31==0){int brute=0,zs=0;for(auto& pp:mat){int z=ev(pp,coeff,e);brute+=e.leg[z];zs+=!z;}wrong+=brute!=s||zs!=q;}
   before++;
   int sum2=0;
   for(int l=0;l<270;l++)sum2+=score[el[j][l]+er[b][l]];
   int n2=576+36-q+2*sum2;
   if((tested&16383)==0){
    int brute=0;for(auto& pp:m2)brute+=w.leg[ev(pp,coeff,w)];
    wrong+=(n2!=576+brute);
   }
   if(!lookup.at(nn).contains({n2,q}))continue;
   after++;
   #pragma omp critical
   cout<<id<<" "<<a<<" "<<b<<" "<<(s<0)<<" "<<nn<<" "<<n2<<" "<<q<<'\n';
  }
 }
 assert(wrong==0);
 if(ac==3)assert(tested==6357828776LL);
 cerr<<"class "<<id<<" tested "<<tested<<" rational pass "<<before<<" passed n2 "<<after<<" wrong "<<wrong<<"\n";
}
#endif
#endif
