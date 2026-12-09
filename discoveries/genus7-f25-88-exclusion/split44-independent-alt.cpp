#include <cstdint>
#include <cassert>
#include <array>
#include <vector>
#include <fstream>
#include <cstdio>
#include <algorithm>
#include <omp.h>
using namespace std;
int add[25][25],mul[25][25];
bool square[25];
struct Z{int n;vector<array<unsigned char,7>> r;vector<unsigned> S,out;};
vector<Z> V;
int main(){
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){
  add[a][b]=(a%5+b%5)%5+5*((a/5+b/5)%5);
  mul[a][b]=(a%5*(b%5)+3*(a/5)*(b/5))%5+5*((a%5*(b/5)+a/5*(b%5))%5);
 }
 for(int a=1;a<25;a++)square[mul[a][a]]=1;
 int sv[12],l=0;for(int a=1;a<25;a++)if(square[a])sv[l++]=a;
 ifstream f("systems-alt.bin",ios::binary);
 for(int m;(m=f.get())!=EOF;){
  assert(f.get()==0);int q=f.get()+0; int h=f.get();q+=256*h;
  Z z;z.n=m;z.r.resize(m);z.S.resize(q);
  f.read((char*)z.r.data(),7*m);f.read((char*)z.S.data(),4*q);assert(f.good());
  V.push_back(move(z));
 }
 assert(V.size()==1225);
 #pragma omp parallel for schedule(dynamic)
 for(unsigned k=0;k<V.size();k++){
  auto& z=V[k];
  // Different enumeration: tabulate left and right triples entirely
  // then intersect right-triple bitsets bucketed on each independent test sum.
  constexpr int T=1728,W=27,B=7;
  uint64_t bit[B][25][W]{};
  unsigned char L[T][37],R[T][37];assert(z.n<=37);
  for(unsigned j=0;j<z.r.size();j++){
   auto r=z.r[j];
   for(int a=0;a<12;a++)for(int b=0;b<12;b++)for(int c=0;c<12;c++){
    int t=144*a+12*b+c;
    L[t][j]=add[add[r[0]][mul[r[1]][sv[a]]]][add[mul[r[2]][sv[b]]][mul[r[3]][sv[c]]]];
    R[t][j]=add[mul[r[4]][sv[a]]][add[mul[r[5]][sv[b]]][mul[r[6]][sv[c]]]];
    if(j<B)for(int d=0;d<25;d++)if(square[add[d][R[t][j]]])bit[j][d][t/64]|=1ULL<<(t%64);
   }
  }
  for(int a=0;a<T;a++)for(int w=0;w<W;w++){
   auto m=bit[0][L[a][0]][w]&bit[1][L[a][1]][w]&bit[2][L[a][2]][w];
   for(int j=3;j<B && m;j++)m&=bit[j][L[a][j]][w];
   for(;m;m&=m-1){
    int b=64*w+__builtin_ctzll(m);
    unsigned j=B;
    for(;j<z.r.size();j++)if(!square[add[L[a][j]][R[b][j]]])break;
    if(j==z.r.size()){
     unsigned s=0;for(int v:{a,b})for(int h:{144,12,1})s=25*s+sv[v/h%12];
     z.out.push_back(s);
    }
   }
  }
 }
 size_t all=0,fail=0;for(unsigned k=0;k<V.size();k++){
   auto& z=V[k];all+=z.out.size();
   for(auto a:z.out)if(!binary_search(z.S.begin(),z.S.end(),a)){printf("%u %u\n",k,a);fail++;}
   for(auto a:z.S)assert(binary_search(z.out.begin(),z.out.end(),a));
 }
 printf("systems %zu passing %zu nonsquare %zu\n",V.size(),all,fail);
}

