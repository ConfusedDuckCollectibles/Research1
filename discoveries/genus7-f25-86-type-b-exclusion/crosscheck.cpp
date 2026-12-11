#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <vector>
using B=uint8_t;
B A[25][25],M[25][25];
int eg(int x,int y){return (x%5)+5*(y%5);}
int dot(const B* a,const B* b){int s=0;for(int i=0;i<6;i++)s=A[s][M[a[i]][b[i]]];return s;}
int main(int argc,char** argv){
 assert(argc==3||argc==4);
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){
  A[a][b]=eg(a+b,a/5+b/5);
  M[a][b]=eg((a%5)*(b%5)+2*(a/5)*(b/5),(a%5)*(b/5)+(a/5)*(b%5));
 }
 std::ifstream f(argv[1],std::ios::binary);
 std::vector<B> table(36*36*18);f.read(reinterpret_cast<char*>(table.data()),table.size());assert(f.gcount()==int(table.size()));assert(f.peek()==EOF);
 std::ifstream hits(argv[2]);assert(hits);
 uint64_t n=0,non=0,horiz=0,vert=0,rs=0;int a,b;
 while(hits>>a>>b){
  ++n;
  B v[6]={B(a%25),B((a/25)%25),B(a/625),B(b%25),B((b/25)%25),B(b/625)};
  int c=0;
  std::array<int,36> qcount{},pcount{};
  bool singular=false;
  for(int i=0;i<1296;i++){
   const B* d=table.data()+i*18;
   if(dot(v,d))continue;
   ++c;
   singular |= !dot(v,d+6)&&!dot(v,d+12);
   ++qcount[i%36];++pcount[i/36];
  }
  assert(c==86);
  bool hi=false,ve=false;
  for(int j=0;j<36;j++){
   hi|=qcount[j]>3;ve|=pcount[j]>3;
   assert(qcount[j]<=3||qcount[j]==36);
   assert(pcount[j]<=3||pcount[j]==36);
  }
  if(argc==4)assert(!hi);else assert(!ve);
  horiz+=hi;vert+=ve;rs+=singular;
  if(!hi&&!ve){
   printf("%d %d %u\n",a,b,unsigned(singular));
   non+=!singular;
  }
 }
 assert(hits.eof());
 std::cerr<<"checked "<<n<<" H "<<horiz<<" V "<<vert<<" rational_singular "<<rs<<" surviving "<<non<<'\n';
}
