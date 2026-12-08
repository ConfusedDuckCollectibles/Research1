#include "bitsets.hpp"
#include <set>
#include <map>
using M=Mask<256>;
using V=array<int,16>;
using K=array<U,4>;
array<M,256> shifts,obstruct,containing;
M all;
array<array<int8_t,256>,256> fw;
uint64_t nodes=0,leaves=0,cap;
map<K,V> reps;
V a{};
bool collect(M avail,M unseen,int k){
 if(++nodes>cap)return false;
 if(k==16){
   assert(!unseen.any());++leaves;
   M zeros;
   for(int d=1;d<256;d++){
     int z=0;for(int t:a)z+=fw[t][d];if(z==0)zeros.add(d);
   }
   if(reps.find(zeros.x)==reps.end())reps[zeros.x]=a;
   if((leaves%100000)==0)cerr<<"nodes "<<nodes<<" leaves "<<leaves<<" support masks "<<reps.size()<<endl;
   return true;
 }
 int bv=300; M choose;
 for(auto u=unseen;u.any();){
   int z=u.take();u.del(z);auto can=avail&containing[z];int n=can.n();
   if(!n)return true;
   if(n<bv){bv=n;choose=can;if(bv==1)break;}
 }
 while(choose.any()){
   int v=choose.take();choose.del(v);a[k]=v;auto next=avail;next.subtract(obstruct[v]);auto want=unseen;want.subtract(shifts[v]);
   if(!collect(next,want,k+1))return false;
 }
 return true;
}
int main(int argc,char**argv){
 cap=argc>1?strtoull(argv[1],nullptr,10):10000000;
 for(int x=0;x<256;x++)for(int b:B){shifts[x].add(x^b);containing[x^b].add(x);}
 for(int x=0;x<256;x++){all.add(x);for(int y=0;y<256;y++){if((shifts[x]&shifts[y]).any())obstruct[x].add(y);fw[x][y]=1-2*__builtin_parity(x&y);}}
 M unseen=all,avail=all;unseen.subtract(shifts[0]);avail.subtract(obstruct[0]);
 bool complete=collect(avail,unseen,1);
 cerr<<"census nodes "<<nodes<<" leaves "<<leaves<<" support masks "<<reps.size()<<" complete "<<complete<<endl;
 for(auto [k,a]:reps){for(int v:a)cout<<v<<' ';cout<<'\n';}
}
