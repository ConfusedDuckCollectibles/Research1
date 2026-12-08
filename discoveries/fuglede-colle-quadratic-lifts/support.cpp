#include <bits/stdc++.h>
using namespace std;
using b9=bitset<512>;
const int B[16]={0,27,39,57,77,84,107,119,139,152,172,186,206,223,232,252};
template<unsigned N> bitset<N> zeros(array<int,N> w){
 for(unsigned b=1;b<N;b<<=1)for(unsigned i=0;i<N;i+=2*b)for(unsigned j=i;j<i+b;j++){int a=w[j], c=w[j+b];w[j]=a+c;w[j+b]=a-c;}
 bitset<N> z;for(unsigned i=1;i<N;i++)if(!w[i])z.set(i);return z;
}
struct MaxClique{
 b9 adj[512]; int best=0;
 void dfs(b9 P,int k){
  if(k+P.count()<=best||best>=15)return;
  unsigned order[512],bound[512];int n=0,c=0;
  for(b9 q=P;q.any();){
   c++; b9 r=q;
   while(r.any()){
    auto v=r._Find_first();q.reset(v);r.reset(v);r&=~adj[v];order[n]=v;bound[n++]=c;
   }
  }
  for(int i=n-1;i>=0;i--){
   if(k+bound[i]<=best||best>=15)return;
   auto v=order[i];b9 q=P&adj[v];
   if(q.none())best=max(best,k+1); else dfs(q,k+1);
   P.reset(v);
  }
 }
 int find(const b9& z){
  for(int v=z._Find_first();v<512;v=z._Find_next(v))
   for(int u=z._Find_first();u<512;u=z._Find_next(u))if(z[u^v])adj[v].set(u);
  dfs(z,0); return best+1;
 }
};
int main(){
 int idx=0,os=0;
 while(cin>>idx>>os){
  array<int,32> a{};
  for(int x=0;x<32;x++){
   int out=B[x&15]&15;
   if(x&16)for(int i=0;i<4;i++)if((x>>i)&1)out^=(idx>>(4*i))&15;
   a[x]=16*x+out;
  }
  array<int,512> fa{};for(int x:a)fa[x]=1;
  auto force=~zeros<512>(fa);force.reset(0);
  auto cl=MaxClique{}.find(force);
  cout<<idx<<' '<<os<<' '<<force.count()<<' '<<cl<<endl;
 }
}
