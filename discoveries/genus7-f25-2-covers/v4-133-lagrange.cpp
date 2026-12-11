#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <algorithm>
using namespace std;
// Pair encoding a+5b, i^2=2. Field operations obtained by vector formulas.
int A[25][25],M[25][25],neg[25],I[25],chi[25],RR[25];
using V=vector<int>;
int minusF(int u,int v){return A[u][neg[v]];}
int val(const V &p,int x){int pwr=1,s=0;for(int y:p){s=A[s][M[pwr][y]];pwr=M[pwr][x];}return s;}
int power(int x,int n){int p=1;for(;n>0;n--)p=M[p][x];return p;}
V trim(V p){while(!p.empty()&&!p.back())p.pop_back();return p;}
V rem(V a,const V& b){
 while(a.size()>=b.size()){
  int d=a.size()-b.size(),c=M[a.back()][I[b.back()]];
  for(unsigned i=0;i<b.size();i++)a[d+i]=minusF(a[d+i],M[c][b[i]]);
  a=trim(a);
 }
 return a;
}
bool cop(V a,V b){for(;!b.empty();){V x=rem(a,b);a=b;b=x;}return a.size()==1;}
bool squarefree(const V& p){V d;for(unsigned i=1;i<p.size();i++)d.push_back(M[p[i]][i%5]);return cop(p,trim(d));}
int S(int a,int b){return a*b;}
using W=array<int,25>;
W evals(const V &p){W out{};for(int x=0;x<25;x++)out[x]=val(p,x);return out;}
int ar[6],node[6],bn;
int step_val[6][25][25];
int bank[7][25];
V card[6][25];
vector<int> rest,nodes;
int base_cost[25][25],hval[25],twist,cap,alpha;
V hh;
vector<pair<W,int>> highs;
struct Q {W v;V p;int u,N;};
vector<Q> qq;
long long visited=0,reached=0,won=0;
void process(){
 V p(7);p[6]=1;
 for(int j=0;j<6;j++){
   for(int k=0;k<6;k++) p[k]=A[p[k]][card[j][ar[j]][k]];
 }
 if(!cop(p,hh)||!squarefree(p))return;
 reached++;
 cout<<"R "<<alpha;for(int k=0;k<6;k++)cout<<' '<<p[k];cout<<'\n';
 W rv=evals(p); int rr=26+twist;
 for(int x=0;x<25;x++)rr+=twist*chi[hval[x]]*chi[rv[x]];
 assert(rr>=49);
 for(auto &q:qq){
  if(q.N+rr+52<137)continue;
  int n=RR[q.u]*RR[twist==1?1:5];
  for(int x=0;x<25;x++){
   if(hval[x]){
    n+=RR[M[hval[x]][M[q.u][q.v[x]]]]*RR[M[hval[x]][M[twist==1?1:5][rv[x]]]];
   } else {
    int qu=M[q.u][q.v[x]],ru=M[twist==1?1:5][rv[x]];
    assert(qu && ru); n+=RR[M[ru][I[qu]]];
   }
  }
  if(n>=85&&cop(q.p,p)){won++;cout<<"WITNESS "<<n<<'\n';}
 }
}
void rec(int idx,int used){
 if(idx==6){
  for(int x:rest){
   int v=A[bank[6][x]][power(x,6)]; used+=base_cost[x][v];
   if(used>cap)return;
  }
  process();return;
 }
 int x=node[idx];
 for(int v=0;v<25;v++){
  int d=base_cost[x][v];
  if(used+d>cap)continue;
  ar[idx]=v;
  for(int y:rest)bank[idx+1][y]=A[bank[idx][y]][step_val[idx][v][y]];
  rec(idx+1,used+d);
 }
}
int main(){
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){
  A[a][b]=(a%5+b%5)%5+5*((a/5+b/5)%5);
  M[a][b]=(a%5*(b%5)+2*(a/5)*(b/5))%5+5*((a%5*(b/5)+(a/5)*(b%5))%5);
 }
 for(int x=0;x<25;x++){RR[M[x][x]]++;for(int y=0;y<25;y++){if(!A[x][y])neg[x]=y;if(M[x][y]==1)I[x]=y;}}
 for(int x=0;x<25;x++)chi[x]=RR[x]-1;
 for(int aa:{1,5}){
  alpha=aa; hh={neg[aa],0,1};reached=won=0;qq.clear();
  for(int x=0;x<25;x++)hval[x]=val(hh,x);
  for(int a=0;a<25;a++)for(int b=0;b<25;b++){
   V p{a,b,1};
   if(!cop(p,hh)||!squarefree(p))continue;
   W q=evals(p);
   for(int u:{1,5}){
    int n=RR[u];for(int x=0;x<25;x++)n+=RR[M[u][M[hval[x]][q[x]]]];
    if(n>=33)qq.push_back({q,p,u,n});
   }
  }
  nodes.clear();rest.clear();
  for(int x=0;x<25;x++)if(hval[x]&&nodes.size()<6)nodes.push_back(x);else if(hval[x])rest.push_back(x);
  assert(nodes.size()==6);
  for(int i=0;i<6;i++)node[i]=nodes[i];
  for(int i=0;i<6;i++){
   V ell{1};int div=1;
   for(int j=0;j<6;j++)if(j!=i){
    div=M[div][minusF(node[i],node[j])]; V t(ell.size()+1);
    for(unsigned k=0;k<ell.size();k++){
     t[k]=A[t[k]][M[ell[k]][neg[node[j]]]];
     t[k+1]=A[t[k+1]][ell[k]];
    }
    ell=t;
   }
   for(int& y:ell)y=M[y][I[div]];
   for(int j=0;j<6;j++)assert(val(ell,node[j])==(i==j));
   for(int v=0;v<25;v++){
    V co=ell;int c=minusF(v,power(node[i],6));
    for(auto& y:co)y=M[y][c];
    card[i][v]=co;
    for(int x:rest)step_val[i][v][x]=val(co,x);
   }
  }
  for(int t:{1,-1}){ twist=t;
   cap=3-(aa==1?2:0)-(twist<0?2:0);
   if(cap<0)continue;
   for(int x=0;x<25;x++)for(int v=0;v<25;v++)base_cost[x][v]=1-twist*chi[hval[x]]*chi[v];
   rec(0,0);
  }
  cout<<"VERIFY "<<aa<<" R "<<reached<<" Q "<<qq.size()<<" witnesses "<<won<<'\n';
 }
}
