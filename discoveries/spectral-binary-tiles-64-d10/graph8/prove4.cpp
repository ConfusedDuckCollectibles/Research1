#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
using M=array<U,4>;
bool none(M a){return (a[0]|a[1]|a[2]|a[3])==0;}
M band(M a,M b){return {a[0]&b[0],a[1]&b[1],a[2]&b[2],a[3]&b[3]};}
bool subset(M a,M b){return ((a[0]&~b[0])|(a[1]&~b[1])|(a[2]&~b[2])|(a[3]&~b[3]))==0;}
void setbit(M& a,int k){a[k/64]|=U(1)<<(k%64);}
void clearbit(M& a,int k){a[k/64]&=~(U(1)<<(k%64));}
int first(M a){for(int i=0;i<4;i++)if(a[i])return 64*i+__builtin_ctzll(a[i]);return -1;}
int pop(M a){return __builtin_popcountll(a[0])+__builtin_popcountll(a[1])+__builtin_popcountll(a[2])+__builtin_popcountll(a[3]);}
M parse(string const& s){M a={};for(int i=0;i<4;i++)a[i]=stoull(s.substr((3-i)*16,16),nullptr,16);return a;}
vector<M> load(string file){vector<M> a;ifstream f(file);for(string s;f>>s;)a.push_back(parse(s));return a;}
M graph[256];
vector<int> sol;
U nodes;
bool dfs(M P){
  if(sol.size()==16)return true;
  if(++nodes>1000000)throw runtime_error("cutoff");
  if(pop(P)+sol.size()<16)return false;
  int col[256],vert[256],t=0,k=0;
  M p=P;
  while(!none(p)){M n=p;++k;for(int v;(v=first(n))>=0;){
    col[t]=k;vert[t++]=v;clearbit(p,v);clearbit(n,v);
    for(int h=0;h<4;h++)n[h]&=~graph[v][h];}}
  while(t){--t;if(col[t]+sol.size()<16)return false;
    int v=vert[t];sol.push_back(v);if(dfs(band(P,graph[v])))return true;
    sol.pop_back();clearbit(P,v);}
  return false;
}
bool solve(M P){
  for(auto& x:graph)x={};
  M m=P;for(int u;(u=first(m))>=0;){clearbit(m,u);
    for(int i=0;i<256;i++)setbit(graph[i],i^u);}
  nodes=0;sol={0};return dfs(P);
}
int main(int argc,char**argv){
  auto A=load("masks-2-reps.txt");auto B=load("masks-2.txt");
  stable_sort(B.begin(),B.end(),[](M a,M b){return pop(a)<pop(b);});
  stable_sort(A.begin(),A.end(),[](M a,M b){return pop(a)<pop(b);});
  int lo=argc>1?stoi(argv[1]):0,hi=argc>2?min(int(A.size()),stoi(argv[2])):int(A.size());
  for(int i=lo;i<hi;i++){
    vector<int> uncovered(B.size());iota(uncovered.begin(),uncovered.end(),0);
    int w=0;
    for(;!uncovered.empty();w++){
      int j=uncovered[0];
      M P=band(A[i],B[j]);
      bool ok=solve(P);
      if(!ok){cerr<<"UNSAT "<<i<<" "<<j<<" "<<nodes<<"\n";return 1;}
      M diff={};for(int x:sol)for(int y:sol)if(x!=y)setbit(diff,x^y);
      assert(subset(diff,P));
      cout<<i<<" "<<j;for(int x:sol)cout<<" "<<x;cout<<"\n";
      uncovered.erase(remove_if(uncovered.begin(),uncovered.end(),[&](int b){return subset(diff,B[b]);}),uncovered.end());
    }
    if(i%25==0)cerr<<"verified "<<i<<" witnesses "<<w<<"\n";
  }
  cerr<<"ALL PAIR MASK CANDIDATES VERIFIED "<<lo<<" "<<hi<<"\n";
}
