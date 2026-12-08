#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using M=array<U,16>;
M adj[1024];
int target,cap,nodes;
vector<int> sol;
int pop(M const&a){int r=0;for(U x:a)r+=__builtin_popcountll(x);return r;}
int first(M const&a){for(int i=0;i<16;i++)if(a[i])return i*64+__builtin_ctzll(a[i]);return -1;}
void rm(M& a,int i){a[i>>6]&=~(1ULL<<(i&63));}
void setp(M& a,int i){a[i>>6]|=1ULL<<(i&63);}
M andm(M a,M const&b){for(int j=0;j<16;j++)a[j]&=b[j];return a;}
bool dfs(M P){
    if(sol.size()==target)return true;
    if(++nodes>cap)throw 1;
    if(pop(P)+sol.size()<target)return false;
    int vert[1024],col[1024],m=0,c=0;
    M rem=P;
    while(first(rem)>=0){
      ++c; M A=rem;
      for(int v;(v=first(A))>=0;){vert[m]=v;col[m++]=c;
        rm(rem,v);rm(A,v);for(int k=0;k<16;k++)A[k]&=~adj[v][k];}
    }
    while(m){--m;if(sol.size()+col[m]<target)return false;
        int v=vert[m];sol.push_back(v);if(dfs(andm(P,adj[v])))return true;
        sol.pop_back();rm(P,v);
    }return false;
}
int solve(vector<int>const&Z,int n,int N,int K){
  target=K;cap=N;nodes=0;
  for(int x=0;x<n;x++){adj[x]={};for(int y:Z)setp(adj[x],x^y);}
  sol={0};try{return dfs(adj[0])?1:0;}catch(int){return -1;}
}
int main(int argc,char**argv){
  int broad=stoi(argv[1]);ifstream f(argv[2]);int test=0;
  for(int id;f>>id;){
    vector<int>A(32),B(32);for(int&i:A)f>>i;for(int&i:B)f>>i;
    int W[1024]{};for(int i:A)W[i]=1;for(int i:B)W[512+i]=1;
    for(int h=1;h<1024;h*=2)for(int i=0;i<1024;i+=2*h)for(int j=i;j<i+h;j++){int a=W[j],b=W[j+h];W[j]=a+b;W[j+h]=a-b;}
    vector<int> any,both,Z;
    for(int i=1;i<512;i++){if(!W[i]||!W[512+i])any.push_back(i);if(!W[i]&&!W[512+i])both.push_back(i);}
    for(int i=1;i<1024;i++)if(!W[i])Z.push_back(i);
    int n=++test;
    int rb=solve(both,512,20000,32);int nb=nodes;
    if(rb==1){for(int x:sol)for(int y:sol)if(x!=y)assert(!W[x^y]&&!W[(x^y)|512]);
      cout<<n<<" "<<id<<" PRODUCT "<<nb;for(int x:sol)cout<<" "<<x;cout<<endl;continue;}
    int ra=solve(any,512,20000,33);int na=nodes;
    cout<<n<<" "<<id<<" FIBER "<<rb<<" "<<nb<<" "<<ra<<" "<<na<<" ";
    if(ra==0&&rb==0){cout<<"DISPROOF_BY_BOUND"<<endl;continue;}
    int r=solve(Z,1024,broad,64);cout<<r<<" "<<nodes;
    if(r==1){for(int x:sol)for(int y:sol)if(x!=y)assert(!W[x^y]);for(int x:sol)cout<<" "<<x;}
    cout<<endl;
  }
}
