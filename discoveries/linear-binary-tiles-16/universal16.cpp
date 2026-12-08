#include <bits/stdc++.h>
using namespace std;
int w(string const&s){int x=stoi(s,0,16);assert(!(x&8));return (x&7)|((x&65520)>>1);}
vector<int>M;int Q[16],trial=0;
bool good[32768];
bool dfs(int n,int lo){
 if(n==16)return true;
 if(++trial>4000000)return false;
 for(int z=lo+1;z<32768;z++){
   bool pass=true;for(int i=0;i<n;i++)if((Q[i]^z)<z||!good[Q[i]^z]){pass=false;break;}
   if(pass){for(int i=0;i<n;i++)Q[n+i]=Q[i]^z;if(dfs(n*2,z))return true;}
 }
 return false;
}
int main(){
 ifstream f("perfect15.direct");string l;int id=0,no=0;
 while(getline(f,l)){
   ++id;vector<int>C;vector<char>A(32768,false);
   istringstream s(l);for(string x;s>>x;){int y=w(x);A[y]=true;C.push_back(y);}
   assert(C.size()==2048);
   M.clear();for(int x:C){int z=x^C[0];bool yes=true;for(int y:C)if(!A[y^z]){yes=false;break;}if(yes)M.push_back(z);}
   int p[15]{};vector<int>B;
   for(int x:M){while(x){int i=31-__builtin_clz(x);if(!p[i]){p[i]=x;B.push_back(x);break;}x^=p[i];}}
   for(int x=0;x<32768;x++){
      bool g=__builtin_popcount(x)==8;
      if(g)for(int z:B)if(__builtin_parity(x&z)){g=false;break;}
      good[x]=g;
   }
   trial=0;Q[0]=0;
   if(dfs(1,0)){cout<<id<<" "<<B.size()<<" "<<trial;for(int z:Q)cout<<" "<<z;cout<<"\n";}
   else{++no;cerr<<"failure "<<id<<" "<<B.size()<<" "<<trial<<"\n";}
 }
 assert(id==5983);
 cerr<<"FINAL "<<id<<" negative "<<no<<"\n";
}
