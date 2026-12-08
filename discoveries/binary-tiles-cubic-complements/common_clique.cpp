#include <bits/stdc++.h>
using namespace std;
using BS=bitset<1024>;
array<BS,1024> N;
vector<int> W, record;
int best=0, stop=32, mode=0;
uint64_t nodes=0, leaves=0;
bool done=false;
int first(BS const& b){return b._Find_first();}
int last(BS const& b){for(int i=1023;i>=0;i--)if(b[i])return i;return 1024;}
void search(BS P) {
 ++nodes;
 if(done||W.size()+P.count()<=size_t(best))return;
 vector<int> o,k;
 for(int col=1;P.any();col++){
   BS U=P;
   while(U.any()){
    int v=mode?last(U):first(U); U.reset(v); P.reset(v);
    U&=~N[v]; o.push_back(v);k.push_back(col);
   }
 }
 for(int v:o)P.set(v);
 for(int i=(int)o.size()-1;i>=0;i--){
  if(W.size()+k[i]<=size_t(best))return;
  int v=o[i];W.push_back(v);BS Q=P&N[v];
  if(Q.any())search(Q);
  else {
    ++leaves;
    if((int)W.size()>best){
      record=W;best=W.size();
      cout<<"BEST "<<best<<" "<<nodes;
      for(int i:W)cout<<" "<<i;cout<<endl;
      if(best>=stop)done=true;
    }
  }
  W.pop_back(); P.reset(v); if(done)return;
 }
}
int main(int ac,char**av) {
 if(ac>1)mode=atoi(av[1]);
 vector<int>A(32),B(32);for(int&i:A)assert(cin>>i);for(int&i:B)assert(cin>>i);
 BS good;good.set();
 for(auto const&S:{A,B})for(int x:S)for(int y:S)good.reset(x^y);
 vector<int> V{0};for(int i=1;i<1024;i++)if(good[i])V.push_back(i);
 for(int x:V)for(int y:V)if(good[x^y])N[x].set(y);
 cout<<"GRAPH "<<V.size()<<endl;
 W={0};search(N[0]);
 cout<<"END "<<best<<" "<<nodes<<" "<<leaves<<" "<<done<<endl;
}
