#include <bits/stdc++.h>
using namespace std;
struct Field {
 int n,q,p;vector<int> phi,inv,psi;
 int mul(int a,int b)const{int r=0;while(b){if(b&1)r^=a;a<<=1;if(a&q)a^=p;b>>=1;}return r;}
 int power(int a,int k)const{int r=1;while(k){if(k&1)r=mul(r,a);a=mul(a,a);k>>=1;}return r;}
 Field(int n,int p):n(n),q(1<<n),p(p),phi(q),inv(q),psi(q){
  
  vector<int> factors;
  int f=q-1;
  for(int d=2;1LL*d*d<=f;d++)if(f%d==0){factors.push_back(d);while(f%d==0)f/=d;}
  if(f>1)factors.push_back(f);
  int g=2;
  for(;g<q;g++)if(power(g,q-1)==1&&all_of(factors.begin(),factors.end(),[&](int d){return power(g,(q-1)/d)!=1;}))break;
  assert(g<q);
  int t=1,z=1,h=power(g,q-4);
  for(int i=0;i<q-1;i++){
    assert(t>0&&z>0&&!phi[t]&&!inv[z]);phi[t]=z;inv[z]=t;
    t=mul(t,g);z=mul(z,h);
  }
  assert(t==1&&z==1);

  for(int i=0;i<q;i++){psi[i]=phi[inv[i]^1];}
  for(int i=0;i<q;i++)assert(psi[psi[i]]==i);
 }
};
vector<int> close2(const Field&F,int seed,vector<int> S[2]){
 // Alternative scheduling from the JavaScript queue: prioritize the side
 // with more unprocessed points, and alternate direction on ties.
 int B[2][31]{}, num[2]{1,1}, done[2]{0,0};
 auto add=[&](int side,int x){
   while(x){int j=31-__builtin_clz((unsigned)x);if(B[side][j]){x^=B[side][j];continue;}
     B[side][j]=x;
     int t=num[side];num[side]*=2;
     if(num[side]==F.q) return true;
     for(int i=0;i<t;i++)S[side][i+t]=S[side][i]^x;
     break;
   }
   return false;
 };
 S[0][0]=S[1][0]=0;
 add(0,1);add(1,1);add(0,seed);
 int side=1;
 while(done[0]<num[0]||done[1]<num[1]){
   if(done[side]==num[side])side^=1;
   int x=S[side][done[side]++];
   if(add(side^1,F.psi[x]))return {};
   // Drain available points on the same side before visiting the other.
 }
 assert(num[0]==num[1]);
 return vector<int>(S[0].begin(),S[0].begin()+num[0]);
}
vector<int> subspan(const vector<int>&X){
 int B[31]{};vector<int> S={0};
 for(int x:X){while(x){int j=31-__builtin_clz((unsigned)x);if(B[j]){x^=B[j];continue;}
  B[j]=x;int n=S.size();for(int i=0;i<n;i++)S.push_back(S[i]^x);break;}}
 return S;
}
int main(int ac,char**av){
 int n=atoi(av[1]),p=atoi(av[2]);Field F(n,p);
 vector<int> S[2]={vector<int>(F.q),vector<int>(F.q)};
 map<size_t,uint64_t> stats;
 set<vector<int>> todo,done,passing,proper;
 set<int> good;
 for(int a=2;a<F.q;a++){
  auto W=close2(F,a,S);stats[W.empty()?F.q:W.size()]++;
  if(W.empty())continue;
  good.insert(a);sort(W.begin(),W.end());todo.insert(W);
 }
 cout<<"first closures";for(auto [n,c]:stats)cout<<" "<<n<<":"<<c;cout<<endl;
 const auto init=todo.size();
 // Every stable W is the closure of a sequence of proper seeds. Building
 // joins by adding a seed and repeatedly spanning its image enumerates all.
 while(!todo.empty()){
  auto W=*todo.begin();todo.erase(todo.begin());if(!done.insert(W).second)continue;
  vector<int> X;for(int x:W)X.push_back(F.inv[x]);sort(X.begin(),X.end());bool OK=true;
  for(int x:X) {
   vector<int> Y;for(int y:X)Y.push_back(F.phi[x^y]);
   if(subspan(Y).size()!=W.size()){OK=false;break;}
  }
  if(OK)passing.insert(X);
  for(int a:good)if(!binary_search(W.begin(),W.end(),a)){
   vector<int> V=W;V.push_back(a);bool stop=false;
   while(true){V=subspan(V);if(any_of(V.begin(),V.end(),[&](int v){return v>1&&!good.count(v);})){stop=true;break;}
    vector<int> Z;for(int x:V)Z.push_back(F.psi[x]);Z=subspan(Z);
    if(Z.size()==V.size())break;
    V.clear();for(int z:Z)V.push_back(F.psi[z]);
   }
   if(!stop){sort(V.begin(),V.end());if(!done.count(V))todo.insert(V);}
  }
 }
 map<size_t,size_t> counts;
 for(const auto&X:passing){counts[X.size()]++;assert(subspan(X).size()==X.size());
   cout<<"PASS "<<X.size();for(int x:X)cout<<" "<<x;cout<<endl;
 }
 cout<<"END "<<n<<" "<<init<<" "<<done.size();for(auto [s,k]:counts)cout<<" "<<s<<":"<<k;cout<<endl;
}
