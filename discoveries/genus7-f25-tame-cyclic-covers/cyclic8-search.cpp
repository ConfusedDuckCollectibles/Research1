#include <bits/stdc++.h>
using namespace std;
#ifndef NS
#define NS 2
#endif
int A[25][25], M[25][25],cv[25], rr[25], tw[8];
using T=array<int,25>;
struct P {T v;int deg;};
P polynomial(const vector<int>&s) {
 P p{};p.deg=s.size()-1;
 for(int x=0;x<25;x++){
  int z=0;for(int i=(int)s.size()-1;i>=0;i--)z=A[M[z][cv[x]]][cv[s[i]]];
  p.v[x]=z;
 }
 return p;
}
array<T,4> powodd(P p){
 array<T,4> a;
 for(int x=0;x<25;x++){int g=M[p.v[x]][p.v[x]];a[0][x]=p.v[x];for(int j=1;j<4;j++)a[j][x]=M[a[j-1][x]][g];}
 return a;
}
int main(){
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){
  A[a][b]=(a%5+b%5)%5+5*((a/5+b/5)%5);
  M[a][b]=(a%5*(b%5)+NS*(a/5)*(b/5))%5+5*((a%5*(b/5)+(a/5)*(b%5))%5);
 }
 for(int a=0;a<25;a++){cv[a]=a%5+5*((a/5)*(NS==2?1:2)%5);int b=M[a][a];b=M[b][b];rr[M[b][b]]++;}
 int gen=0;
 for(int i=1;i<25;i++){int a=cv[i],z=a,n=1;while(z!=1){z=M[z][a];n++;}if(n==24){gen=a;break;}}
 assert(gen);tw[0]=1;for(int i=1;i<8;i++)tw[i]=M[gen][tw[i-1]];
 vector<P> irr[4];for(int j=2,n=625;j<=3;j++,n*=25)for(int c=0;c<n;c++){
  vector<int>s;int k=c;for(int i=0;i<j;i++){s.push_back(k%25);k/=25;}s.push_back(1);
  auto p=polynomial(s); if(find(p.v.begin(),p.v.end(),0)==p.v.end())irr[j].push_back(p);
 }
 assert(irr[2].size()==300&&irr[3].size()==5200);
 P x=polynomial({0,1}), xm1=polynomial({4,1});
 auto run=[&](string name,bool infinity,auto loop){
  long long cnt=0,branchset=0;int best=0;array<uint64_t,209> hist{};
  loop([&](vector<P> ps){
   branchset++;
   vector<array<T,4>> powers;for(auto& p:ps)powers.push_back(powodd(p));
   int length=ps.size();for(int y=0;y<(1<<(2*length));y++){
    int deg=0;for(int j=0;j<length;j++)deg+=ps[j].deg*(2*((y>>(2*j))&3)+1);
    if(!infinity&&deg%8!=0)continue;
    if(infinity&&deg%2==0)continue;
    int n[8],counts[25]{};
    for(int x=0;x<25;x++){
     int p=1;for(int j=0;j<length;j++)p=M[p][powers[j][(y>>(2*j))&3][x]];
     counts[p]++;
    }
    for(int t=0;t<8;t++){
     n[t]=(infinity?1:rr[tw[t]]);
     for(int p=0;p<25;p++)n[t]+=counts[p]*rr[M[tw[t]][p]];
     hist[n[t]]++;cnt++;best=max(best,n[t]);
    }
   }
  });
  cout<<name<<" "<<branchset<<" setups "<<cnt<<" twists "<<best<<" maximum\n";
  for(int i=0;i<=208;i++)if(hist[i])cout<<"H "<<i<<' '<<hist[i]<<'\n';
 };
 run("1,1,1,1",true,[&](auto fn){for(int l=2;l<25;l++) {
  int v=cv[l],neg=A[A[v][v]][A[v][v]];int kk=find(cv,cv+25,neg)-cv;fn({x,xm1,polynomial({kk,1})});}});
 run("1,1,2",true,[&](auto fn){for(auto& p:irr[2])fn({x,p});});
 run("1,3",true,[&](auto fn){for(auto& p:irr[3])fn({p});});
 run("2,2",false,[&](auto fn){auto&v=irr[2];for(size_t i=0;i<v.size();i++)for(size_t j=i+1;j<v.size();j++)fn({v[i],v[j]});});
 // A single degree-four branch place cannot have odd exponent and degree sum 0 mod 8.
}
