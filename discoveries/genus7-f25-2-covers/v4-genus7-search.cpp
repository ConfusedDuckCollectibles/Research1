#include <bits/stdc++.h>
using namespace std;
#ifndef NS
#define NS 2
#endif
using U=uint32_t;
using P=vector<int>;
int addv[25][25],mulv[25][25],inv[25],negv[25],cv[25],chi[25];
int raw(int a,int b){return (a%5+b%5)%5+5*((a/5+b/5)%5);}
int mul0(int a,int b){return (a%5*(b%5)+NS*(a/5)*(b/5))%5+5*((a%5*(b/5)+(a/5)*(b%5))%5);}
int ev(const P&p,int x){int s=0;for(auto i=p.rbegin();i!=p.rend();++i)s=addv[mulv[s][x]][*i];return s;}
P trim(P a){while(a.size()&&a.back()==0)a.pop_back();return a;}
P rem(P a,P b){assert(b.size());while(a.size()>=b.size()){int d=int(a.size()-b.size()),s=mulv[a.back()][inv[b.back()]];for(size_t j=0;j<b.size();++j)a[d+j]=addv[a[d+j]][negv[mulv[s][b[j]]]];a=trim(a);}return a;}
bool cop(P a,P b){while(b.size()){auto r=rem(a,b);a=b;b=r;}return a.size()==1;}
bool sf(const P &p){P d;for(size_t i=1;i<p.size();++i)d.push_back(mulv[p[i]][i%5]);return cop(p,trim(d));}
struct C{P literals,q;int twistsign,N;U pos,nz;};
int main(){
 for(int a=0;a<25;++a)for(int b=0;b<25;++b){addv[a][b]=raw(a,b);mulv[a][b]=mul0(a,b);}
 for(int i=0;i<25;i++)for(int j=0;j<25;j++){if(!addv[i][j])negv[i]=j;if(mulv[i][j]==1)inv[i]=j;}
 for(int i=1;i<25;i++)chi[i]=-1;for(int i=1;i<25;i++)chi[mulv[i][i]]=1;
 for(int i=0;i<25;i++)cv[i]=i%5+5*((i/5)*(NS==2?1:2)%5);
 int full=0,above=0;
 for(int alpha:{1,5}){
  assert(chi[cv[alpha]]==(alpha==1?1:-1));
  P h{negv[cv[alpha]],0,1};
  vector<C> V;
  for(int j=0;j<390625;j++){
   int a=j;P p,raw;for(int k=0;k<4;k++){raw.push_back(a%25);p.push_back(cv[a%25]);a/=25;}
   p.push_back(1);
   int s=1;U plus=0,nz=0;
   for(int ix=0;ix<25;ix++){
    int x=cv[ix],c=chi[ev(p,x)];
    if(c){nz|=1u<<ix;if(c>0)plus|=1u<<ix;}
    s+=c*chi[ev(h,x)];
   }
   if(abs(s)<8||!sf(p)||!cop(p,h))continue; // For joint N>=84, N_f>=34 by genus bounds.
   for(int t:{1,-1})if(t*s>=8)V.push_back({raw,p,t,26+t*s,plus,nz});
  }
  ranges::sort(V,[](auto&x,auto&y){return pair{-x.N,x.literals}<pair{-y.N,y.literals};});
  uint64_t pairs=0,good=0,nmore=0;
  for(size_t i=0;i<V.size();++i)for(size_t j=i+1;j<V.size();++j){
   const auto &a=V[i],&b=V[j];if(a.N+b.N<80)break;
   ++pairs;U both=a.nz&b.nz;
   int S=1+__builtin_popcount(both)-2*__builtin_popcount((a.pos^b.pos)&both);
   int count=a.N+b.N+26+a.twistsign*b.twistsign*S-52;
   if(count<84||!cop(a.q,b.q))continue;
   ++good;
   if(count>=85){
    ++nmore;
    cout<<"WITNESS "<<alpha<<' '<<count<<' '<<a.N<<' '<<b.N<<' '<<a.twistsign<<' '<<b.twistsign;
    for(int z:a.literals)cout<<' '<<z;for(int z:b.literals)cout<<' '<<z;cout<<'\n';
   }
  }
  cout<<"ALPHA "<<alpha<<" candidates "<<V.size()<<" pairs "<<pairs<<" at_least_84 "<<good<<" at_least_85 "<<nmore<<'\n';
  full+=good;above+=nmore;
 }
 assert(full>0);cout<<"TOTAL "<<full<<" at_least_85 "<<above<<'\n';
}
