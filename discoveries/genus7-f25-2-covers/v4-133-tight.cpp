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
struct C {P p,code;int t,N;U pos,nz;};
vector<array<uint8_t,25>> L(15625),H(15625);
P coeffs(int a,int b){P p;for(int j:{a,b})for(int k=0;k<3;k++){p.push_back(j%25);j/=25;}return p;}
pair<U,U> masks(const P &p){
 U plus=0,nz=0;
 for(int i=0;i<25;i++){int c=chi[ev(p,cv[i])];if(c)nz|=1u<<i;if(c==1)plus|=1u<<i;}
 return {plus,nz};
}
int Sprod(U ap,U an,U bp,U bn){
 U b=an&bn;return 1+__builtin_popcount(b)-2*__builtin_popcount((ap^bp)&b);
}
int main(){
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){addv[a][b]=raw(a,b);mulv[a][b]=mul0(a,b);}
 for(int i=0;i<25;i++)for(int j=0;j<25;j++){if(!addv[i][j])negv[i]=j;if(mulv[i][j]==1)inv[i]=j;}
 for(int i=1;i<25;i++)chi[i]=-1;
 for(int i=1;i<25;i++)chi[mulv[i][i]]=1;
 for(int i=0;i<25;i++)cv[i]=i%5+5*((i/5)*(NS==2?1:2)%5);
 for(int j=0;j<15625;j++){
  P a=coeffs(j,0); a.resize(3);
  for(int &v:a)v=cv[v];
  P b{0,0,0,a[0],a[1],a[2],1};
  for(int i=0;i<25;i++){
   int ix=(NS==2?i:24-i),x=cv[ix];
   L[j][i]=ev(a,x);H[j][i]=ev(b,x);
  }
 }
 for(int alpha:{1,5}){
  P h{negv[cv[alpha]],0,1};assert(chi[cv[alpha]]==(alpha==1?1:-1));
  auto [hp,hn]=masks(h);
  vector<C> Q;
  for(int a=0;a<625;a++){
   P p{cv[a%25],cv[a/25],1};if(!sf(p)||!cop(p,h))continue;
   auto [pp,pn]=masks(p);
   int S=Sprod(hp,hn,pp,pn);
   // 85+ implies elliptic count >= 85+52-52-52 = 33.
   for(int t:{1,-1})if(26+t*S>=33)Q.push_back({p,{a%25,a/25},t,26+t*S,pp,pn});
  }
  uint64_t nR=0,nr_sf=0,nq=0,won=0;int best=0;
  for(int j=0;j<15625;j++){
   uint8_t cost[25][25];
   for(int i=0;i<25;i++){
    int ix=(NS==2?i:24-i),hc=chi[ev(h,cv[ix])];
    for(int t=0;t<25;t++)cost[i][t]=1-hc*chi[addv[H[j][i]][t]];
   }
   for(int a=0;a<15625;a++){
    int d=0,i=0;
    while(i<25){
     d+=cost[i][L[a][i]];i++;
     // Sign +: S=26-d and d<=3. Sign -: S=26-d, d>=49.
     if(d>3 && d+2*(25-i)<49)break;
    }
    if(i<25 || (d>3 && d<49))continue;
    ++nR;
    auto code=coeffs(a,j);P p=code;for(int& x:p)x=cv[x];p.push_back(1);
    if(!cop(p,h)||!sf(p))continue;
    ++nr_sf;
    cout<<"R "<<alpha;for(int z:code)cout<<" "<<z;cout<<"\n";
    auto [pp,pn]=masks(p);
    int s=Sprod(hp,hn,pp,pn); assert(s==26-d);
    int t=(s>=0?1:-1),N=26+t*s;
    for(const C& q:Q){
     if(N+q.N+52<137)continue;
     int third=26+t*q.t*Sprod(pp,pn,q.pos,q.nz);
     if(N+q.N+third<137 || !cop(p,q.p))continue;
     ++won;
     cout<<"WITNESS "<<alpha<<' '<<N+q.N+third-52<<' '<<q.N<<' '<<N<<' '<<third<<' '<<q.t<<' '<<t;
     for(int z:q.code)cout<<' '<<z;for(int z:code)cout<<' '<<z;cout<<'\n';
    }
    ++nq;best=max(best,N);
   }
  }
  cout<<"ALPHA "<<alpha<<" Q "<<Q.size()<<" Rhi "<<nR<<" valid "<<nr_sf<<" searched "<<nq<<" max "<<best<<" witnesses "<<won<<'\n';
 }
}
