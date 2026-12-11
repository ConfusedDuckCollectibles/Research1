#include <bits/stdc++.h>
using namespace std;
#ifndef NS
#define NS 2
#endif
using P=vector<int>;
int A[25][25], M[25][25], N[25],I[25],cv[25],ch[25],four[25],sq[25],tw[4];
int Q(int a,int b){return A[a][N[b]];}
int mul0(int a,int b){return (a%5*(b%5)+NS*(a/5)*(b/5))%5+5*((a%5*(b/5)+(a/5)*(b%5))%5);}
int val(const P& p,int x){int t=0;for(auto it=p.rbegin();it!=p.rend();it++)t=A[M[t][x]][*it];return t;}
P trim(P a){while(a.size()&&!a.back())a.pop_back();return a;}
pair<P,P> divmod(P a,const P& b){P d(max(0,int(a.size())-int(b.size())+1));while(a.size()>=b.size()){int i=a.size()-b.size(),m=M[a.back()][I[b.back()]];d[i]=m;for(size_t j=0;j<b.size();j++)a[i+j]=Q(a[i+j],M[m][b[j]]);a=trim(a);}return {d,a};}
bool sf(const P& p){P q;for(size_t i=1;i<p.size();++i)q.push_back(M[p[i]][i%5]);P a=p,b=trim(q);while(b.size()){auto c=divmod(a,b).second;a=b;b=c;}return a.size()==1;}
struct E {P p; int degree;};
vector<E> primes;
int main(int argc,char**argv){
 int limit=(argc>1?atoi(argv[1]):80); assert(limit>72&&limit<=92);
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){A[a][b]=(a%5+b%5)%5+5*((a/5+b/5)%5);M[a][b]=mul0(a,b);}
 for(int a=0;a<25;a++){
  cv[a]=a%5+5*((a/5)*(NS==2?1:2)%5);
  for(int b=0;b<25;b++){if(!A[a][b])N[a]=b; if(M[a][b]==1)I[a]=b;}
  sq[M[a][a]]++;four[M[M[a][a]][M[a][a]]]++;
 }
 for(int a=0;a<25;a++)ch[a]=sq[a]-1;
 int generator=0;
 for(int i=1;i<25;i++){int a=cv[i],x=a,l=1;while(x!=1){x=M[x][a];l++;}if(l==24){generator=a;break;}}
 assert(generator);tw[0]=1;for(int t=1;t<4;t++)tw[t]=M[tw[t-1]][generator];
 for(int d=1,k=25;d<=3;d++,k*=25){
  for(int i=0;i<k;i++){
   int b=i;P p;for(int j=0;j<d;j++){p.push_back(cv[b%25]);b/=25;}p.push_back(1);
   bool ok=1;if(d>1)for(int a=0;a<25;a++)if(val(p,a)==0){ok=0;break;}
   if(ok)primes.push_back({p,d});
  }
 }
 assert(primes.size()==5525);
 uint64_t cnt=0,nf=0,checks=0;int best=0;array<uint64_t,105>hist{};
 // Center monic sextic via translation: the x^5 coefficient can be set to zero in characteristic 5.
 for(int i=0;i<9765625;i++){
  int n=i;P a,code;
  for(int j=0;j<5;j++){a.push_back(cv[n%25]);code.push_back(n%25);n/=25;}
  a.push_back(0);a.push_back(1);
  array<int,25>av{};int s=1,branch=0;
  for(int ix=0;ix<25;ix++){int x=cv[ix];av[ix]=val(a,x);s+=ch[av[ix]];branch+=av[ix]==0;}
  if(2*(26+abs(s))<limit)continue;
  cnt++;if(!sf(a))continue;nf++;
  vector<P>fac;P rem=a;
  for(const auto& pp:primes) {
   if(2*pp.degree>int(rem.size())-1)break;
   auto [q,r]=divmod(rem,pp.p);
   if(r.empty()){fac.push_back(pp.p);rem=q;}
  }
  if(rem.size()>1)fac.push_back(rem);
  assert(!fac.empty());
  int checkd=0;for(const auto& b:fac)checkd+=int(b.size())-1;assert(checkd==6);
  array<array<int,25>,6>support{};
  for(size_t j=0;j<fac.size();j++)for(int ix=0;ix<25;ix++){
   const int u=val(fac[j],cv[ix]); support[j][ix]=M[u][u];
  }
  for(int mask=0;mask<(1<<fac.size());mask++){
   int dd=6;
   for(size_t j=0;j<fac.size();j++)if((mask>>j)&1)dd+=2*(int(fac[j].size())-1);
   if(dd%4!=2)continue;
   for(int t=0;t<4;t++){
    if(2*(26+ch[tw[t]]*s)<limit)continue;
    checks++;
    int res=branch+sq[tw[t]], literal=branch+sq[tw[t]];
    for(int ix=0;ix<25;ix++)if(av[ix]){
     int u=M[tw[t]][av[ix]];
     for(size_t j=0;j<fac.size();j++)if((mask>>j)&1)u=M[u][support[j][ix]];
     res+=four[u];
     // Replay the finite lift count directly for every model counted near the top.
     if(argc>2){for(int y=0;y<25;y++)if(M[M[y][y]][M[y][y]]==u)literal++;}
    }
    if(argc>2)assert(res==literal);
    hist[res]++;
    if(res>=limit){if(res>best){cout<<"BEST "<<res<<" twist "<<t<<" mask "<<mask<<" coefficients";for(int c:code)cout<<' '<<c;cout<<" factors";for(auto&j:fac){cout<<" [";for(int z:j)cout<<find(cv,cv+25,z)-cv<<',';cout<<']';}cout<<'\n';}best=max(best,res);}
   }
  }
 }
 cout<<"THRESHOLD "<<limit<<" candidate raw "<<cnt<<" smooth "<<nf<<" exact checked "<<checks<<" best "<<best<<"\n";
 for(int j=limit;j<105;j++)if(hist[j])cout<<"HIST "<<j<<' '<<hist[j]<<'\n';
}
