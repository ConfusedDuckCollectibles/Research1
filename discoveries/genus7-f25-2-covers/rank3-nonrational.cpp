#include <bits/stdc++.h>
using namespace std;
#ifndef NS
#define NS 2
#endif
using P=vector<int>;
using U=uint32_t;
int A[25][25],M[25][25],cv[25],neg[25],I[25];bool sq[25];U rm[25];
struct C{int R[3],L[7];uint8_t S[128];};
struct B{U bad;int literal;};
vector<B> pp[5];
int parity(int i){return __builtin_parity(i);}
vector<C> codes(const vector<int>&deg){
 int m=deg.size(); vector<C>out;
 for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)for(int c=b+1;c<m;c++){
  int p[]={a,b,c}; vector<pair<int,int>>F;
  for(int r=0;r<3;r++)for(int k=p[r]+1;k<m;k++)if(k!=a&&k!=b&&k!=c)F.emplace_back(r,k);
  for(int x=0;x<(1<<F.size());x++){
   C z{};for(int r=0;r<3;r++)z.R[r]=1<<p[r];
   for(size_t i=0;i<F.size();i++)if((x>>i)&1){auto [r,k]=F[i];z.R[r]|=1<<k;}
   int odd=0;for(int k=0;k<m;k++)if(deg[k]&1)odd|=1<<k;
   for(int r=0;r<3;r++)z.R[r]|=parity(z.R[r]&odd)<<m;
   for(int j=0;j<=m;j++)for(int r=0;r<3;r++)z.L[j]|=((z.R[r]>>j)&1)<<r;
   if(find(z.L,z.L+m+1,0)!=z.L+m+1)continue;
   for(int j=0;j<(1<<m);j++)for(int r=0;r<3;r++)z.S[j]|=parity(z.R[r]&j)<<r;
   out.push_back(z);
  }
 }
 return out;
}
int ev(const P& p,int x){int a=0;for(auto i=p.rbegin();i!=p.rend();i++)a=A[M[a][x]][*i];return a;}
bool divq(P p,const P& q){
 for(int j=int(p.size())-1;j>=2;j--){int k=p[j];for(int i=0;i<2;i++)p[j-2+i]=A[p[j-2+i]][neg[M[k][q[i]]]];}
 return !p[0]&&!p[1];
}
void init_p(){
 vector<P> quads;
 for(int d:{2,3,4}){
  int total=1;for(int i=0;i<d;i++)total*=25;
  for(int c=0;c<total;c++){
   int t=c;P p;for(int i=0;i<d;i++){p.push_back(cv[t%25]);t/=25;}p.push_back(1); U bad=0;bool ok=1;
   for(int idx=0;idx<25;idx++){int v=ev(p,cv[idx]);if(!v){ok=0;break;}if(!sq[v])bad|=1u<<idx;}
   if(!ok)continue;
   if(d==2)quads.push_back(p);
   if(d==4){for(auto &q:quads)if(divq(p,q)){ok=0;break;}}
   if(ok)pp[d].push_back({bad,c});
  }
 }
 assert(pp[2].size()==300&&pp[3].size()==5200&&pp[4].size()==97500);
}
void run(int r,vector<int>extra){
 vector<int>d(r-1,1);d.insert(d.end(),extra.begin(),extra.end()); vector<C> Cc=codes(d);
 vector<int>roots={0};if(r>=3)roots.push_back(1);vector<B>Bc;
 vector<uint64_t>hist(105); int best=0;uint64_t cnt=0,nw=0;
 auto one=[&]{
  cnt++;int bm[8]{}, f[25]{}, nf=0;
  for(int i=0;i<25;i++){
   int mask=0, id=-1;
   for(int j=0;j<r-1;j++){int rt=roots[j];mask|=((rm[rt]>>i)&1)<<j;if(i==rt)id=j;}
   for(size_t j=0;j<Bc.size();j++)mask|=((Bc[j].bad>>i)&1)<<(r-1+j);
   if(id>=0)bm[id]=mask;else f[nf++]=mask;
  }
  assert(nf==26-r);
  for(auto&c:Cc){
   int h[8]{};
   for(int i=0;i<nf;i++)h[c.S[f[i]]]+=8;
   for(int j=0;j<r-1;j++){int z=c.S[bm[j]];h[z]+=4;h[z^c.L[j]]+=4;}
   h[0]+=4;h[c.L[d.size()]]+=4;
   for(int t=0;t<8;t++){
    int n=h[t];assert(n>=0&&n<=104);hist[n]++;
    if(n>=85||n>best){
     if(n>=85)nw++;best=max(best,n);
     cout<<"BEST_OR_NEW "<<r<<' '<<n<<' '<<c.R[0]<<' '<<c.R[1]<<' '<<c.R[2]<<' '<<t<<" R";
     for(int a:roots)cout<<' '<<a;
     cout<<" C";for(size_t i=0;i<Bc.size();i++)cout<<' '<<extra[i]<<','<<Bc[i].literal;cout<<'\n';
    }
   }
  }
 };
 function<void(size_t,int)> poly=[&](size_t s,int last){
  if(s==extra.size()){one();return;}
  int start=s&&extra[s]==extra[s-1]?last+1:0;
  for(int i=start;i<int(pp[extra[s]].size());i++){Bc.push_back(pp[extra[s]][i]);poly(s+1,i);Bc.pop_back();}
 };
 function<void(int)> rad=[&](int a){
  if(roots.size()==size_t(r-1)){poly(0,0);return;}
  for(int i=a;i<25;i++){roots.push_back(i);rad(i+1);roots.pop_back();}
 };
 rad(2);cout<<"PATTERN "<<r;for(auto d:extra)cout<<','<<d;cout<<" setups "<<cnt<<" codes "<<Cc.size()<<" max "<<best<<" >=85 "<<nw<<'\n';
 for(int x=0;x<=104;x++)if(hist[x])cout<<"H "<<r<<' '<<x<<' '<<hist[x]<<'\n';
}
int main(){
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){
  A[a][b]=(a%5+b%5)%5+5*((a/5+b/5)%5);
  M[a][b]=(a%5*(b%5)+NS*(a/5)*(b/5))%5+5*((a%5*(b/5)+(a/5)*(b%5))%5);
 }
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){if(A[a][b]==0)neg[a]=b;if(M[a][b]==1)I[a]=b;}
 for(int i=0;i<25;i++)cv[i]=i%5+5*((i/5)*(NS==2?1:2)%5);
 for(int j=1;j<25;j++)sq[M[j][j]]=1;
 for(int a=0;a<25;a++)for(int x=0;x<25;x++)if(x!=a&&!sq[A[cv[x]][neg[cv[a]]]])rm[a]|=1u<<x;
 init_p();
 run(5,{2});run(4,{3});run(3,{2,2});run(3,{4});run(2,{2,3});
}
