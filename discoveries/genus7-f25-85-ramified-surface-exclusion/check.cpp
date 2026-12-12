#define VERIFY_AS_LIB
#include "genus7-f25-87-exclusion/verify.cpp"
#undef main
M invx(M A,int p) {
 M B=eye();
 for(int j=0;j<n;j++){
  int h=j;while(h<n&&gcd(mod(A[h][j],p),p)!=1)h++;assert(h<n);swap(A[h],A[j]);swap(B[h],B[j]);
  int q=1;while(mod(q*A[j][j],p)!=1)q++;
  for(int i=0;i<n;i++){A[j][i]=mod(q*A[j][i],p);B[j][i]=mod(q*B[j][i],p);}
  for(int k=0;k<n;k++)if(k!=j){int a=A[k][j];for(int i=0;i<n;i++){A[k][i]=mod(A[k][i]-a*A[j][i],p);B[k][i]=mod(B[k][i]-a*B[j][i],p);}}
 }
 assert(A==eye());return B;
}
int sum25(int x,int y){return (x%5+y%5)%5+5*((x/5+y/5)%5);}
int mul25(int x,int y){int a=x%5,b=x/5,c=y%5,d=y/5;return mod(a*c-b*d,5)+5*mod(a*d+b*c-b*d,5);}
M trans5(const Rep&P) {
 M nw=eye();for(int i=0;i<n;i++)for(int j=0;j<n;j++)nw[i][j]=-nw[i][j]-P.R[1][i][j];
 M j=mul(P.R[2],nw);
 auto jsq=mul(j,j);
 for(int i=0;i<n;i++)for(int h=0;h<n;h++)assert(jsq[i][h]==-5*(i==h));
 vector<V> basis;
 for(auto z:tr(j)){
  auto w=basis;w.push_back(modv(z,5));if(mrank(w,5)>(int)basis.size())basis.swap(w);
 }
 assert(basis.size()==8);
 for(auto v:basis){auto s=basis;s.push_back(modv(mul(P.R[1],v),5));assert(mrank(s,5)==8);}
 for(auto z:eye()){
  auto w=basis;w.push_back(z);w.push_back(modv(mul(P.R[1],z),5));
  if(mrank(w,5)>(int)basis.size()){assert(mrank(w,5)==(int)w.size());basis.swap(w);}
 }
 assert(basis.size()==16);
 M T{};for(int i=0;i<n;i++)for(int h=0;h<n;h++)T[i][h]=basis[h][i];
 return invx(T,5);
}
bool obstruct(const SV&a,const SV&b){
 int i=a.s/2,j=b.s/2,g=gcd(i,j);
 int q=qnorm(a,b);
 if(q>=i*j || q<i*j-5)return false;
 for(int e=2;e<=g;e++)if(e!=i&&e!=j&&g%e==0 && q%(e*e)==0){
  bool div=true;for(int j=0;j<4;j++)if(dot(a.gx,b.R[j])%e){div=false;break;}
  if(div)return false;
 }
 return true;
}
#include <tuple>
int main(int argc,char**argv){
 const int b=argc>1?atoi(argv[1]):7; const bool alt=argc>2;
 const int I5[4][4]={{4,3,1,-2},{3,6,2,-4},{1,2,2,-3},{-2,-4,-3,6}};
 map<array<int,4>,int> C; ifstream of("orb9.txt"); int r,a1,a2,a3,a4;
 while(of>>r>>a1>>a2>>a3>>a4) C[{a1,a2,a3,a4}]=r;
 ifstream f("principal.txt");int k;f>>k;assert(k==8);
 for(int h=0;h<k;++h){
  auto P=load(f);
  if(alt)for(int j=0;j<n/2;j++)swapcol(P,j,n-1-j);
  auto T=trans5(P);
  auto all=exact_vectors(P,2*b);
  vector<SV> v;
  for(auto &a:all){
   V w=a.R[1],t{};for(int i=0;i<n;i++)t[i]=-a.x[i]-w[i];
   bool keep=true;
   for(auto z:{a.x,w,t}){if(z<a.x)keep=false;for(auto&y:z)y=-y;if(z<a.x)keep=false;}
   if(keep)v.push_back(a);
  }
  vector<array<int,4>> W;for(auto&a:v){auto x=modv(mul(T,a.x),5);W.push_back({x[8]+5*x[9],x[10]+5*x[11],x[12]+5*x[13],x[14]+5*x[15]});}
  // Gram on the four residue generators. Do not identify a degenerate hyperplane
  // with a nondegenerate one: their 5-primary kernels differ.
  auto Ti=invx(T,5);
  array<V,4> basis{};
  for(int a=0;a<4;a++)for(int j=0;j<n;j++)basis[a][j]=Ti[j][8+2*a];
  auto cb25=[](int a){return mod(a%5-a/5,5)+5*mod(-(a/5),5);};
  auto n25=[](int a){return mod(-(a%5),5)+5*mod(-(a/5),5);};
  array<array<int,4>,4> gram{};
  for(int a=0;a<4;a++)for(int b=0;b<4;b++){
   auto r=mul(P.G,basis[a]);int t0=mod(dot(r,basis[b]),5),t1=mod(dot(r,mul(P.R[1],basis[b])),5);
   int x=2*mod(t0-t1,5)%5,y=mod(-t1-x,5);
   gram[a][b]=x+5*y;
  }
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)assert(gram[a][b]==cb25(gram[b][a]));
  auto nonsing=[&](array<int,4> q){
   int p=find(q.begin(),q.end(),1)-q.begin();assert(p<4);
   array<array<int,4>,3> H{};
   for(int a=0,b=0;a<4;a++)if(a!=p){H[b][a]=1;H[b++][p]=n25(q[a]);}
   int g[3][3]{};
   for(int a=0;a<3;a++)for(int b=0;b<3;b++)for(int i=0;i<4;i++)for(int j=0;j<4;j++)
    g[a][b]=sum25(g[a][b],mul25(cb25(H[a][i]),mul25(gram[i][j],H[b][j])));
   for(int a=0;a<3;a++){
    int k=a;while(k<3&&!g[k][a])k++;if(k==3)return false;
    for(int t=a;t<3;t++)swap(g[a][t],g[k][t]);
    int z=1;while(mul25(z,g[a][a])!=1)z++;
    for(int b=a+1;b<3;b++){int x=mul25(z,g[b][a]);for(int t=a;t<3;t++)g[b][t]=sum25(g[b][t],n25(mul25(x,g[a][t])));}
   }
   return true;
  };
  using Key=tuple<int,int,int,int>;
  vector<vector<pair<int,Key>>> g(v.size());int ns=0;while(ns<(int)v.size()&&v[ns].s<=4)ns++;
  for(int i=ns;i<(int)v.size();i++)for(int j=ns;j<i;j++){
   int a=v[j].s/2,b=v[i].s/2,n=qnorm(v[i],v[j]),det=a*b-n;
   if(det<=0||det>7)continue;
   bool bir=true;
   for(int e=2;e<=gcd(a,b);e++)if(e<a&&e<b&&a%e==0&&b%e==0&&n%(e*e)==0){
    bool div=true;for(int t=0;t<4;t++)div&=dot(v[j].gx,v[i].R[t])%e==0;
    if(div)bir=false;
   }
   if(bir){
    if(det==7&&a==4&&b==4){
      array<int,4> tr{},cv{};for(int t=0;t<4;t++)tr[t]=dot(v[j].gx,v[i].R[t]);
      for(int a=0;a<4;a++){for(int t=0;t<4;t++)cv[a]+=I5[a][t]*tr[t];assert(cv[a]%5==0);cv[a]/=5;}
      auto cb=cv; cb[0]-=cv[1];for(int t=1;t<4;t++)cb[t]=-cv[t];
      n=100+min(C.at(cv),C.at(cb));
    }
    g[i].push_back({j,{det,a,b,n}});
   }
  }
  int z[3]={};map<tuple<int,bool,vector<Key>>,int> hist;map<pair<int,Key>,int> tally;
  vector<char> live(v.size());
  auto neg=[](int x){return mod(-x%5,5)+5*mod(-(x/5),5);};
  int total=0;
  for(int id=1;id<390625;id++){
   array<int,4>q{};int r=id,lead=0;
   for(auto&x:q){x=r%25;r/=25;if(!lead&&x)lead=x;}
   if(lead!=1)continue;
   ++total;
   array<int,625> lhs,rhs;
   for(int i=0;i<25;i++)for(int j=0;j<25;j++){
    lhs[25*i+j]=sum25(mul25(q[0],i),mul25(q[1],j));
    rhs[25*i+j]=neg(sum25(mul25(q[2],i),mul25(q[3],j)));
   }
   auto L=[&](int i){return lhs[25*W[i][0]+W[i][1]]==rhs[25*W[i][2]+W[i][3]];};
   bool bad=false;for(int i=0;i<ns;i++)if(L(i)){bad=true;break;}
   if(bad){z[0]++;continue;}
   int m=0;set<Key> typ;
   for(int i=ns;i<(int)v.size();i++)if((live[i]=L(i))){
    if(!m)m=v[i].s/2;
    for(auto [j,key]:g[i])if(live[j]){
     if(get<0>(key)<=5){bad=true;break;}typ.insert(key);
    }
    if(bad)break;
   }
   if(bad){z[1]++;continue;}
   z[2]++;
   hist[{m,nonsing(q),{typ.begin(),typ.end()}}]++;
   for(auto key:typ)tally[{m,key}]++;
  }
  assert(total==16276&&total==z[0]+z[1]+z[2]);
  cout<<"class "<<h<<" split "<<z[0]<<" "<<z[1]<<" "<<z[2]<<" vectors "<<v.size()<<endl;
  for(auto [key,count]:hist){
   cout<<"  "<<get<0>(key)<<" nd "<<get<1>(key)<<":"<<count;
   for(auto [d,a,b,n]:get<2>(key))cout<<" "<<d<<"/"<<a<<","<<b<<","<<n;
   cout<<endl;
  }
 }
}
