#define VERIFY_AS_LIB
#include "../genus7-f25-87-exclusion/verify.cpp"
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
int main(int argc,char**argv){
 int bound=atoi(argv[1]); int only=atoi(argv[2]);
 ifstream f("principal.txt");int k;f>>k;
 for(int h=0;h<k;h++){
  auto P=load(f);
  if(h!=only)continue;
  auto all=exact_vectors(P,bound*2);
  auto u0=all.front();
  auto unit_redundant=[](const SV &v){
 V w=v.R[1], t{};for(int i=0;i<(int)t.size();i++)t[i]=-v.x[i]-w[i];
 for(auto z:{v.x,w,t}){
  if(z<v.x)return true;
  for(auto &i:z)i=-i;
  if(z<v.x)return true;
 }
 return false;
};
  all.erase(remove_if(all.begin(),all.end(),unit_redundant),all.end());
  auto T=trans5(P);
  M orig=invx(T,5);
  array<V,4> base{};
  for(int i=0;i<4;i++)for(int j=0;j<16;j++)base[i][j]=orig[j][8+2*i];
  auto neg=[](int a){return mod(-(a%5),5)+5*mod(-(a/5),5);};
  auto conj=[](int a){return mod(a%5-a/5,5)+5*mod(-(a/5),5);};
  array<array<int,8>,4> HH{};
  for(int i=0;i<4;i++)for(int j=0;j<4;j++){
   auto v=mul(P.G,base[i]);
   int t0=mod(dot(v,base[j]),5),t1=mod(dot(v,mul(P.R[1],base[j])),5);
   int a=2*mod(t0-t1,5)%5,b=mod(-t1-a,5);
   HH[i][j]=a+5*b; HH[i][j+4]=(i==j);
  }
  for(int i=0;i<4;i++)for(int j=0;j<4;j++)assert(HH[i][j]==conj(HH[j][i]));
  const auto gram=HH;
  auto rankRestriction=[&](array<int,4> q){
    int k=0;while(k<4&&q[k]==0)k++;assert(k<4&&q[k]==1);
    array<array<int,4>,3> ns{};
    for(int a=0,b=0;a<4;a++)if(a!=k){ns[b][a]=1;ns[b][k]=neg(q[a]);b++;}
    array<array<int,3>,3> M{};
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)
      for(int a=0;a<4;a++)for(int b=0;b<4;b++)
        M[i][j]=sum25(M[i][j],mul25(conj(ns[i][a]),mul25(gram[a][b],ns[j][b])));
    int r=0;
    for(int i=0;i<3;i++){
      int j=r;while(j<3&&!M[j][i])j++;if(j==3)continue;
      swap(M[r],M[j]);
      int inv=1;while(mul25(inv,M[r][i])!=1)inv++;
      for(j=r+1;j<3;j++){int u=mul25(M[j][i],inv);for(int k=i;k<3;k++)M[j][k]=sum25(M[j][k],neg(mul25(u,M[r][k])));}
      r++;
    }
    return r;
  };
  for(int i=0;i<4;i++){
   int j=i;while(j<4&&!HH[j][i])j++;assert(j<4);swap(HH[i],HH[j]);
   int a=1;while(mul25(a,HH[i][i])!=1)a++;
   for(int t=0;t<8;t++)HH[i][t]=mul25(HH[i][t],a);
   for(int j=0;j<4;j++)if(j!=i){int z=HH[j][i];for(int t=0;t<8;t++)HH[j][t]=sum25(HH[j][t],neg(mul25(z,HH[i][t])));}
  }
  auto iso=[&](array<int,4> q){
   int r=0;for(int i=0;i<4;i++)for(int j=0;j<4;j++)r=sum25(r,mul25(q[i],mul25(HH[i][j+4],conj(q[j]))));
   return !r;
  };
  auto coeff=[&](const V& x){
   auto y=modv(mul(T,x),5);
   array<int,4> ans{};
   for(int i=0;i<4;i++)ans[i]=y[8+i*2]+5*y[9+i*2];
   return ans;
  };

  vector<array<int,2>> v;
  for(const auto& a:all){ auto x=coeff(a.x); v.push_back({25*x[0]+x[1],25*x[2]+x[3]}); }
  int end12=0;while(end12<(int)all.size()&&all[end12].s<=12)end12++;
  int cutiso=0,low=0,pair=0,other=0,rest=0;
  vector<std::pair<int,int>> surv;
#pragma omp parallel for schedule(dynamic,50) reduction(+:cutiso,low,pair,other,rest)
  for(int id=1;id<390625;id++){
    array<int,4> q{};int s=id,lead=0;
    for(auto &i:q){i=s%25;s/=25;if(!lead&&i)lead=i;}
    if(lead!=1)continue;
    if(iso(q)){cutiso++;continue;}
    array<int,625> lhs,rhs;
    for(int i=0;i<25;i++)for(int j=0;j<25;j++){
     lhs[25*i+j]=sum25(mul25(q[0],i),mul25(q[1],j));
     rhs[25*i+j]=neg(sum25(mul25(q[2],i),mul25(q[3],j)));
    }
    auto live=[&](int i){return lhs[v[i][0]]==rhs[v[i][1]];};
    bool bad=false;
    for(int i=0; i<(int)v.size()&&all[i].s<=4; i++)if(live(i)){bad=true;break;}
    if(bad){low++;continue;}
    vector<int> hit;
    int i=0;
    for(;i<end12&&!bad;i++)if(live(i)){
     for(auto j:hit)if(obstruct(all[i],all[j])){bad=true;break;}
     hit.push_back(i);
    }
    if(bad){pair++;continue;}
    assert(rankRestriction(q)==3);
    for(;i<(int)v.size()&&!bad;i++)if(live(i)){
     for(auto j:hit)if(obstruct(all[i],all[j])){bad=true;break;}
     hit.push_back(i);
    }
    if(bad){other++;continue;}
    rest++;
#pragma omp critical
    surv.push_back({id,hit.empty()?0:all[hit.front()].s/2});
  }
  assert(cutiso==3276&&cutiso+low+pair+other+rest==16276);
  sort(surv.begin(),surv.end());
  cout<<h<<" isotropic "<<cutiso<<" low "<<low<<" short pair "<<pair<<" extended pair "<<other<<" survivors "<<rest<<"\n";
  for(auto [id,degree]:surv)cout<<id<<":"<<degree<<" ";
  cout<<endl;
 }
}
