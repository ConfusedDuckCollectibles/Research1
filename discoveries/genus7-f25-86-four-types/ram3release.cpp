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
int main(){
 ifstream f("principal.txt");int k;f>>k;
 for(int h=0;h<k;h++){
  auto P=load(f);
  auto all=exact_vectors(P,12);
  auto u0=all.front();
  if(u0.s!=2)continue;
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
  auto coeff=[&](const V& x){
   auto y=modv(mul(T,x),5);
   array<int,4> ans{};
   for(int i=0;i<4;i++)ans[i]=y[8+i*2]+5*y[9+i*2];
   return ans;
  };
  for(int rank:{3}){
   if(rank==3&&all[0].s!=2)continue;
   auto list=all;
   auto u=u0;
   if(rank==3)list.erase(remove_if(list.begin(),list.end(),[&](SV a){
    for(int i=0;i<4;i++)if(dot(a.gx,u.R[i]))return true;
    return false;
   }),list.end());
   vector<array<int,4>> v;
   for(auto a:list)v.push_back(coeff(a.x));

   int low=0,pair=0,rest=0;
   vector<int> hit;
   for(int x=1;x<390625;x++){
    array<int,4> q{};int s=x,lead=0;
    for(auto &i:q){i=s%25;s/=25;if(!lead&&i)lead=i;}
    if(lead!=1)continue;
    auto dot25=[&](array<int,4> xx){
     int r=0;for(int i=0;i<4;i++)r=sum25(r,mul25(q[i],xx[i]));return r;
    };
    if(rank==3&&dot25(coeff(u.x)))continue;
    bool bad=false;
    hit.clear();for(unsigned i=0;i<v.size()&&list[i].s<=4;i++)if(dot25(v[i])==0){bad=true;break;}
    if(bad){low++;continue;}
    for(unsigned i=0;i<v.size()&&!bad;i++)if(dot25(v[i])==0){for(auto j:hit)if(obstruct(list[i],list[j])){bad=true;break;}hit.push_back(i);}
    if(bad){pair++;continue;}
    rest++;
   }
   assert(low+pair+rest==(rank==4?16276:651));
   cout<<h<<" rank "<<rank<<" "<<low<<" "<<pair<<" survivors "<<rest<<endl;
  }
 }
}


