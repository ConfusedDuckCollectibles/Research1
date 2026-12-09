#define VERIFY_AS_LIB
#include "verify.cpp"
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
M make_transform(Rep &P,int p) {
 if(p==3){
  auto m=morita(P,3);M T{};
  for(int j=0;j<8;j++){auto y=mul(m.Rr,m.w[j]);for(int i=0;i<n;i++){T[i][j]=m.w[j][i];T[i][j+8]=y[i];}}
  return invx(T,p);
 }
 ifstream f("morita4.txt");V ec{},sc{};for(int j=0;j<4;j++)f>>ec[j];for(int j=0;j<4;j++)f>>sc[j];
 M Re{},Rs{},T{};
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int t=0;t<4;t++){
  Re[i][j]+=ec[t]*P.R[t][i][j];Rs[i][j]+=sc[t]*P.R[t][i][j];
 }
 auto ma=[&](M A,M B){for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(mod(A[i][j]-B[i][j],4))return false;return true;};
 assert(ma(mul(Re,Re),Re)&&ma(mul(Rs,Rs),eye()));
 M co=eye();for(int i=0;i<n;i++)for(int j=0;j<n;j++)co[i][j]-=Re[i][j];
 assert(ma(mul(Rs,mul(Re,Rs)),co));
 vector<V> w,rw;
 for(auto v:tr(Re)){
  auto test=rw;test.push_back(modv(v,2));
  if(mrank(test,2)>(int)rw.size()){rw.swap(test);w.push_back(modv(v,4));}
 }
 assert(w.size()==8);
 for(int j=0;j<8;j++){auto y=mul(Rs,w[j]);for(int i=0;i<n;i++){T[i][j]=w[j][i];T[i][j+8]=y[i];}}
 return invx(T,4);
}
int main(){
 ifstream f("principal.txt");int k;f>>k;assert(k==8);
 for(int h=0;h<k;h++){
  auto P=load(f);
  auto w=exact_vectors(P,6);
  for(int rk: {3,4}) {
   if(rk==3&&w.front().s!=2)continue;
   vector<SV> v=w;SV norm1=w.front();
   if(rk==3){
    auto perpendicular=[&](SV a){for(int i=0;i<4;i++)if(dot(a.gx,norm1.R[i]))return false;return true;};
    v.erase(remove_if(v.begin(),v.end(),[&](SV a){return !perpendicular(a);}),v.end());
   }
   for(int p:{3,4}){
    if(rk==4&&p==3)continue;
    auto R=make_transform(P,p);
    vector<V> U;for(auto&x:v)U.push_back(modv(mul(R,x.x),p));
    array<V,4> Fcols;for(int it=0;it<4;it++)Fcols[it]=modv(mul(R,norm1.R[it]),p);
    vector<pair<int,int>> edges;
    for(size_t i=0;i<v.size();i++)if(v[i].s==6)for(size_t j=0;j<i;j++)if(v[j].s==6){
     auto a=qnorm(v[i],v[j]);if(a>=4&&a<9)edges.push_back({i,j});
    }
    int cut0=0,cut1=0,rest=0,total=0;
    vector<char> ok(v.size());
    unsigned limit=1;for(int i=0;i<8;i++)limit*=p;
    for(unsigned mask=0;mask<limit;mask++){
     array<int,8> F{};auto z=mask;int pivot=0;
     for(int i=0;i<8;i++){F[i]=z%p;z/=p;if(!pivot&&gcd(F[i],p)==1)pivot=F[i];}
     if(pivot!=1)continue;
     auto inside=[&](const V&a){
      int a0=0,a1=0;for(int i=0;i<8;i++){a0+=F[i]*a[i];a1+=F[i]*a[i+8];}
      return a0%p==0&&a1%p==0;
     };
     if(rk==3&&any_of(Fcols.begin(),Fcols.end(),[&](auto a){return !inside(a);}))continue;
     total++;
     bool bad=false;
     for(size_t i=0;i<v.size();i++){
      ok[i]=inside(U[i]);if(ok[i]&&v[i].s<=4){bad=true;break;}
     }
     if(bad){cut0++;continue;}
     for(auto [a,b]:edges)if(ok[a]&&ok[b]){bad=true;break;}
     if(bad){cut1++;continue;}
     rest++;
    }
    assert(total==(rk==3?(p==3?364:2016):32640));assert(rest==0);
    cout<<h<<" rank "<<rk<<" mod "<<p<<" total "<<total<<" "<<cut0<<" "<<cut1<<" survivors "<<rest<<endl;
   }
  }
 }
}
