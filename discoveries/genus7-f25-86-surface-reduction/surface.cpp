#define VERIFY_AS_LIB
#include <sstream>
#include "../genus7-f25-87-exclusion/verify.cpp"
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
vector<M> automorphisms(const Rep&a,const vector<SV>&v){
 auto f=frame(v);auto A=inverse_exact(f.F);
 array<const SV*,4> w;vector<M> result;
 auto scan=[&](auto &self,int t)->void{
  if(t==4){
    M X{},F2{};for(int i=0;i<n;i++)for(int j=0;j<n;j++)F2[i][j]=w[j/4]->R[j%4][i];
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
     long long z=0;for(int k=0;k<n;k++)z+=F2[i][k]*A.B[k][j];
     if(z%A.den)return;X[i][j]=z/A.den;
    }
    assert(mul(X,f.F)==F2);
    assert(mul(tr(X),mul(a.G,X))==a.G);
    for(int j=1;j<4;j++)assert(mul(X,a.R[j])==mul(a.R[j],X));
    result.push_back(X);return;
  }
  for(const auto &z:v)if(z.s==v[f.idx[t]].s){
   bool ok=true;for(int h=0;h<t&&ok;h++)for(int u=0;u<4;u++)if(dot(z.gx,w[h]->R[u])!=f.products[t][h][u]){ok=false;break;}
   if(ok){w[t]=&z;self(self,t+1);}
  }
 };
 scan(scan,0);return result;
}

int encode(array<int,4> q){
 int lead=0;for(auto x:q)if(x){lead=x;break;}assert(lead);
 int inv=1;while(mul25(lead,inv)!=1)inv++;
 int y=0;for(int i=3;i>=0;i--)y=y*25+mul25(q[i],inv);
 return y;
}
array<int,4> decode(int id){
 array<int,4> q{};for(auto &x:q){x=id%25;id/=25;}assert(!id);return q;
}
int main(){
 ifstream f("principal.txt");int k;f>>k;assert(k==8);
 map<int,set<int>> keep;
 ifstream labels("ramified-min.out"); assert(labels);
 string l;
 for(int h=0;h<8;h++){
  assert(bool(getline(labels,l)));assert(bool(getline(labels,l))); stringstream is(l);string s;
  while(is>>s){auto k=s.find(':');assert(k!=string::npos&&s.substr(k+1)=="3");assert(keep[h].insert(stoi(s.substr(0,k))).second);}
 }
 assert(keep[6].size()==72&&keep[7].size()==216);
 for(int h=0;h<k;h++){
   auto P=load(f); if(keep[h].empty()){assert(h<6);continue;}
   auto V=exact_vectors(P,8);const auto S=automorphisms(P,V);
   auto T=trans5(P), Ti=invx(T,5);
   const auto q0=decode(*keep[h].begin());set<int> orbit;
   int stabilizer=0;
   for(const auto& X:S){
     auto Z=mul(T,mul(X,Ti));for(auto &r:Z)for(auto &x:r)x=mod(x,5);
     for(int i=8;i<n;i++)for(int j=0;j<8;j++)assert(Z[i][j]==0);
     array<int,4> q{};
     for(int i=0;i<4;i++)for(int j=0;j<4;j++){
      const int u=Z[8+2*j][8+2*i]+5*Z[9+2*j][8+2*i];
      assert(Z[8+2*j][9+2*i]+5*Z[9+2*j][9+2*i]==mul25(5,u));
      q[i]=sum25(q[i],mul25(q0[j],u));
     }
     int z=encode(q);orbit.insert(z);stabilizer+=z==*keep[h].begin();
   }
   assert(orbit==keep[h]&&orbit.size()*stabilizer==S.size());
   const array<int,4> target=(h==6?array<int,4>{-2,0,-5,-4}:array<int,4>{-3,0,0,-1});
   int witnesses=0,min_count=99999,max_count=0;
   // Independent of orbit compression, scan every surviving hyperplane
   // for an ordered degree-(3,3) pair with the specified quaternion trace tuple.
   for(int id:keep[h]){
    auto q=decode(id);vector<const SV*> B;
    for(auto& a:V)if(a.s==6){
      auto y=modv(mul(T,a.x),5);int r=0;
      for(int j=0;j<4;j++)r=sum25(r,mul25(q[j],y[8+2*j]+5*y[9+2*j]));
      if(!r)B.push_back(&a);
    }
    int count=0;
    for(auto a:B)for(auto b:B){
      if(qnorm(*a,*b)!=3)continue;
      array<int,4> t{};for(int j=0;j<4;j++)t[j]=dot(a->gx,b->R[j]);
      if(t==target)count++;
    }
    assert(count>0);witnesses++;min_count=min(min_count,count);max_count=max(max_count,count);
   }
   cout<<"class "<<h<<" aut "<<S.size()<<" hyperplanes "<<keep[h].size()
       <<" orbit "<<orbit.size()<<" stabilizer "<<stabilizer<<" witnesses "<<witnesses
       <<" pairs per hyperplane "<<min_count<<".."<<max_count<<" traces";
   for(auto x:target)cout<<" "<<x; cout<<endl;
 }
}
