#define G5_LIBRARY
// The earlier branch used the same finite-field and polynomial primitives.
#include "cover5.cpp"
#include "smooth.hpp"
bool smooth5(Pt p,R8 r){
 Pol A,B,G{1,0,0,1};
 if(p==O){
  if(!r[7]&&!r[6])return false;
  A=trim({r[0],r[1],r[3],r[5],r[7]});B=trim({r[2],r[4],r[6]});
 }else{
  if((!r[5]&&!r[4])||(!r[6]&&!r[7]))return false;
  A=addp(mulp(trim({r[0],r[1],r[3],r[5]}),Pol{1,1}),Pol{r[6]});
  B=addp(mulp(trim({r[2],r[4]}),Pol{1,1}),Pol{r[7]});
 }
 Pol d=gcdp(A,B);assert(!d.empty());
 A=divp(A,d).first;B=divp(B,d).first;
 Pol norm=addp(mulp(A,A),scale(mulp(G,mulp(B,B)),4));
 assert(!norm.empty());
 if(p!=O)norm=strip(norm,Pol{1,1});
 for(auto [v,w]:vector<pair<Pol,Pol>>{{d,deriv(d)},{d,G},{d,norm},{norm,deriv(norm)}})
  if(gcdp(v,w).size()>1)return false;
 return true;
}
using R=vector<array<array<uint64_t,25>,8>>;
struct Eval {
 Ext e;
 vector<R> packed;
 vector<int> fr;
 int tab[4096]; // exactly two base-5 digits, each packed into a base-64 digit.
 Eval(int d):e(d) {
  for(int a=0;a<4096;a++)tab[a]=a%64%5+5*(a/64%5);
  fr.resize(e.size);
  #pragma omp parallel for
  for(int i=0;i<e.size;i++)fr[i]=e.pow(i,25);
  auto pts=points(e);
  packed.resize(2);for(int id=0;id<2;id++){
   Pt p=id?Pt{4,0}:O;
   auto mats=basis(p,e);
   vector<int> orbit;
   for(int i=1;i<(int)pts.size();i++){
    auto [x,y]=pts[i];
    Pt p1=pts[i];bool good=true;
    for(int j=1;j<e.n;j++){
     p1={fr[p1.first],fr[p1.second]};
     if(p1<=pts[i]){good=false;break;}
    }
    if(good)orbit.push_back(i);
   }
   packed[id].resize(orbit.size());
   #pragma omp parallel for
   for(int t=0;t<(int)orbit.size();t++){
    auto i=orbit[t];
    for(int j=0;j<8;j++)for(int c=0;c<25;c++){
     uint64_t z=0;int x=e.scalar(mats[i][j],c);
     for(int k=0;k<2*e.n;k++,x/=5)z|=uint64_t(x%5)<<(6*k);
     packed[id][t][j][c]=z;
    }
   }
  }
 }
 pair<int,int> count(int id,const R8& r,int s){
  int sum=0,zeros=0;
  for(const auto& row:packed[id]){
   uint64_t p=0;for(int i=0;i<8;i++)p+=row[i][r[i]];
   int v=tab[p&4095]+25*tab[(p>>12)&4095];
   if(e.n>=3)v+=625*tab[(p>>24)&4095];
   sum+=e.leg[v];zeros+=v==0;
  }
  if(e.n%2&&s)sum=-sum;
  return {sum,zeros};
 }
};
using T=array<int,8>;
int main(){
 map<array<int,3>,set<T>> filt;ifstream input("target.txt");T t;
 while(input>>t[0]>>t[1]>>t[2]>>t[3]>>t[4]>>t[5]>>t[6]>>t[7])filt[{t[0],t[1],t[4]}].insert(t);
 Eval two(2);assert(two.packed[0].size()==270);
 Eval three(3);assert(three.packed[0].size()==5280);
 Ext e(1);
 vector<array<int,7>> all;array<int,7> q;
 while(cin>>q[0]>>q[1]>>q[2]>>q[3]>>q[4]>>q[5]>>q[6])all.push_back(q);
 #pragma omp parallel for schedule(dynamic,32)
 for(int z=0;z<(int)all.size();z++){
  auto [id,a,b,s,n1,n2,z1]=all[z];
  if(!filt.contains({n1,n2,z1}))continue;
  Pt p=id?Pt{4,0}:O;R8 r=co(a,b);
  if(!smooth5(p,r))continue;
  auto [c2,z2]=two.count(id,r,0);
  int rat_sq=0;auto br=basis(p,e);for(const auto& row:br)rat_sq+=ev(row,r,e)!=0;
  assert(n2==576+2*c2+rat_sq);
  auto [c3,z3]=three.count(id,r,s);
  int n3=15876+n1-36+3*c3;
  vector<T> remain;for(auto t:filt.at({n1,n2,z1}))if(t[2]==n3&&t[5]==z2&&t[6]==z3)remain.push_back(t);
  if(remain.empty())continue;
  #pragma omp critical
  cout<<id<<' '<<a<<' '<<b<<' '<<s<<' '<<n1<<' '<<n2<<' '<<n3<<' '<<z1<<' '<<z2<<' '<<z3<<' '<<remain.size()<<'\n';
 }
}
