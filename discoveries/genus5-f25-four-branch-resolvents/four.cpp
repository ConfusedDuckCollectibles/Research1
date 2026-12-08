#include "field.hpp"
#include <cstdint>
#include <numeric>
#include <tuple>
using P2=pair<int,int>;
using Key=pair<P2,P2>;
struct EC {
 const Field &F; int A,B;
 P2 O={-1,-1};
 int add(int a,int b)const{return F.add(a,b);}
 int mul(int a,int b)const{return F.mul(a,b);}
 int sub(int a,int b)const{return add(a,mul(4,b));}
 int deriv(int x)const{return add(mul(3,mul(x,x)),A);}
 pair<P2,int> line(P2 p,P2 q)const{
  if(p==O)return {q,650};
  if(q==O)return {p,650};
  auto [x,y]=p; auto [u,v]=q;
  if(x==u&&add(y,v)==0){assert(x<25);return {O,x};}
  int m=p==q?mul(deriv(x),F.inv(mul(2,y))):mul(sub(y,v),F.inv(sub(x,u)));
  int b=sub(y,mul(m,x));
  int X=sub(sub(mul(m,m),x),u),Y=sub(mul(m,sub(x,X)),y);
  // For rational pair divisors both line coefficients are rational.
  int id=m<25&&b<25?25+25*m+b:-1;
  return {{X,Y},id};
 }
 P2 plus(P2 p,P2 q)const{return line(p,q).first;}
 P2 times(P2 p,int n)const{P2 ans=O;for(;n;n>>=1,p=plus(p,p))if(n&1)ans=plus(ans,p);return ans;}
 P2 frob(P2 p)const{return p==O?p:P2{F.pw(p.first,25),F.pw(p.second,25)};}
};
vector<P2> ep(const Field& F,int A,int B){
 vector<P2> out={{-1,-1}};
 for(auto [x,y]:points(F,A,B))out.push_back({x,y});
 sort(out.begin(),out.end());
 return out;
}
struct Cof { short l; unsigned char e; };
using Terms=vector<Cof>;
void put(Terms& t,int l,int e){
 assert(l>=0&&l<=650);
 if(l!=650)t.push_back({short(l),static_cast<unsigned char>((e+9)%3)});
}
struct Div { Key key; P2 sum; Terms g; bool rep; };
uint8_t PLUS[9][9],TIMES[3][9];
void modpairs(){
 for(int i=0;i<9;++i)for(int j=0;j<9;++j)PLUS[i][j]=(i%3+j%3)%3+3*((i/3+j/3)%3);
 for(int i=0;i<3;++i)for(int j=0;j<9;++j)TIMES[i][j]=(i*(j%3)%3)+3*((i*(j/3))%3);
}
struct Memo {
 const EC E; vector<P2> Q; array<vector<uint8_t>,651> tab;
 Memo(const Field& F,int A,int B):E{F,A,B},Q(ep(F,A,B)){ }
 const vector<uint8_t>& sig(int l){
  auto &v=tab[l];
  if(!v.empty())return v;
  const Field& F=E.F;
  auto add=[&](int a,int b){return F.add(a,b);};
  auto M=[&](int a,int b){return F.mul(a,b);};
  auto sub=[&](int a,int b){return add(a,M(4,b));};
  v.resize(Q.size());
  for(size_t i=0;i<Q.size();++i){
   auto [x,y]=Q[i];
   int ord=0,z=1;
   if(x==-1){ord=l<25?-2:-3;z=l<25?1:4;}
   else if(l<25){
    z=sub(x,l);
    if(!z){
     if(y){ord=1;z=1;}
     else{ord=2;z=F.inv(E.deriv(x));}
    }
   }else{
    assert(l<650);
    int a=(l-25)/25,b=(l-25)%25;
    z=sub(sub(y,M(a,x)),b);
    if(!z){
     if(!y){ord=1;z=1;}
     else{
      int iy=F.inv(M(2,y)),y1=M(E.deriv(x),iy);
      ord=1;z=sub(y1,a);
      if(!z){int y2=M(sub(M(3,x),M(y1,y1)),iy);ord=2;z=y2;}
      if(!z){ord=3;z=iy;}
     }
    }
   }
   assert(z);
#ifdef DIRECT
   int u=F.pw(z,(F.q-1)/3),v1=F.pw(F.P[1],(F.q-1)/3);
   int sym=u==1?0:u==v1?1:2;
   assert(u==F.pw(v1,sym));
#else
   int sym=F.L[z]%3;
#endif
   v[i]=uint8_t((ord+3)%3+3*sym);
  }
  return v;
 }
 array<int,3> histogram(const Terms& terms,int twistgen){
  vector<pair<const uint8_t*,int>> t;
  for(auto [l,e]:terms)if(e)t.push_back({sig(l).data(),e});
  int bins[9]={};
  for(unsigned i=0;i<Q.size();++i){
   int x=0;for(auto [u,e]:t)x=PLUS[x][TIMES[e][u[i]]];++bins[x];
  }
  int br=Q.size()-bins[0]-bins[3]-bins[6];
  array<int,3> N{};
  for(int i=0;i<3;++i)N[i]=br+3*bins[3*((3-(E.F.L[twistgen]*i)%3)%3)];
  return N;
 }
};
void miller(Terms& t,const EC& E,P2 x,P2 y,int e){
 auto [z,l]=E.line(x,y);if(l==650)return;
 put(t,l,e);
 if(z!=E.O)put(t,z.first,-e);
}
void combine(Terms& t){
 sort(t.begin(),t.end(),[](Cof a,Cof b){return a.l<b.l;});
 Terms u;
 for(auto z:t){
  if(!u.empty()&&u.back().l==z.l){
   u.back().e=(u.back().e+z.e)%3;
   if(!u.back().e)u.pop_back();
  }else if(z.e)u.push_back(z);
 }
 t.swap(u);
}
bool compatible(const array<int,4>& N,int n){
 const I NE[]={32,640,15392,391680};
 array<I,9> c{};c[0]=1;
 for(int i=1;i<=n;++i){
  I v=0;for(int j=1;j<=i;++j)v+=c[i-j]*(N[j-1]-NE[j-1]);
  assert(v%i==0);c[i]=v/i;
 }
 if(n==4)for(int i=0;i<4;++i)c[8-i]=c[i]*power(25,4-i);
 array<I,11> w{};
 for(int i=0;i<=8;++i){w[i]+=c[i];w[i+1]+=6*c[i];w[i+2]+=25*c[i];}
 // For lower coefficients j<m, knowledge of the first m terms of P is enough.
 for(int k=1;k<=(n==4?10:n);++k){
  I s=0;
  for(int j=0;j<=k;++j)s+=w[j]*comb(10-j,10-k);
  if(s%power(2,max((k+1)/2,k-2)))return false;
 }
 return true;
}
struct Rec{int twist;array<int,4> N;Terms terms;Key d1,d2;};
int main(int argc,char**argv){
 if(argc>1)D=stoi(argv[1]);base();modpairs();
 Field f(1),ff(2),fff(3),ffff(4);
 auto tm=f.P[1];
 set<P2> iso;
 map<int,int> wt;
 I sum[5]={};
 for(int A=0;A<25;++A)for(int B=0;B<25;++B){
  if(!add(m(4,m(m(A,A),A)),m(2,m(B,B)))||iso.count({A,B}))continue;
  for(int u=1;u<25;++u)iso.insert({m(A,f.pw(u,4)),m(B,f.pw(u,6))});
  auto P=ep(f,A,B);if(P.size()!=32)continue;
  int tors=0;for(auto [x,y]:P)tors+=(y==0||x==-1);
  cout<<"E "<<A<<" "<<B<<" rational 2torsion "<<tors<<endl;
  if(tors<4)continue;
  EC U{f,A,B},V{ff,A,B};
  auto Q=ep(ff,A,B);assert(Q.size()==640);
  vector<Div> divs;
  auto addpair=[&](P2 a,P2 b){
   auto [s,l]=V.line(a,b);
   assert(s.first<25&&s.second<25&&l>=0);
   Terms g;put(g,l,1);
   if(l!=650&&s!=V.O)put(g,s.first,-1);
   Key k=minmax(a,b); bool rep=true;
   for(P2 T:P){
    Key q=minmax(V.plus(a,T),V.plus(b,T));
    if(q<k){rep=false;break;}
   }
   divs.push_back({k,s,g,rep});
  };
  for(size_t i=0;i<P.size();++i)for(size_t j=0;j<i;++j)addpair(P[i],P[j]);
  for(P2 q:Q){P2 r=V.frob(q);if(q<r)addpair(q,r);}
  assert(divs.size()==800);
  cout<<"divisor orbits "<<count_if(divs.begin(),divs.end(),[](const Div& x){return x.rep;})<<endl;
  map<P2,P2> div3;
  for(auto p:P)div3[U.times(p,3)]=p;
  assert(div3.size()==32);
  Memo m1(f,A,B),m2(ff,A,B), m3(fff,A,B),m4(ffff,A,B);
  assert(m3.Q.size()==15392&&m4.Q.size()==391680);
  I n[5]={};vector<Rec> candidates;
  for(auto &v:divs)if(v.rep)for(auto &u:divs){
   if(u.key.first==v.key.first||u.key.first==v.key.second||u.key.second==v.key.first||u.key.second==v.key.second)continue;
   Terms z=u.g;for(auto [l,e]:v.g)put(z,l,2*e);
   P2 s12=U.plus(u.sum,v.sum),s=U.plus(s12,v.sum),R=div3.at(s),R2=U.plus(R,R);
   miller(z,U,u.sum,v.sum,1);miller(z,U,s12,v.sum,1);
   miller(z,U,R,R,-1);miller(z,U,R2,R,-1);
   combine(z);
   auto n1=m1.histogram(z,tm);
   n[0]+=3;
   for(int t=0;t<3;++t)if(n1[t]>=40&&n1[t]<=68&&n1[t]%4==0){
    ++n[1];candidates.push_back({t,{n1[t],0,0,0},z,u.key,v.key});
   }
  }
  for(auto &c:candidates){
   c.N[1]=m2.histogram(c.terms,tm)[c.twist];
   if(!compatible(c.N,2))continue;
   ++n[2];
   c.N[2]=m3.histogram(c.terms,tm)[c.twist];
   if(!compatible(c.N,3))continue;
   ++n[3];
   c.N[3]=m4.histogram(c.terms,tm)[c.twist];
   if(!compatible(c.N,4))continue;
   ++n[4];++wt[c.N[0]];
   cout<<"survivor "<<A<<" "<<B<<" "<<c.twist<<" counts ";
   for(int i:c.N)cout<<i<<" ";
   cout<<" D1 ";for(auto p:{c.d1.first,c.d1.second})cout<<p.first<<","<<p.second<<" ";
   cout<<" D2 ";for(auto p:{c.d2.first,c.d2.second})cout<<p.first<<","<<p.second<<" ";
   cout<<endl;
  }
  for(int i=0;i<5;++i)sum[i]+=n[i];
  cout<<"base stages";for(I v:n)cout<<" "<<v;cout<<endl;
 }
 cout<<"total";for(I v:sum)cout<<" "<<v;cout<<endl;
 cout<<"surviving histogram";for(auto [x,p]:wt)cout<<" "<<x<<":"<<p;cout<<endl;
}
