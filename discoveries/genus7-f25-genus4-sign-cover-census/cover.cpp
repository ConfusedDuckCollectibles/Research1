#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>
using namespace std;
struct K {
 int A[25][25],M[25][25],inv[25]{},N[25],chi[25]{},root[25];
 K(){for(int x=0;x<25;x++)for(int y=0;y<25;y++){
   int a=x%5,b=x/5,c=y%5,d=y/5;
   A[x][y]=(a+c)%5+5*((b+d)%5);M[x][y]=(a*c+2*b*d)%5+5*((a*d+b*c)%5);
   if(A[x][y]==0)N[x]=y;if(M[x][y]==1)inv[x]=y;
  }
  fill(chi+1,chi+25,-1);fill(root,root+25,-1);
  for(int x=0;x<25;x++){if(x)chi[M[x][x]]=1;root[M[x][x]]=x;}
 }
 int power(int a,int n){int u=1;for(;n;n/=2,a=M[a][a])if(n%2)u=M[u][a];return u;}
} k;
struct Ext {
 int n, xi, size, rs;
 vector<int> A,neg,leg,sgn;
 Ext(int d):n(d){
  xi=1;while(d>1&&k.power(xi,24/d)==1)xi++;
  size=1;for(int j=0;j<n;j++)size*=25;rs=size/25;
  A.resize(size);neg.resize(size);leg.assign(size,-1);sgn.assign(size,-1);
  for(int x=0;x<size;x++){for(int q=x,i=1;q;q/=25,i*=25)neg[x]+=i*k.N[q%25];}
  for(int x=0;x<size;x++){int z=mul(x,x);leg[z]=x?1:0;sgn[z]=x;}
 }
 int add(int x,int y)const {int z=0;for(int j=0,i=1;j<n;j++,i*=25,x/=25,y/=25)z+=i*k.A[x%25][y%25];return z;}
 int mul(int x,int y)const {
  int cc[5]{}; int xx[3]{},yy[3]{};
  for(int j=0;j<n;j++,x/=25,y/=25){xx[j]=x%25;yy[j]=y%25;}
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)
    cc[i+j]=k.A[cc[i+j]][k.M[xx[i]][yy[j]]];
  for(int i=n;i<2*n-1;i++)cc[i-n]=k.A[cc[i-n]][k.M[cc[i]][xi]];
  int z=0;for(int i=n-1;i>=0;i--)z=25*z+cc[i];return z;
 }
 int pow(int x,int n)const{int y=1;for(;n;n/=2,x=mul(x,x))if(n&1)y=mul(y,x);return y;}
 int scalar(int x,int a)const{int z=0;for(int j=0,s=1;j<n;j++,s*=25,x/=25)z+=s*k.M[x%25][a];return z;}
};
// Infinity is encoded as (-1,-1).
using Pt=pair<int,int>;
const Pt O={-1,-1};
Pt add(Pt p,Pt q){
 if(p==O)return q;if(q==O)return p;
 auto [x,y]=p;auto [u,v]=q;
 if(x==u&&k.A[y][v]==0)return O;
 int m=x!=u?k.M[k.A[v][k.N[y]]][k.inv[k.A[u][k.N[x]]]]:k.M[k.M[3][k.M[x][x]]][k.inv[k.M[2][y]]];
 int X=k.A[k.M[m][m]][k.N[k.A[x][u]]];
 int Y=k.A[k.M[m][k.A[x][k.N[X]]]][k.N[y]];
 return {X,Y};
}
vector<Pt> points(const Ext& e){
 vector<Pt> r{O};
 for(int x=0;x<e.size;x++){
   int rhs=e.add(e.mul(e.mul(x,x),x),1), y=e.sgn[rhs];
   if(y>=0){r.push_back({x,y});if(y)r.push_back({x,e.neg[y]});}
 }
 return r;
}
using Row=array<int,6>;
vector<Row> mat(Pt p,const Ext& e){
 vector<Row> out;
 for(auto q:points(e)){
  if(q==O){out.push_back(p==O?Row{0,0,0,0,0,1}:Row{0,0,0,1,0,0});continue;}
  const auto [x,y]=q;int x2=e.mul(x,x);
  if(p==O){out.push_back({1,x,y,x2,e.mul(x,y),e.mul(x2,x)});continue;}
  if(q==p){out.push_back({0,0,0,0,0,1});continue;}
  const auto [u,v]=p;
  int h;
  if(x==u)h=k.N[k.M[k.M[3][k.M[u][u]]][k.inv[k.M[2][v]]]];
  else h=e.mul(e.add(y,v),e.pow(e.add(x,e.neg[u]),e.size-2));
  out.push_back({1,x,y,x2,h,e.mul(h,h)});
 }
 return out;
}
int eval(Row r,Row v,const Ext& e){
 int a=0;for(int j=0;j<6;j++)a=e.add(a,e.scalar(r[j],v[j]));return a;
}
int main(int argc,char**argv){
 Ext e(1),w(2);
 vector<Pt> reps;set<Pt> seen;
 int z=2;while(k.power(z,3)!=1)z++;
 auto pp=points(e);assert(pp.size()==36&&points(w).size()==576);
 for(auto p:pp)if(add(add(p,p),p)==O&&!seen.contains(p)){
   reps.push_back(p);
   if(p!=O)for(int a=0,zz=1;a<3;a++,zz=k.M[z][zz])for(int b:{p.second,k.N[p.second]})seen.insert({k.M[p.first][zz],b});
   else seen.insert(p);
 }
 assert(seen.size()==9);
 if(argc<2){for(auto [x,y]:reps)cout<<x<<","<<y<<endl;return 0;}
 int id=stoi(argv[1]);auto p=reps.at(id);
 auto a=mat(p,e),b=mat(p,w);
 vector<array<unsigned char,36>> early(15625),late(15625);
 for(int z=0;z<15625;z++)for(int i=0;i<36;i++){
  Row v{z/625,(z/25)%25,z%25,0,0,0};
  early[z][i]=eval(a[i],v,e);
  Row u{0,0,0,v[0],v[1],v[2]};
  late[z][i]=eval(a[i],u,e);
 }
 // Test only first-nonzero-coefficient-one projective vectors, then each twist
 // (the extension field sees the base-field nonsquare as a square).
 vector<int> L;for(int z=0;z<15625;z++){int m=z;while(m>=25)m/=25;if(m==1)L.push_back(z);}
 int prim=0,admiss=0,tot=0;
 map<int,set<int>> allowed;
 ifstream input("pairs.txt");
 int n1,n2;while(input>>n1>>n2)allowed[n1].insert(n2);
 for(int x=0;x<15625;x++){
  if(x){int m=x;while(m>=25)m/=25;if(m!=1)continue;}
  const auto &u=early[x];const int lim=x?15625:L.size();
  for(int j=0;j<lim;j++){
   int y=x?j:L[j];const auto&v=late[y];
   int s=0,z1=0;
   for(int i=0;i<36;i++){int v0=k.A[u[i]][v[i]];s+=k.chi[v0];z1+=(v0==0);}
   tot++;
   n1=36+abs(s);
   if(!allowed.contains(n1))continue;
   prim++;
   Row rr{x/625,(x/25)%25,x%25,y/625,(y/25)%25,y%25};
   int sum=0,z2=0;for(auto q:b){int v0=eval(q,rr,w);sum+=w.leg[v0];z2+=(v0==0);} assert((z2-z1)%2==0); z2=(z2-z1)/2;
   n2=576+sum;
   if(!allowed[n1].contains(n2))continue;
   admiss++;
   cout<<id<<" "<<x<<" "<<y<<" "<<(s<0)<<" "<<n1<<" "<<n2<<" "<<z1<<" "<<z2<<"\n";
  }
 }
 cerr<<id<<" tested "<<tot<<" passed n1 "<<prim<<" passed n2 "<<admiss<<endl;
 return 0;
}
