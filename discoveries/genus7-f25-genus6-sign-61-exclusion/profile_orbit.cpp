#define main earlier_main
#include "cover.cpp"
#undef main
#include <sstream>
#include <cstdint>
using V=array<int,10>;
struct Eval {
 Ext e;
 vector<array<array<uint64_t,25>,10>> values;
 array<int,4096> unpack;
 Eval(int d):e(d){
  for(int i=0;i<4096;i++)unpack[i]=(i%64)%5+5*((i/64)%5);
  auto pts=points(e);
  if(d>1){
   vector<int> frob(e.size);
   for(int i=0;i<e.size;i++)frob[i]=e.pow(i,25);
   vector<Pt> reduced;
   for(auto p:pts){
    if(p==O||(p.first<25&&p.second<25))continue;
    auto q=p;bool first=true;
    for(int j=1;j<d;j++){
     q={frob[q.first],frob[q.second]};
     if(q<p)first=false;
     assert(q!=p);
    }
    assert(Pt(frob[q.first],frob[q.second])==p);
    if(first)reduced.push_back(p);
   }
   assert(reduced.size()*d+36==pts.size());
   pts.swap(reduced);
  }
  values.resize(pts.size());
  for(size_t i=0;i<pts.size();i++){
   auto [x,y]=pts[i];
   V a{};
   if(pts[i]==O)a[5]=1;
   else{
    a[0]=a[6]=1; a[6]=y;
    for(int j=1;j<6;j++)a[j]=e.mul(a[j-1],x);
    for(int j=7;j<10;j++)a[j]=e.mul(a[j-1],x);
   }
   for(int j=0;j<10;j++)for(int c=0;c<25;c++){
    int q=e.scalar(a[j],c); uint64_t sum=0;
    for(int m=0;m<2*d;m++,q/=5)sum|=(uint64_t)(q%5)<<(6*m);
    values[i][j][c]=sum;
   }
  }
 }
 pair<int,int> count(const V& r)const{
  int count=values.size(),zero=0;
  for(const auto &v:values){
   uint64_t p=0;for(int j=0;j<10;j++)p+=v[j][r[j]];
   int u=0;
   for(int k=0,f=1;k<e.n;k++,f*=25,p>>=12)u+=f*unpack[p&4095];
   count+=e.leg[u];zero+=u==0;
  }
  return {count,zero};
 }
};
int main(int argc,char**argv){
 set<tuple<int,int,int>> early;
 if(argc>1){ifstream in(argv[1]);int n,z,t;while(in>>n>>z>>t)early.emplace(n,z,t);assert(!early.empty());}
 Eval a(1),b(2),c(3);
 assert(a.values.size()==36&&b.values.size()==270&&c.values.size()==5280);
 struct Record{V co; string line; array<int,6> stats{};};
 vector<Record> rows;
 string line;
 while(getline(cin,line)){
  if(line.rfind("candidate",0)!=0)continue;
  stringstream in(line);
  string mark; int n;
  in>>mark>>mark>>n>>mark; assert(n==61);
  Record r; r.line=line;
  for(int i=0;i<6;i++)in>>r.co[i];
  in>>mark;for(int i=6;i<10;i++)in>>r.co[i];
  assert(in);rows.push_back(move(r));
 }
 #pragma omp parallel for schedule(dynamic,32)
 for(size_t i=0;i<rows.size();i++){
  auto &r=rows[i];auto co=r.co;
  auto [n1,z1]=a.count(co);assert(n1==61);
  auto [n2,z2]=b.count(co);
  
  if(argc>1&&!early.contains({2*n2+72-z1,z1,z2}))continue;
  auto [n3,z3]=c.count(co);
  r.stats={n1,2*n2+72-z1,3*n3+n1,z1,z2,z3};
 }
 for(const auto &r:rows)if(r.stats[0]){for(int x:r.stats)cout<<x<<" ";cout<<"; "<<r.line<<'\n';}
}
