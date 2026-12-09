#define main earlier_main
#include "cover.cpp"
#undef main
#include <sstream>

int value(const Ext &e, const array<int,10>& c, Pt p){
 if(p==O) return c[5];
 auto [x,y]=p;
 int a=c[5],b=c[9];
 for(int k=4;k>=0;k--)a=e.add(e.mul(a,x),c[k]);
 for(int k=8;k>=6;k--)b=e.add(e.mul(b,x),c[k]);
 return e.add(a,e.mul(y,b));
}
int main(int argc,char **argv){
 if(argc>1){
  assert(string(argv[1])=="--degree-two");
  const Ext a(1),b(2);
  const auto pa=points(a),pb=points(b);
  set<tuple<int,int,int>> ok;
  {ifstream i("early.txt");int n,z,r;while(i>>n>>z>>r)ok.emplace(n,z,r);assert(!ok.empty());}
  struct Row {array<int,10> c;string text;bool pass=false;};
  vector<Row> rows;
  string line;
  while(getline(cin,line)){
   if(line.rfind("candidate",0)!=0)continue;
   string t;int n;stringstream in(line);Row r;
   in>>t>>t>>n>>t;assert(n==67&&t=="A");
   for(int j=0;j<6;j++)in>>r.c[j];
   in>>t;assert(t=="B");
   for(int j=6;j<10;j++)in>>r.c[j];
   assert(in);
   r.text=line;
   rows.push_back(r);
  }
  #pragma omp parallel for schedule(static)
  for(size_t j=0;j<rows.size();j++){
   auto &r=rows[j];
   int n1=36,n2=576,z1=0,z2=0;
   for(Pt p:pa){int v=value(a,r.c,p);n1+=a.leg[v];z1+=v==0;}
   for(Pt p:pb){int v=value(b,r.c,p);n2+=b.leg[v];z2+=v==0;}
   assert(n1==67&&(z2-z1)%2==0);
   r.pass=ok.contains({n2,z1,(z2-z1)/2});
  }
  for(const auto &r:rows)if(r.pass)cout<<r.text<<'\n';
  return 0;
 }
 vector<Ext> fields;
 for(int d:{1,2,3})fields.emplace_back(d);
 vector<vector<Pt>> bases;
 for(const auto &e:fields)bases.push_back(points(e));
 struct Row {array<int,10> c; array<int,6> v;};
 string line;vector<Row> rows;
 while(getline(cin,line)){
  string t;Row r;int n;stringstream in(line);
  for(int &x:r.v)in>>x;
  in>>t;assert(t==";");
  in>>t;assert(t=="candidate");
  in>>t>>n>>t;assert(n==67&&t=="A");
  for(int j=0;j<6;j++)in>>r.c[j];
  in>>t;assert(t=="B");
  for(int j=6;j<10;j++)in>>r.c[j];
  assert(in);
  rows.push_back(r);
 }
 #pragma omp parallel for schedule(dynamic)
 for(size_t i=0;i<rows.size();i++){
  const Row &r=rows[i];
  int z1=0;
  for(int d=0;d<3;d++){
   int n=(int)bases[d].size(),z=0;
   const auto &e=fields[d];
   for(Pt q:bases[d]){
    int v=value(e,r.c,q);
    n+=e.leg[v];z+=v==0;
   }
   if(!d)z1=z;
   assert(n==r.v[d]); assert((z-z1)%(d+1)==0);
   assert((d?(z-z1)/(d+1):z1)==r.v[d+3]);
  }
 }
 cout<<"direct Horner recheck "<<rows.size()<<" representatives"<<endl;
}
