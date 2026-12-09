#define main earlier_main
#include "cover.cpp"
#undef main
#include <sstream>
#include <cstdint>

int value(const Ext &e, const array<int,10>& c, Pt p){
 if(p==O) return c[5];
 auto [x,y]=p;
 int a=c[5],b=c[9];
 for(int k=4;k>=0;k--)a=e.add(e.mul(a,x),c[k]);
 for(int k=8;k>=6;k--)b=e.add(e.mul(b,x),c[k]);
 return e.add(a,e.mul(y,b));
}

using Packed=uint32_t;
Packed pack(int x){return (x%25)|((x/25%25)<<8)|((x/625)<<16);}
int unpack(Packed x){return (x&255)+25*((x>>8)&255)+625*(x>>16);}
Packed add_at(Packed a,Packed b){
 return k.A[a&255][b&255]|(k.A[(a>>8)&255][(b>>8)&255]<<8)|(k.A[a>>16][b>>16]<<16);
}
Packed add_base(Packed a,int b){return (a&~255U)|k.A[a&255][b];}
struct Multiply {
 array<Packed,25> a{},b{},c{};
 Multiply(const Ext& e,int x){
   for(int j=0;j<25;j++){
    a[j]=pack(e.mul(x,j));
    if(e.n>1)b[j]=pack(e.mul(x,25*j));
    if(e.n>2)c[j]=pack(e.mul(x,625*j));
   }
 }
 Packed operator()(Packed x)const{
    return add_at(add_at(a[x&255],b[(x>>8)&255]),c[x>>16]);
 }
};
struct EvalAt{
 Multiply x,y;
 bool paired;
 EvalAt(const Ext& e,Pt p):x(e,p.first),y(e,p.second),paired(p.second!=0){}
 pair<int,int> horner_pair(const array<int,10>& c)const{
    Packed a=c[5];
    for(int j=4;j>=0;j--)a=add_base(x(a),c[j]);
    if(!paired)return {unpack(a),-1};
    Packed b=c[9];
    for(int j=8;j>=6;j--)b=add_base(x(b),c[j]);
    const Packed p=y(b),q=k.N[p&255]|(k.N[(p>>8)&255]<<8)|(k.N[p>>16]<<16);
    return {unpack(add_at(a,p)),unpack(add_at(a,q))};
 }
};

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
   in>>t>>t>>n>>t;assert(n==58&&t=="A");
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
   assert(n1==58&&(z2-z1)%2==0);
   r.pass=ok.contains({n2,z1,(z2-z1)/2});
  }
  for(const auto &r:rows)if(r.pass)cout<<r.text<<'\n';
  return 0;
 }
 vector<Ext> fields;
 for(int d:{1,2,3})fields.emplace_back(d);
 vector<vector<EvalAt>> bases;
 vector<int> nb;
 for(const auto &e:fields){
   bases.emplace_back();
   auto& target=bases.back();
   auto p=points(e); nb.push_back(p.size());
   assert(p.front()==O);
   for(size_t j=1;j<p.size();j++){
    auto q=p[j];
    target.emplace_back(e,q);
    if(q.second){assert(j+1<p.size()&&p[j+1]==Pt(q.first,e.neg[q.second]));j++;}
    for(int k0=0;k0<10;k0++){
     array<int,10> c{};
     c[k0]=1+(7*k0+13*q.first+3*q.second)%24;
     auto [v,w]=target.back().horner_pair(c);
     assert(v==value(e,c,q));
     assert(w==(q.second?value(e,c,p[j]):-1));
    }
   }
 }
 assert((nb==vector<int>{36,576,15876}));
 struct Row {array<int,10> c; array<int,6> v;};
 string line;vector<Row> rows;
 while(getline(cin,line)){
  string t;Row r;int n;stringstream in(line);
  for(int &x:r.v)in>>x;
  in>>t;assert(t==";");
  in>>t;assert(t=="candidate");
  in>>t>>n>>t;assert(n==58&&t=="A");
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
   const auto &e=fields[d];
   int n=nb[d]+e.leg[r.c[5]],z=(r.c[5]==0);
   for(const auto& q:bases[d]){
    auto [v,w]=q.horner_pair(r.c);
    n+=e.leg[v];z+=v==0;
    if(w>=0){n+=e.leg[w];z+=w==0;}
   }
   if(!d)z1=z;
   assert(n==r.v[d]); assert((z-z1)%(d+1)==0);
   assert((d?(z-z1)/(d+1):z1)==r.v[d+3]);
  }
 }
 cout<<"direct Horner recheck "<<rows.size()<<" representatives"<<endl;
}
