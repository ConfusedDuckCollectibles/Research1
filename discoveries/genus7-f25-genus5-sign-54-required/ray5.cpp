#define G5_LIBRARY
#include "cover5.cpp"

int mod3(int x){return (x%3+3)%3;}
struct Trit {
 uint64_t one=0,two=0;
 void set(int j,int value){if(value==1)one|=1ULL<<j;else if(value==2)two|=1ULL<<j;}
 Trit neg()const{return {two,one};}
 Trit operator+(Trit b)const{
  uint64_t z0=~(one|two),w0=~(b.one|b.two);
  return {(one&w0)|(z0&b.one)|(two&b.two),(two&w0)|(z0&b.two)|(one&b.one)};
 }
};
struct Relation {Trit coeff,logs;};

int main(int argc,char**argv){
 int stride=argc>1?stoi(argv[1]):4591;
 int maxrows=argc>2?stoi(argv[2]):240;assert(stride%5!=0);
 Ext e(1);int ns=2,zet=2;while(k.chi[ns]!=-1)ns++;while(k.power(zet,3)!=1)zet++;
 array<int,25> log{};for(int i=1;i<25;i++){int a=k.power(i,8);log[i]=a==1?0:a==zet?1:2;}
 auto points0=points(e);
 array<Pt,2> pp{O,Pt{4,0}};
 array<vector<array<unsigned char,36>>,2> g;
 array<vector<R8>,2> mats;
 for(int id=0;id<2;id++){
  auto p=pp[id];mats[id]=basis(p,e);
  g[id].resize(Q4);
  #pragma omp parallel for
  for(int i=0;i<Q4;i++){
   auto v=co(i,0);for(int j=0;j<36;j++){
    auto& rr=mats[id][j];
    int x;
    if(points0[j]==O)x=id?v[2]:v[3];
    else if(points0[j]==p)x=v[3];
    else x=k.A[v[0]][k.A[k.M[v[1]][rr[1]]][k.A[k.M[v[2]][rr[2]]][k.M[v[3]][rr[id?7:3]]]]];
    g[id][i][j]=x;
   }
  }
 }
 vector<array<int,11>> records;array<int,11> rec;
 while(cin>>rec[0]>>rec[1]>>rec[2]>>rec[3]>>rec[4]>>rec[5]>>rec[6]>>rec[7]>>rec[8]>>rec[9]>>rec[10])records.push_back(rec);
 #pragma omp parallel for schedule(dynamic,1)
 for(int windex=0;windex<(int)records.size();windex++){
  auto& rr=records[windex];
  auto [id,m,n,s,n1,n2,n3,z1,z2,z3,count]=rr;
  assert((n1-54)%3==0);
  int target=(n1-54)/3;
  vector<int> split;int w[36],neg[36];
  auto f=co(m,n);
  for(int i=0;i<36;i++){
   int d=ev(mats[id][i],f,e);
   if(id&&points0[i]==pp[id])d=k.M[d][k.inv[3]]; // frame y/(x+1) at P: its square has leading coefficient 3 times 1/(x+1).
   w[i]=k.root[k.M[s?ns:1][d]];
   neg[i]=w[i]<0?-1:k.N[w[i]];
   if(w[i]>0)split.push_back(i);
  }
  int L=split.size();assert(2*L+z1==n1);
  vector<Relation> rows;
  set<pair<uint64_t,uint64_t>> seen;
  for(int j=0,t=0;j<Q4&&(int)rows.size()<maxrows;j++,t=(t+stride)%Q4){
   auto& gv=g[id][t];int zeros=0;
   for(int i=0;i<36;i++)zeros+=(gv[i]==w[i]||gv[i]==neg[i]);
   if(zeros!=8)continue;
   Relation r;
   for(int i=0;i<L;i++){
    int q=split[i],num=k.A[gv[q]][w[q]],den=k.A[gv[q]][neg[q]];
    if(!num)r.coeff.set(i,1);
    else if(!den)r.coeff.set(i,2);
    else r.logs.set(i,mod3(log[num]-log[den]));
   }
   auto a=make_pair(r.coeff.one,r.coeff.two);
   if(a.first==0&&a.second==0)continue;
   if(seen.insert(min(a,make_pair(a.second,a.first))).second)rows.push_back(r);
  }
  int unknown=0, compatible=0,total=0;
  for(int a=0;a<L;a++)for(int b=a+1;b<L;b++){
   total++;
   uint64_t forbidden=(1ULL<<a)|(1ULL<<b);
   if(target<=1){
    uint64_t full=((1ULL<<L)-1)&~forbidden;
    uint64_t pp[2]{full,full},nn[2]{full,full};
    bool alive[2]{true,true};
    for(const auto& row:rows){
     if((row.coeff.one|row.coeff.two)&forbidden)continue;
     int f0=int((row.logs.one>>a)&1)+2*int((row.logs.two>>a)&1);
     int f1=int((row.logs.one>>b)&1)+2*int((row.logs.two>>b)&1);
     uint64_t mask[3]{full&~(row.coeff.one|row.coeff.two),row.coeff.one,row.coeff.two};
     for(int v=0;v<2;v++){
      int rhs=mod3(f0+(v+1)*f1);
      if(target==0)alive[v]&=rhs==0;
      else{pp[v]&=mask[rhs];nn[v]&=mask[mod3(-rhs)];}
     }
     if(target==0?(!alive[0]&&!alive[1]):!(pp[0]|nn[0]|pp[1]|nn[1]))break;
    }
    for(int v=0;v<2;v++)compatible+=target==0?alive[v]:bool(pp[v]|nn[v]);
    continue;
   }
   Trit piv[34]{};int rank0=0;bool ok1=true,ok2=true;
   for(const auto& row:rows){
    if((row.coeff.one|row.coeff.two)&forbidden)continue;
    Trit r=row.coeff;
    for(int k=0;k<2;k++){
     int j=k?b:a;
     r.set(L+k,int((row.logs.one>>j)&1)+2*int((row.logs.two>>j)&1));
    }
    while(true){
     uint64_t c=(r.one|r.two)&((1ULL<<L)-1);
     if(!c){
      int e0=int((r.one>>L)&1)+2*int((r.two>>L)&1);
      int e1=int((r.one>>(L+1))&1)+2*int((r.two>>(L+1))&1);
      ok1&=mod3(e0+e1)==0;ok2&=mod3(e0+2*e1)==0;
      break;
     }
     int j=__builtin_ctzll(c);bool two=(r.two>>j)&1;
     if(!((piv[j].one|piv[j].two)&(1ULL<<j))){
      piv[j]=two?r.neg():r;rank0++;break;
     }
     r=r+(two?piv[j]:piv[j].neg());
    }
    if(rank0==L-2||(!ok1&&!ok2))break;
   }
   vector<int> free;
   for(int q=0;q<L;q++)if(!((forbidden>>q)&1) && !(piv[q].one|piv[q].two))free.push_back(q);
   assert((int)free.size()==L-2-rank0);
   for(int v=1;v<=2;v++){
    if(v==1?!ok1:!ok2)continue;
    bool found=false;
    auto solve=[&](auto&& self,int j,int weight,Trit solution)->void{
     if(found)return;
     if(j<(int)free.size()){
      self(self,j+1,weight,solution);
      if(weight<target)for(int value:{1,2}){auto z=solution;z.set(free[j],value);self(self,j+1,weight+1,z);}
      return;
     }
     for(int q=L-1;q>=0;q--)if(!((forbidden>>q)&1)&&(piv[q].one|piv[q].two)){
      const auto h=piv[q];
      int f0=int((h.one>>L)&1)+2*int((h.two>>L)&1);
      int f1=int((h.one>>(L+1))&1)+2*int((h.two>>(L+1))&1);
      int plus=__builtin_popcountll(h.one&solution.one)+__builtin_popcountll(h.two&solution.two);
      int minus=__builtin_popcountll(h.one&solution.two)+__builtin_popcountll(h.two&solution.one);
      int val=mod3(f0+v*f1-plus+minus);
      weight+=val!=0;
      if(weight>target)return;
      solution.set(q,val);
     }
     found=weight==target;
    };
    solve(solve,0,0,Trit{});
    compatible+=found;
   }
  }
  #pragma omp critical
  cout<<id<<' '<<m<<' '<<n<<' '<<n1<<' '<<rows.size()<<' '<<total<<' '<<unknown<<' '<<compatible<<'\n';
 }
}
