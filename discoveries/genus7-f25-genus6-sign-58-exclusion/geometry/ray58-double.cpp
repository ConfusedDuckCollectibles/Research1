#define G5_LIBRARY
#define main earlier_main
#include "cover.cpp"
#undef main
#include <sstream>
#include <cstdint>
#include <set>
#include <random>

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
uint64_t mix64(uint64_t u){
 u^=u>>30;u*=0xbf58476d1ce4e5b9ULL;
 u^=u>>27;u*=0x94d049bb133111ebULL;
 return u^(u>>31);
}
struct ColumnTable{
 array<Trit,128> key{};
 array<uint64_t,128> supports{};
 size_t locate(Trit t) const {
   size_t loc=(mix64(t.one)^mix64(t.two+0x9e3779b97f4a7c15ULL))&127;
   while(supports[loc]&&(key[loc].one!=t.one||key[loc].two!=t.two))loc=(loc+1)&127;
   return loc;
 }
 void add(Trit t,int p){const auto z=locate(t);key[z]=t;supports[z]|=1ULL<<p;}
 uint64_t find(Trit t) const {return supports[locate(t)];}
};
int sparse_two(const vector<Relation>& rows,int places){
 assert(rows.size()<=64&&places<64);
 Trit cols[36]{},right[36]{};
 const size_t nr=rows.size();
 const uint64_t all=nr==64?~0ULL:((1ULL<<nr)-1);
 for(size_t q=0;q<rows.size();q++)for(int i=0;i<places;i++){
   uint64_t p=1ULL<<i;
   cols[i].set(q,(rows[q].coeff.one&p)?1:(rows[q].coeff.two&p)?2:0);
   right[i].set(q,(rows[q].logs.one&p)?1:(rows[q].logs.two&p)?2:0);
 }
 int result=0;
 for(int branch=0;branch<places;branch++) {
   const uint64_t keep=all&~(cols[branch].one|cols[branch].two);
   const Trit rhs{right[branch].one&keep,right[branch].two&keep};
   ColumnTable tab;
   Trit masked[36]{};
   for(int p=0;p<places;p++)if(p!=branch){
      masked[p]={cols[p].one&keep,cols[p].two&keep};
      tab.add(masked[p],p);tab.add(masked[p].neg(),p);
   }
   bool ok=false;
   for(int p=0;p<places&&!ok;p++)if(p!=branch){
       auto c=masked[p];
       const uint64_t others=(tab.find(rhs+c)|tab.find(rhs+c.neg()))&~(1ULL<<p);
       ok=others!=0;
   }
   result+=ok;
 }
 return result;
}



int main(int argc,char**argv){
 int stride=argc>1?stoi(argv[1]):4591;
 int maxrows=argc>2?stoi(argv[2]):420;
 assert(stride%5&&maxrows>0&&maxrows<=64);
 Ext e(1);int zet=2;while(k.power(zet,3)!=1)zet++;
 array<int,25> log{};for(int i=1;i<25;i++){int a=k.power(i,8);log[i]=a==1?0:a==zet?1:2;}
 const auto pts=points(e);
 using Box=array<unsigned char,36>;
 using Padded=array<unsigned char,48>;
 vector<Box> low(625),hi(15625);
 for(int j=0;j<36;j++){
  auto [x,y]=pts[j];
  if(pts[j]==O){for(int z=0;z<15625;z++)hi[z][j]=k.N[z/625];continue;}
  int x2=k.M[x][x],xy=k.M[x][y];
  for(int z=0;z<625;z++)low[z][j]=k.A[z%25][k.M[z/25][x]];
  for(int z=0;z<15625;z++)hi[z][j]=k.A[k.M[z%25][y]][k.A[k.M[z/25%25][x2]][k.M[z/625][xy]]];
 }
 using Seed=array<int,5>;
 struct Frame { Seed places; array<Seed,5> inverse; };
 vector<Frame> frames;
 constexpr unsigned attempts=10000;
 mt19937 rng((unsigned)stride);
 set<Seed> frames_seen;
 for(unsigned step=0;step<attempts;step++){
  Seed ix;
  for(int &i:ix)i=int(rng()%36);
  std::sort(ix.begin(),ix.end());
  if(std::adjacent_find(ix.begin(),ix.end())!=ix.end()||!frames_seen.insert(ix).second)continue;
  int mm[5][10]{};
  for(int j=0;j<5;j++){
   auto [x,y]=pts[ix[j]];
   mm[j][5+j]=1;
   if(pts[ix[j]]==O){mm[j][4]=k.N[1];continue;}
   mm[j][0]=1;mm[j][1]=x;mm[j][2]=y;mm[j][3]=k.M[x][x];mm[j][4]=k.M[x][y];
  }
  bool ok=true;
  for(int u=0;u<5;u++){
   int p=u;
   while(p<5&&!mm[p][u])p++;
   if(p==5){ok=false;break;}
   for(int j=0;j<10;j++)swap(mm[p][j],mm[u][j]);
   int v=k.inv[mm[u][u]];
   for(int &x:mm[u])x=k.M[x][v];
   for(int j=0;j<5;j++)if(j!=u){
    int v=k.N[mm[j][u]];
    for(int q=0;q<10;q++)mm[j][q]=k.A[mm[j][q]][k.M[v][mm[u][q]]];
   }
  }
  if(!ok)continue;
  Frame frame;frame.places=ix;
  for(int i=0;i<5;i++)for(int j=0;j<5;j++){assert(mm[i][j]==int(i==j));frame.inverse[i][j]=mm[i][j+5];}
  frames.push_back(frame);
 }
 using Co=array<int,10>;
 vector<Co> records;string line;
 while(getline(cin,line)){
  auto at=line.find("; ");
  if(at==string::npos)continue;
  stringstream in(line.substr(at+2));string tag;int n;
  in>>tag>>tag>>n>>tag;
  Co f;for(int i=0;i<6;i++)in>>f[i];in>>tag;for(int i=6;i<10;i++)in>>f[i];
  assert(in&&n==58);records.push_back(f);
 }
 #pragma omp parallel for schedule(dynamic,1)
 for(int z=0;z<(int)records.size();z++){
  auto f=records[z];vector<int> split;
  int w[36],neg[36];
  for(int i=0;i<36;i++){
   int d=f[5];auto [x,y]=pts[i];
   if(pts[i]!=O){
    int g=f[9];
    for(int h=4;h>=0;h--)d=k.A[k.M[d][x]][f[h]];
    for(int h=8;h>=6;h--)g=k.A[k.M[g][x]][f[h]];
    d=k.A[d][k.M[g][y]];
   }
   w[i]=k.root[d];neg[i]=w[i]<0?-1:k.N[w[i]];
   if(w[i]>0)split.push_back(i);
  }
  const int L=split.size();assert(L>=24&&L<=29);
  // Compare low values with the two roots minus the high part. Padding
  // never matches the 255 sentinel. Separately compute g only for a hit.
  vector<Padded> needsP(15625),needsN(15625);
  vector<unsigned char> init(15625);
  vector<Relation> rows;set<pair<uint64_t,uint64_t>> seen;
  for(const auto &frame:frames){
   if((int)rows.size()>=maxrows)break;
   if(any_of(frame.places.begin(),frame.places.end(),[&](int o){return w[o]<0;}))continue;
   Seed g{};
   int hop[5][5][2];
   for(int j=0;j<5;j++)for(int q=0;q<5;q++){
    auto t=k.M[frame.inverse[q][j]][w[frame.places[j]]];
    g[q]=k.A[g[q]][t];
    hop[j][q][1]=k.A[t][t];
    hop[j][q][0]=k.N[hop[j][q][1]];
   }
   for(unsigned j=0;j<32&&(int)rows.size()<maxrows;j++){
    if(j){int f=__builtin_ctz(j),gray=j^(j>>1);
      for(int q=0;q<5;q++)g[q]=k.A[g[q]][hop[f][q][1-((gray>>f)&1)]];
    }
    int h=g[2]+25*g[3]+625*g[4],ell=g[0]+25*g[1];
    auto &a=low[ell],&b=hi[h];
    auto &pp=needsP[h],&nn=needsN[h];
    if(!init[h]){
     init[h]=1;
     for(int i=0;i<36;i++){
      int c=k.N[b[i]];
      pp[i]=w[i]<0?255:k.A[w[i]][c];
      nn[i]=neg[i]<0?255:k.A[neg[i]][c];
     }
    }
    int zeros=0;
    #pragma omp simd reduction(+:zeros)
    for(int i=0;i<36;i++)zeros+=(a[i]==pp[i])|(a[i]==nn[i]);
    if(zeros!=10)continue;
    Box gv;
    int independent_zero=0;
    for(int i=0;i<36;i++){
     gv[i]=k.A[a[i]][b[i]];
     auto [x,y]=pts[i];
     int scalar=k.N[g[4]];
     if(pts[i]!=O){
      const auto linear=k.A[g[0]][k.M[x][g[1]]];
      const auto quadratic=k.M[k.M[x][x]][g[3]];
      const auto yy=k.M[y][k.A[g[2]][k.M[x][g[4]]]];
      scalar=k.A[k.A[linear][quadratic]][yy];
     }
     assert(gv[i]==scalar);
     independent_zero+=scalar==w[i]||scalar==neg[i];
    }
    assert(independent_zero==10);
    Relation r;
    for(int i=0;i<L;i++){
     int q=split[i],num=k.A[gv[q]][w[q]],den=k.A[gv[q]][neg[q]];
     if(!num)r.coeff.set(i,1);
     else if(!den)r.coeff.set(i,2);
     else r.logs.set(i,mod3(log[num]-log[den]));
    }
    auto p=make_pair(r.coeff.one,r.coeff.two);
    if((p.first||p.second)&&seen.insert(min(p,make_pair(p.second,p.first))).second)rows.push_back(r);
   }
  }
  int survivors=0,minrank=L;
  for(int branch=0;branch<L;branch++){
   uint64_t forbidden=1ULL<<branch;
   Trit piv[36]{};
   int rank=0;bool ok=true;
   for(const auto &row:rows){
    if((row.coeff.one|row.coeff.two)&forbidden)continue;
    Trit r=row.coeff;
    r.set(L,int((row.logs.one>>branch)&1)+2*int((row.logs.two>>branch)&1));
    while(true){
     uint64_t c=(r.one|r.two)&((1ULL<<L)-1);
     if(!c){ok&=!( (r.one|r.two)&(1ULL<<L));break;}
     int j=__builtin_ctzll(c);bool two=(r.two>>j)&1;
     if(!((piv[j].one|piv[j].two)&(1ULL<<j))){piv[j]=two?r.neg():r;++rank;break;}
     r=r+(two?piv[j]:piv[j].neg());
    }
    if(!ok)break;
   }
   if(!ok)continue;
   minrank=min(minrank,rank);
   vector<int> free;
   for(int j=0;j<L;j++)if(j!=branch&&!((piv[j].one|piv[j].two)&(1ULL<<j)))free.push_back(j);
   bool found=false;constexpr int target=2;
   auto dfs=[&](auto&& self,int j,int weight,Trit solution)->void {
    if(found)return;
    if(j<(int)free.size()){
     self(self,j+1,weight,solution);
     if(weight<target)for(int v:{1,2}){auto q=solution;q.set(free[j],v);self(self,j+1,weight+1,q);}
     return;
    }
    for(int q=L-1;q>=0;q--)if(q!=branch&&((piv[q].one|piv[q].two)&(1ULL<<q))){
     const auto h=piv[q];
     int rhs=int((h.one>>L)&1)+2*int((h.two>>L)&1);
     int plus=__builtin_popcountll(h.one&solution.one)+__builtin_popcountll(h.two&solution.two);
     int minus=__builtin_popcountll(h.one&solution.two)+__builtin_popcountll(h.two&solution.one);
     int val=mod3(rhs-plus+minus);weight+=val!=0;
     if(weight>target)return;
     solution.set(q,val);
    }
    found=weight==target;
   };
   dfs(dfs,0,0,Trit{});
   survivors+=found;
  }
  const int paired=sparse_two(rows,L);
  assert(paired==survivors);
  #pragma omp critical
  {
   cout<<"candidate "<<z<<" relations "<<rows.size()<<" branches "<<L<<" min-consistent-rank "<<minrank<<" survivors "<<survivors<<endl;
   cout<<"brute candidate "<<z<<" relations "<<rows.size()<<" branches "<<L<<" min-consistent-rank "<<L<<" survivors "<<paired<<endl;
  }
 }
}
