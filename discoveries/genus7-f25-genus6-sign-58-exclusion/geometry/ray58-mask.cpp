#define G5_LIBRARY
#define main earlier_main
#include "cover.cpp"
#undef main
#include <sstream>
#include <cstdint>
#include <set>
#ifdef __AVX2__
#include <immintrin.h>
#endif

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
 int maxrows=argc>2?stoi(argv[2]):420;
 assert(stride%5);
 Ext e(1);int zet=2;while(k.power(zet,3)!=1)zet++;
 array<int,25> log{};for(int i=1;i<25;i++){int a=k.power(i,8);log[i]=a==1?0:a==zet?1:2;}
 const auto pts=points(e);
 using Box=array<unsigned char,36>;
 vector<Box> low(625),hi(15625);
 for(int j=0;j<36;j++){
  auto [x,y]=pts[j];
  if(pts[j]==O){for(int z=0;z<15625;z++)hi[z][j]=k.N[z/625];continue;}
  int x2=k.M[x][x],xy=k.M[x][y];
  for(int z=0;z<625;z++)low[z][j]=k.A[z%25][k.M[z/25][x]];
  for(int z=0;z<15625;z++)hi[z][j]=k.A[k.M[z%25][y]][k.A[k.M[z/25%25][x2]][k.M[z/625][xy]]];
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
  vector<Relation> rows;set<pair<uint64_t,uint64_t>> seen;
  struct PairSupport { unsigned char left,right,ea,eb; uint32_t alive; };
  const uint32_t univ=(1U<<L)-1;
  vector<PairSupport> pairs;
  pairs.reserve(2*L*(L-1));
  for(int a=0;a<L;a++)for(int b=a+1;b<L;b++)for(int ea:{1,2})for(int eb:{1,2})
     pairs.push_back({(unsigned char)a,(unsigned char)b,(unsigned char)ea,(unsigned char)eb,univ&~((1U<<a)|(1U<<b))});
  auto constrain=[&](const Relation& rr){
     uint32_t support=rr.coeff.one|rr.coeff.two;
     const uint32_t ml[]={univ&~uint32_t(rr.logs.one|rr.logs.two),uint32_t(rr.logs.one),uint32_t(rr.logs.two)};
     int a[36];
     for(int k=0;k<L;k++)a[k]=((rr.coeff.one>>k)&1)+2*((rr.coeff.two>>k)&1);
     size_t n=0;
     for(auto p:pairs){
        const int k=(a[p.left]*p.ea+a[p.right]*p.eb)%3;
        p.alive &= support|ml[k];
        if(p.alive)pairs[n++]=p;
     }
     pairs.resize(n);
  };
  constexpr int Q5=9765625;
  using Padded=array<unsigned char,48>;
  // For a fixed high part, turn gv=w into a comparison with low only.
  // This preserves the original ordered scan, including unique constraints.
  vector<Padded> plus(15625),minus(15625);
  vector<unsigned char> initialized(15625);
  for(int j=0,t=0;j<Q5&&(int)rows.size()<maxrows&&!pairs.empty();j++,t=(t+stride)%Q5){
   auto &a=low[t%625],&b=hi[t/625];
   auto &pp=plus[t/625], &nn=minus[t/625];
   if(!initialized[t/625]) {
    initialized[t/625]=1;
    for(int i=0;i<36;i++){
     pp[i]=w[i]<0?255:k.A[w[i]][k.N[b[i]]];
     nn[i]=neg[i]<0?255:k.A[neg[i]][k.N[b[i]]];
    }
   }
   int zeros=0;
#ifdef __AVX2__
   const auto x=_mm256_loadu_si256((const __m256i*)a.data());
   const auto vplus=_mm256_loadu_si256((const __m256i*)pp.data());
   const auto n=_mm256_loadu_si256((const __m256i*)nn.data());
   const auto mask=_mm256_movemask_epi8(_mm256_or_si256(_mm256_cmpeq_epi8(x,vplus),_mm256_cmpeq_epi8(x,n)));
   zeros=__builtin_popcount((unsigned)mask);
   if(zeros>10 || zeros<6)continue;
   for(int i=32;i<36;i++)zeros+=(a[i]==pp[i])|(a[i]==nn[i]);
#else
   #pragma omp simd reduction(+:zeros)
   for(int i=0;i<36;i++)zeros+=(a[i]==pp[i])|(a[i]==nn[i]);
#endif
   if(zeros!=10)continue;
   Box gv;
   int scalar_count=0;
   for(int i=0;i<36;i++){
    gv[i]=k.A[a[i]][b[i]];
    scalar_count+=gv[i]==w[i]||gv[i]==neg[i];
   }
   assert(scalar_count==10);
   Relation r;
   for(int i=0;i<L;i++){
    int q=split[i],num=k.A[gv[q]][w[q]],den=k.A[gv[q]][neg[q]];
    if(!num)r.coeff.set(i,1);
    else if(!den)r.coeff.set(i,2);
    else r.logs.set(i,mod3(log[num]-log[den]));
   }
   auto p=make_pair(r.coeff.one,r.coeff.two);
   if((p.first||p.second)&&seen.insert(min(p,make_pair(p.second,p.first))).second){rows.push_back(r);constrain(r);}
  }
  uint32_t alive=0;
  for(auto p:pairs)alive|=p.alive;
  int survivors=__builtin_popcount(alive),minrank=0;
  #pragma omp critical
  {
   cout<<"candidate "<<z<<" relations "<<rows.size()<<" branches "<<L<<" min-consistent-rank "<<minrank<<" survivors "<<survivors<<endl;
  }
 }
}
