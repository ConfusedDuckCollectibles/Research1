#include <bits/stdc++.h>
using namespace std;
using b9=bitset<512>;
using C=array<int,16>;
mt19937_64 rng(5776234929873ULL);
const int B[16]={0,27,39,57,77,84,107,119,139,152,172,186,206,223,232,252};
template<unsigned N> bitset<N> zeros(array<int,N> w){
 for(unsigned b=1;b<N;b<<=1)for(unsigned i=0;i<N;i+=2*b)for(unsigned j=i;j<i+b;j++){int a=w[j], c=w[j+b];w[j]=a+c;w[j+b]=a-c;}
 bitset<N> z;for(unsigned i=1;i<N;i++)if(!w[i])z.set(i);return z;
}
// Simpler independently scoped subgroup finder: new pivots higher than
// all previous coordinates, check each coset against the original mask.
bool subgroup(const b9& z,int span[16],int n=1,int lim=1){
 if(n==16)return true;
 for(int a=z._Find_next(lim-1);a<512;a=z._Find_next(a)){
  bool ok=true;
  for(int k=0;k<n;k++){int v=a^span[k]; if(v<a||!z[v]){ok=false;break;}span[k+n]=v;}
  if(ok&&subgroup(z,span,n*2,1<<(32-__builtin_clz((unsigned)a))))return true;
 }
 return false;
}
struct Base {
 b9 shift[512], diff; vector<int> pivot[512];
 array<int,32>A; C c{};
 uint64_t nodes=0; int limit=0;
 Base(array<int,32> a):A(a){
  for(int x:A)for(int y:A)diff.set(x^y);
  for(int x=0;x<512;x++)for(int a:A)shift[x].set(a^x);
  for(int p=0;p<512;p++)for(int a:A)if(!diff[p^a])pivot[p].push_back(p^a);
  for(int p=0;p<512;p++)shuffle(pivot[p].begin(),pivot[p].end(),rng);
 }
 template<class F> bool enumerate(b9 used,int d,F &visit){
  if(d==16){assert(used.all());visit(c);return true;}
  if(++nodes>limit)return false;
  vector<int> best,opts; unsigned bs=33;
  b9 free=~used;
  for(int k=511;k>=0;k--)if(free[k]){
   opts.clear();for(int x:pivot[k])if((used&shift[x]).none())opts.push_back(x);
   if(opts.empty())return true;
   if(opts.size()<bs){bs=opts.size();best=opts;if(bs==1)break;}
  }
  for(int x:best){c[d]=x;if(!enumerate(used|shift[x],d+1,visit))return false;}
  return true;
 }

};
int main(){
 int idx=0,os=0;
 while(cin>>idx>>os){
  array<int,32> a{};
  for(int x=0;x<32;x++){
   int out=B[x&15]&15;
   if(x&16)for(int i=0;i<4;i++)if((x>>i)&1)out^=(idx>>(4*i))&15;
   a[x]=16*x+out;
  }
  Base base(a);
  vector<int> periods;
  for(int x=1;x<512;x++)if(base.shift[0]==base.shift[x])periods.push_back(x);
  if(!periods.empty()){assert(idx==0);cout<<"product "<<os<<endl;continue;}
  array<int,512> fa{};for(int x:a)fa[x]=1;
  auto force=~zeros<512>(fa);force.reset(0);
  int universal[16]={};
  if(subgroup(force,universal)){
   cout<<"universal "<<idx<<' '<<os;
   for(int a:universal)cout<<' '<<a;
   cout<<endl;
   continue;
  }
  uint64_t cnt=0; unordered_map<b9,C> covers;
  auto add=[&](const C& c){
   array<int,512> f={};for(int x:c)f[x]=1;
   b9 z;for(int u=1;u<512;u++){int q=0;for(int x:c)q+=popcount(static_cast<unsigned>(u&x))&1;if(q==8)z.set(u);}assert((z&force)==force);
   covers.try_emplace(z,c);cnt++;
  };
  base.limit=26000000;bool complete=base.enumerate(base.shift[0],1,add);
  if(!complete){cerr<<"INCOMPLETE "<<idx<<endl;return 2;}
  vector<b9> all,pool;
  for(auto&[z,c]:covers)all.push_back(z);
  sort(all.begin(),all.end(),[](auto& a,auto& b){return a.count()<b.count();});
  for(auto& z:all){
   if(!any_of(pool.begin(),pool.end(),[&](auto& p){return (p&z)==p;}))pool.push_back(z);
  }
  cout<<"enumerated "<<idx<<' '<<os<<' '<<cnt<<' '<<covers.size()<<' '<<pool.size()<<endl;

  b9 meet; meet.set();
  for(auto& z:pool)meet &= z;
  assert(meet==force);
  const int m=pool.size(), words=(m+63)/64;
  vector<vector<uint64_t>> containing(512,vector<uint64_t>(words));
  for(int i=0;i<m;i++)for(int v=pool[i]._Find_first();v<512;v=pool[i]._Find_next(v))containing[v][i/64]|=1ULL<<(i%64);
  uint64_t count=0;
  for(int i=0;i<m;i++){
   vector<uint64_t> todo(words,0);
   for(int j=i;j<m;j++)todo[j/64]|=1ULL<<(j%64);
   int missing=m-i, span[16]={};
   vector<uint64_t> state[5];
   for(auto& a:state)a.resize(words);
   state[0]=todo;
   auto walk=[&](auto&& self,int depth,int lo)->void{
    int n=1<<depth;
    for(int x=pool[i]._Find_next(lo-1);x<512&&missing;x=pool[i]._Find_next(x)){
     bool ok=true;
     for(int k=0;k<n;k++){
      int v=x^span[k];
      if(v<x||!pool[i][v]){ok=false;break;}
      span[n+k]=v;
     }
     if(!ok)continue;
     int covered=0;
     for(int w=i/64;w<words;w++){
      uint64_t avail=state[depth][w]&todo[w];
      for(int k=0;k<n&&avail;k++)avail&=containing[span[n+k]][w];
      state[depth+1][w]=avail;
      covered+=popcount(avail);
     }
     if(!covered)continue;
     if(n==8){
      missing-=covered;
      for(int w=i/64;w<words;w++)todo[w]&=~state[depth+1][w];
     }else self(self,depth+1,1<<(32-__builtin_clz((unsigned)x)));
    }
   };
   walk(walk,0,1);
   if(missing){cerr<<"MISSING "<<idx<<' '<<i<<' '<<missing<<endl;return 3;}
   count+=m-i;
  }
  cout<<"allpairs "<<idx<<' '<<count<<endl;

 }
}
