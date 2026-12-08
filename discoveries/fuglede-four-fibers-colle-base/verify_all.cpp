#include "bitsets.hpp"
#include "sym.hpp"
#include <fstream>
#include <omp.h>
#include <atomic>
using V=array<int,16>;
vector<M> linsp;
M spanplus(M l,int v){M a=l;while(l.any()){int x=l.take();l.del(x);a.add(x^v);}return a;}
void linspaces(){
 for(int a=0;a<8;a++)for(int b=a+1;b<8;b++)for(int c=b+1;c<8;c++)for(int d=c+1;d<8;d++){
   int p[4]={a,b,c,d},msk=(1<<a)|(1<<b)|(1<<c)|(1<<d);
   vector<pair<int,int>> bits;for(int r=0;r<4;r++)for(int j=p[r]+1;j<8;j++)if(!(msk>>j&1))bits.push_back({r,j});
   for(int u=0;u<(1<<bits.size());u++){
     int v[4]={1<<a,1<<b,1<<c,1<<d};
     for(unsigned h=0;h<bits.size();h++)if(u>>h&1)v[bits[h].first]|=1<<bits[h].second;
     M s;s.add(0);for(int x:v)s=spanplus(s,x);s.del(0);linsp.push_back(s);
   }
 }
 assert(linsp.size()==200787);
}
int main(){
 ifstream in("minimal-reps.txt");vector<V> pool;V v;
 while(in>>v[0]){for(int j=1;j<16;j++)in>>v[j];pool.push_back(v);}
 const int n=pool.size();
 vector<M> zero(n);
 map<Key,int> indices;
 for(int i=0;i<n;i++){
    for(int d=1;d<256;d++){int c=0;for(int x:pool[i])c+=1-2*__builtin_parity(x&d);if(!c)zero[i].add(d);}
    indices[zero[i].x]=i;
 }
 auto group=getsyms();
 vector<set<int>> O(n);
 for(int i=0;i<n;i++)for(auto&g:group){auto y=maskmap(zero[i],g);assert(indices.count(y.x));O[i].insert(indices[y.x]);}
 vector<int> roots; vector<bool> used(n);
 for(int i=0;i<n;i++)if(!used[i]){roots.push_back(i);for(int j:O[i])used[j]=true;}

 // Verify the primal affine action directly on the published sixteen points.
 M base;for(auto x:B)base.add(x);
 for(const auto &T:group){
    M image;
    for(int x:B){int v=0;for(int j=0;j<8;j++)v|=__builtin_parity(x&T[1<<j])<<j;image.add(v);}
    bool affine=false;
    for(int x:B){M tx;for(int y:B)tx.add(x^y);if(tx.x==image.x)affine=true;}
    assert(affine);
 }
 cerr<<"group "<<group.size()<<" orbits "<<roots.size()<<" and every action checked on B"<<endl;
 linspaces();
 // Signature of each common spectrum: a bitset over the 606 minimal complement types.
 const int L=(n+63)/64;
 vector<vector<U>> sig(linsp.size(),vector<U>(L));
 vector<vector<int>> opts(n);
 for(int i=0;i<n;i++)for(unsigned h=0;h<linsp.size();h++)if((zero[i]&linsp[h]).n()==15){sig[h][i/64]|=U(1)<<(i%64);opts[i].push_back(h);}
 atomic<int> failed{0};
 uint64_t cases=0, triples=0;
 #pragma omp parallel for schedule(dynamic) reduction(+:cases,triples)
 for(unsigned rank=0;rank<roots.size();rank++){
   int a=roots[rank];vector<int> second;
   for(int b=0;b<n;b++){
     // Can transport any quartet so its first member is the least orbit representative,
     // but restricting other indices isn't needed. Symmetries fixing a collapse b.
     if(b==a)continue;
     second.push_back(b);
   }
   for(int b:second){
     vector<int> pair;
     auto common=zero[a]&zero[b];
     for(int h:opts[a])if((linsp[h]&common).n()==15)pair.push_back(h);
     for(int c=b+1;c<n;c++){ if(c==a)continue;
       vector<U> reach(L);
       auto mask=zero[c];++triples;
       for(auto it=pair.rbegin();it!=pair.rend();++it){int h=*it;if((linsp[h]&mask).n()==15)
          for(int j=L-1;j>=0;j--)reach[j]|=sig[h][j];}
       // Every d, including repeated factors, lies in reach.
       for(int d=c+1;d<n;d++){if(d==a)continue;
          ++cases;if(reach[d/64]>>(d%64)&1)continue;
          if(++failed<40){
            #pragma omp critical
            {cout<<"NO LINEAR "<<a<<' '<<b<<' '<<c<<' '<<d<<endl;
             for(auto q:{a,b,c,d}){for(auto x:pool[q])cout<<x<<' ';cout<<endl;}}
          }
       }
     }
   }
   #pragma omp critical
   cerr<<"alternate root "<<rank<<" representative "<<a<<" orbit "<<O[a].size()<<" second "<<second.size()<<endl;
 }
 cout<<"triple charts "<<triples<<" tested quartets "<<cases<<" no linear "<<failed.load()<<endl;
}
