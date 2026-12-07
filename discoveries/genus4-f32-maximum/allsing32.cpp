#include <array>
#include <vector>
#include <fstream>
#include <iostream>
#include <map>
#include <tuple>
using namespace std;
using A=array<int,5>;
using J=array<A,15>;
int M[32][32],I[32];
constexpr int P=44,Q=32;
int mul(int a,int b){int c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&32)a^=37;}return c;}
int d(const A&a,const A&b){return M[a[0]][b[0]]^M[a[1]][b[1]]^M[a[2]][b[2]]^M[a[3]][b[3]]^M[a[4]][b[4]];}
int main(){
 for(int a=0;a<Q;++a)for(int b=0;b<Q;++b)if((M[a][b]=mul(a,b))==1)I[a]=b;
 vector<J> jets;J j;ifstream fi("jet32.txt");
 while(fi>>j[0][0]){for(int k=1;k<75;++k)fi>>j[k/5][k%5]; jets.push_back(j);}
 if(jets.size()!=P*P)return 1;
 ifstream f("survivors32.txt"); A c; int n; long long hits=0;
 map<pair<int,int>,int> hist;
 while(f>>n>>c[0]>>c[1]>>c[2]>>c[3]>>c[4]){
  if(n>86)continue; // irreducible genus-four candidate cannot exceed 74 image points
  if(n>74)continue;
  int sx[P]={},sy[P]={}; vector<array<int,2>> S;
  for(int i=0;i<P*P;++i){
   j=jets[i];
   bool z=d(c,j[0])==0;
   if(!z)continue;
   ++sx[i/P];++sy[i%P];
   if(d(c,j[1])||d(c,j[4]))continue;
   // Interpolate homogeneous quadratic after evaluating at slopes 1,2,3.
   // If a section and its first jet vanish, the leading scalar from local
   // equations must be divided out at each slope before interpolation.
   // Here we merely collect positions, later normalize via Python.
   S.push_back({i,0});
  }
  bool emptyX=false,emptyY=false;
  for(int i=0;i<P;++i){emptyX|=sx[i]==0;emptyY|=sy[i]==0;}
  hist[{n,int(S.size())}]++;
  if(S.empty()||S.size()>2)continue;
  // Preserve all potential certificates with the two proven empty fibers.
  ++hits;cout<<n;for(int x:c)cout<<' '<<x;for(auto p:S)cout<<' '<<p[0];cout<<'\n';
 }
 for(auto [a,b]:hist)cerr<<a.first<<' '<<a.second<<' '<<b<<'\n';
 cerr<<"hits "<<hits<<'\n';
}
