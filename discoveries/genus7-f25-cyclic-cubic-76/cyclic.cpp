#include <bits/stdc++.h>
#include <omp.h>
using namespace std;using U=uint64_t;
const U All=(U(1)<<36)-1;
struct V{U a,b;};
V operator+(V x,V y){auto r=All^(x.a|x.b),s=All^(y.a|y.b);return {r&y.a|x.a&s|x.b&y.b,r&y.b|x.b&s|x.a&y.a};}
V operator-(V x){return {x.b,x.a};}
struct G{int a;V v;};
G J[36][36];vector<pair<int,V>> roots[36];
G join(G x,G y){auto g=J[x.a][y.a];return {g.a,x.v+y.v+g.v};}
int main(int argc,char**argv){
 ifstream in("cyclic.in");int C,eta,cube,omega;in>>C>>eta>>cube>>omega;
 array<pair<int,int>,36>E;for(auto&[x,y]:E)in>>x>>y;
 for(auto&r:J)for(auto&x:r)in>>x.a>>x.v.a>>x.v.b;
 for(int l=0;l<36;l++){auto a=J[l][l];auto b=J[a.a][l];roots[b.a].push_back({l,-(a.v+b.v)});}
 vector<G>P[2];for(int d=2;d<=3;d++){
  int k;in>>k;assert(k==(d==2?270:5280));P[d-2].resize(k);
  for(auto &q:P[d-2]){in>>q.a>>q.v.a>>q.v.b;int a;for(int i=0;i<2*d;i++)in>>a;}
 }
 assert(in.good());
 long long done[2][2]{}, hits[2][2]{}; int maxn[2][2]{}; array<int,8> mark[2][2]{};
 auto test=[&](int r,int e,int i,int j,int k,int b,G g,U branch){
  int nr=0;
  assert(__builtin_popcountll(branch)==r);
  for(auto [l,z]:roots[g.a]){
   int nn[3]{};
   if(argc==1){
    auto v=g.v+z;U S=All^branch;
    U zz[3]={S&(~(v.a|v.b)),S&v.a,S&v.b};
    for(int t=0;t<3;t++)nn[t]=__builtin_popcountll(zz[t]);
   }else{
    for(int i=0;i<36;i++)if(!(branch>>i&1)){
     int a=(g.v.a>>i&1)+2*(g.v.b>>i&1);
     int b=(z.a>>i&1)+2*(z.b>>i&1);
     nn[(a+b)%3]++;
    }
   }
   for(int tw=0;tw<3;tw++){
    int s=3*nn[tw]+r;
    if(s>=70){
     #pragma omp critical
     {int &m=maxn[r==4][e];if(s>m){m=s;mark[r==4][e]={r,e,i,j,k,b,l,tw};}}
    }
   }
  }
  return nr;
 };
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<(int)P[0].size();i++)for(int j=0;j<(int)P[1].size();j++)for(int e=0;e<2;e++){
  auto b=P[1][j];if(e)b=join(b,b);auto g=join(P[0][i],b);
  if(roots[g.a].empty())continue;
  auto a=test(1,e,i,j,-1,-1,g,1);
  #pragma omp atomic
  done[0][e]++;
  #pragma omp atomic
  hits[0][e]+=a;
 }
 #pragma omp parallel for schedule(dynamic)
 for(int i=1;i<36;i++)for(int j=i+1;j<36;j++)for(int k=j+1;k<36;k++)for(int e=0;e<2;e++){
  G a{i,{}},b{j,{}},c{k,{}};if(e)a=join(a,a),b=join(b,b),c=join(c,c);auto z=join(join(a,b),c);
  for(int d=0;d<(int)P[0].size();d++){
   auto g=join(z,P[0][d]);if(roots[g.a].empty())continue;
   auto a=test(4,e,i,j,k,d,g,1|(U(1)<<i)|(U(1)<<j)|(U(1)<<k));
   #pragma omp atomic
   done[1][e]++;
   #pragma omp atomic
   hits[1][e]+=a;
  }
 }
 for(int i=0;i<2;i++)for(int j=0;j<2;j++){cout<<"max "<<i<<' '<<j<<' '<<done[i][j]<<' '<<maxn[i][j]<<endl;cout<<"hit ";for(int z:mark[i][j])cout<<z<<' ';cout<<endl;}
}
