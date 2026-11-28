#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <tuple>
#include <vector>
using namespace std;
constexpr int p=17,R=8, Max=26, Bad=30;
int md(int v){return (v%17+17)%17;}
int inv(int a){for(int t=1;t<17;t++)if(md(a*t)==1)return t;throw "inverse";}
int pw(int x,int k){int v=1;while(k--)v=v*x%17;return v;}
struct Profile { array<int,6> a; array<int,17> g; int q; };
using V=vector<Profile>;
struct Axis { array<array<array<V,17>,17>,17> opt; int min4[17],min3[17][17],min2[17][17][17]; };
struct Model {
 array<int,R> T,W; array<Axis,R> ax;
 int n4[R],n3[R],n2[R]; array<const Profile*,R> pick;
 long nQuart=0,nCub=0,nQuad=0,nVar=0,nL=0,nC=0,nGood=0;
 template<int K> array<array<int,K>,R-K> lag(const array<int,R>& ord){
  array<array<int,K>,R-K>L{};for(int i=K;i<R;i++)for(int j=0;j<K;j++){
   const int s=T[ord[i]], x=T[ord[j]];int c=1;
   for(int l=0;l<K;l++)if(l!=j){const int y=T[ord[l]];c=md(c*md(s-y)*inv(md(x-y)));}
   L[i-K][j]=c;
  }return L;
 }
 template<int K> void join(const int blocked[R][17],int field[R],const auto& next){
  int best[R];array<int,R> ord{};iota(ord.begin(),ord.end(),0);
  int b0=0;int sizes[R]{};
  for(int i=0;i<R;i++){best[i]=*min_element(blocked[i],blocked[i]+17);b0+=best[i];}
  if(b0>Max)return;
  for(int i=0;i<R;i++)for(int a=0;a<17;a++)sizes[i]+=blocked[i][a]+b0-best[i]<=Max;
  sort(ord.begin(),ord.end(),[&](int i,int j){return sizes[i]<sizes[j];});
  auto L=lag<K>(ord);
  array<int,R-K> S{};
  auto go=[&](auto&&self,int k,int cost,const array<int,R-K>& ps)->void{
   if(k==K){
    int q=cost;
    for(int j=K;j<R;j++){const int i=ord[j],a=ps[j-K];field[i]=a;q+=blocked[i][a]-best[i];if(q>Max)return;}
    next(q);return;
   }
   const int i=ord[k];
   for(int a=0;a<p;a++)if(int c=cost+blocked[i][a]-best[i];c<=Max){
    field[i]=a;array<int,R-K> cur;
    for(int j=0;j<R-K;j++)cur[j]=(ps[j]+L[j][k]*a)%17;
    self(self,k+1,c,cur);
   }
  };go(go,0,b0,S);
 }
 void choose(const int bmin){
  const V* opt[R];int tail[R+1]{};for(int i=R-1;i>=0;i--){opt[i]=&ax[i].opt[n4[i]][n3[i]][n2[i]];tail[i]=tail[i+1]+ax[i].min2[n4[i]][n3[i]][n2[i]];}
  if(tail[0]!=bmin)throw "join cost mismatch";
  auto go=[&](auto&&self,int i,int q,int s1,int t1,int c0)->void{
   if(i<R){for(const auto &f:*opt[i])if(q+f.q+tail[i+1]<=Max){
    pick[i]=&f;self(self,i+1,q+f.q,(s1+f.a[1])%p,(t1+f.a[1]*T[i])%p,(c0+f.a[0])%p);
   }return;}
   if(q!=Max)return;nVar++;if(s1||t1)return;nL++;if(c0!=28%17)return;nC++;
   int n=0;
   for(int x=0;x<p;x++)for(int y=0;y<p;y++){
    int v=-28;for(int i=0;i<R;i++)v+=pick[i]->g[md(y-T[i]*x)];
    if(v!=0&&v!=17)return;n+=v/17;
   }
   if(n!=68)throw "wrong mass";
   nGood++;
   cout<<" witness:";for(int i=0;i<R;i++){cout<<" [";for(int u:pick[i]->a)cout<<u<<',';cout<<']';}cout<<'\n';
  };
  go(go,0,0,0,0,0);
 }
 void run(){
  for(int a=0;a<p;a++)for(int b=0;b<p;b++)for(int c=0;c<p;c++){
   int minq=0;
   for(int i=0;i<R;i++){const int t=T[i];n4[i]=(a+b*t+c*t*t)%17;minq+=ax[i].min4[n4[i]];}
   if(minq>Max)continue;nQuart++;
   int B[R][17];for(int i=0;i<R;i++)copy_n(ax[i].min3[n4[i]],17,B[i]);
   join<4>(B,n3,[&](int){nCub++;
    int C[R][17];for(int i=0;i<R;i++)copy_n(ax[i].min2[n4[i]][n3[i]],17,C[i]);
    join<5>(C,n2,[&](int m){nQuad++;choose(m);});
   });
  }
 }
};

array<V,2> base(){
 array<V,2> M;
 for(int cl=0;cl<2;cl++){
  int lead=cl?3:1;int x2[17],x3[17],x4[17],x6[17];
  for(int t=0;t<p;t++){x2[t]=pw(t,2);x3[t]=pw(t,3);x4[t]=pw(t,4);x6[t]=pw(t,6);}
  for(int a=0;a<p;a++)for(int b=0;b<p;b++)for(int c=0;c<p;c++)for(int d=0;d<p;d++)for(int e=0;e<p;e++){
   Profile f;f.a={a,b,c,d,e,0};int sum=0,q=0;
   for(int t=0;t<p;t++){
    int g=(a+b*t+c*x2[t]+d*x3[t]+e*x4[t]+lead*x6[t])%17;
    if(g>12){sum=-1;break;}f.g[t]=g;sum+=g;q+=(g-4)*(g-4);
   }
   if(sum!=68)continue;
   if(q%34)throw "variance scale";f.q=q/34;M[cl].push_back(f);
  }
 }
 return M;
}
int main(int argc,char**argv){
 auto local=base();if(local[0].size()!=613||local[1].size()!=643)cout<<"local sizes "<<local[0].size()<<' '<<local[1].size()<<'\n';
 array<array<int,R>,3> TT={{{0,4,8,9,10,11,14,16},{0,1,6,7,8,11,13,16},{0,3,6,7,8,9,11,16}}};
 for(int si=0;si<3;si++)for(int ph:{1,3}){
  if(argc>1&&2*si+(ph==3)!=atoi(argv[1]))continue;
  auto M=new Model();M->T=TT[si];
  for(int i=0;i<R;i++){
   int w=1;for(int t:M->T)if(t!=M->T[i])w=md(w*(M->T[i]-t));w=inv(w);M->W[i]=w;
   auto &ax=M->ax[i];
   for(int a=0;a<p;a++){ax.min4[a]=Bad;for(int b=0;b<p;b++){ax.min3[a][b]=Bad;for(int c=0;c<p;c++)ax.min2[a][b][c]=Bad;}}
   const int A=ph*w%p;int ci=-1,root=0;
   for(int cl=0;cl<2;cl++)for(int x=1;x<p;x++)if((cl?3:1)*pw(x,6)%p==A){if(ci<0){ci=cl;root=x;}}
   if(ci<0)throw "leading phase";
   for(auto const &x:local[ci]){
    Profile f;for(int k=0;k<6;k++)f.a[k]=x.a[k]*pw(root,k)%p;
    for(int t=0;t<p;t++)f.g[t]=x.g[t*root%p];f.q=x.q;
    const int a=f.a[4]*inv(w)%p,b=f.a[3]*inv(w)%p,c=f.a[2]*inv(w)%p;
    ax.min4[a]=min(ax.min4[a],f.q);ax.min3[a][b]=min(ax.min3[a][b],f.q);ax.min2[a][b][c]=min(ax.min2[a][b][c],f.q);ax.opt[a][b][c].push_back(f);
   }
  }
  M->run();cout<<"sector "<<si<<' '<<ph<<" quartic "<<M->nQuart<<" cubic "<<M->nCub<<" quadratic "<<M->nQuad<<" variance "<<M->nVar<<" linear "<<M->nL<<" constant "<<M->nC<<" valid "<<M->nGood<<endl;delete M;
 }
}
