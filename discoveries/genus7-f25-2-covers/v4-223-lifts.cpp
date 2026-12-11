#include <bits/stdc++.h>
using namespace std;
// Independent method: interpolate each monic quartic from four values,
// then count rational lifts directly. Use F25=F5[w]/(w^2-3).
int A[25][25],M[25][25],I[25],N[25],RR[25];
using P=vector<int>;
int ev(P p,int x){int y=0,term=1;for(auto a:p){y=A[y][M[a][term]];term=M[term][x];}return y;}
P trim(P p){while(p.size()&&!p.back())p.pop_back();return p;}
bool cop(P a,P b){while(b.size()){while(a.size()>=b.size()){int j=a.size()-b.size(),v=M[a.back()][I[b.back()]];for(size_t i=0;i<b.size();i++)a[j+i]=A[a[j+i]][N[M[v][b[i]]]];a=trim(a);}swap(a,b);}return a.size()==1;}
bool sf(P p){P q;for(size_t i=1;i<p.size();i++)q.push_back(M[p[i]][i%5]);return cop(p,trim(q));}
struct S {array<int,25> val, lifts;P p;int twist,N;};
int main(){
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){
  A[a][b]=(a%5+b%5)%5+5*((a/5+b/5)%5);
  M[a][b]=(a%5*(b%5)+3*(a/5)*(b/5))%5+5*((a%5*(b/5)+(a/5)*(b%5))%5);
 }
 for(int a=0;a<25;a++){
  RR[M[a][a]]++;for(int b=0;b<25;b++){if(!A[a][b])N[a]=b;if(M[a][b]==1)I[a]=b;}
 }
 P coeff[4][25];
 for(int i=0;i<4;i++){
  P l{1};int d=1;
  for(int j=0;j<4;j++)if(i!=j){P t(l.size()+1);for(size_t k=0;k<l.size();k++){t[k]=A[t[k]][M[l[k]][N[j]]];t[k+1]=A[t[k+1]][l[k]];}l=t;d=M[d][A[i][N[j]]];}
  for(int& a:l)a=M[a][I[d]];
  for(int j=0;j<4;j++)assert(ev(l,j)==(i==j));
  for(int v=0;v<25;v++)for(int a:l)coeff[i][v].push_back(M[a][v]);
 }
 for(int al:{1,10}){
  P h{N[al],0,1};array<int,25> hv{};for(int x=0;x<25;x++)hv[x]=ev(h,x);
  vector<S> v;
  for(int a0=0;a0<25;a0++)for(int a1=0;a1<25;a1++)for(int a2=0;a2<25;a2++)for(int a3=0;a3<25;a3++){
   P p{0,0,0,0,1};int vals[]={a0,a1,a2,a3};
   for(int j=0;j<4;j++)for(int k=0;k<4;k++)p[k]=A[p[k]][coeff[j][vals[j]][k]];
   int a[25], plus=0;
   for(int j=0;j<25;j++){a[j]=ev(p,j);plus+=RR[M[a[j]][hv[j]]];}
   for(int t:{1,10}){
    int sum=(t==1?2+plus:50-plus);
    // 85+ is possible only if the genus-two factor has >=39 points,
    // since the other genus two has <=46 and the hyperelliptic factor <=52.
    // Keep 38 for an independently replayable equality witness at 84.
    if(sum<38||!sf(p)||!cop(p,h))continue;
    S z{};z.p=p;z.N=sum;z.twist=t;
    int vcount=RR[t];
    for(int x=0;x<25;x++){z.val[x]=M[t][a[x]];z.lifts[x]=RR[M[z.val[x]][hv[x]]];vcount+=z.lifts[x];}
    assert(sum==vcount);v.push_back(z);
   }
  }
  sort(v.begin(),v.end(),[](auto& a,auto& b){return a.N>b.N;});
  int above=0,eq=0;long long tested=0;
  for(size_t i=0;i<v.size();i++)for(size_t j=i+1;j<v.size();j++){
   auto &a=v[i];auto &b=v[j];
   if(a.N+b.N<84)break;
   tested++;
   int n=RR[a.twist]*RR[b.twist];
   for(int x=0;x<25;x++){
    if(hv[x])n+=a.lifts[x]*b.lifts[x];
    else {assert(a.val[x]&&b.val[x]);n+=RR[M[b.val[x]][I[a.val[x]]]];}
   }
   if(n>=84&&cop(a.p,b.p)){if(n==84)eq++;else above++;}
  }
  cout<<al<<" candidates "<<v.size()<<" pairs "<<tested<<" at84 "<<eq<<" at85+ "<<above<<"\n";
 }
}
