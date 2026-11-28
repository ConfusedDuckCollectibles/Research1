#include <array>
#include <vector>
#include <algorithm>
#include <iostream>
#include <numeric>
#include <functional>
#include <tuple>
using namespace std;
int md(int x){x%=17;return x<0?x+17:x;}
int adj(int x){return x>=17?x-17:x;}
int sq(int x){return x*x;}
int pw(int x,int e){int y=1; for(;e;e--) y=md(y*x); return y;}
int iv[17], tab[17][17][17], used[6], val[6], bcoef[6], gvec[6][17], minD[6][17], ord[6], shift[6][17][17];
struct Item { int d, k, lift; };
vector<Item> C[17][17][17];
const int masks[10][6]={{0,1,2,3,4,5},{0,1,2,3,4,6},{0,1,2,4,5,6},{0,1,2,3,4,7},{0,1,2,4,5,7},{0,1,3,4,5,7},{0,1,2,3,4,8},{0,1,2,4,6,8},{0,1,2,3,5,9},{0,3,4,5,6,9}};
int main(){
 for(int x=1;x<17;x++)iv[x]=pw(x,15);
 for(int a=1;a<17;a++)for(int b=0;b<17;b++)for(int c=0;c<17;c++)for(int d=0;d<17;d++){
  int s=0,k=0, zero=0;for(int x=0;x<17;x++){int v=md(a*sq(sq(x))+b*sq(x)+c*x+d);s+=v;k+=sq(v-9);if(!v)zero|=1<<x;}
  if(s>153||(153-s)%17)continue;int needed=(153-s)/17; k-=17*needed;
  if(k>544)continue; for(int h=zero;;h=(h-1)&zero){if(__builtin_popcount((unsigned)h)==needed)C[a][b][c].push_back({d,k,h});if(!h)break;}
 }
 for(auto& A:C)for(auto& B:A)for(auto& D:B)sort(D.begin(),D.end(),[](Item a,Item b){return a.k<b.k;});
 for(int m=9;m<10;m++)for(int h=0;h<4;h++){
  auto S=masks[m];int lam=pw(3,h),W[6],A[6];for(int i=0;i<6;i++){int e=1;for(int j=0;j<6;j++)if(j!=i)e=md(e*(S[i]-S[j]));W[i]=iv[e];A[i]=md(W[i]*lam);}
  int mC[6][17]; for(int i=0;i<6;i++)for(int b=0;b<17;b++){mC[i][b]=9999;for(auto &V:C[A[i]][b])if(!V.empty())mC[i][b]=min(mC[i][b],V[0].k);}
  long long qc=0,fc=0,vc=0,cc=0,ok=0;
  for(int r0=0;r0<17;r0++)for(int r1=0;r1<17;r1++)for(int r2=0;r2<17;r2++){
   int B[6],mi[6],sum=0;for(int i=0;i<6;i++){B[i]=md(W[i]*(r0+r1*S[i]+r2*sq(S[i])));mi[i]=mC[i][B[i]];sum+=mi[i];}
   if(sum>1224)continue;qc++;
   int cap=1224-sum;vector<pair<int,int>> V[6];int o[6]={0,1,2,3,4,5};
   for(int i=0;i<6;i++)for(int c=0;c<17;c++){auto &z=C[A[i]][B[i]][c];if(!z.empty()&&z[0].k<=mi[i]+cap)V[i].push_back({c,z[0].k-mi[i]});}
   sort(o,o+6,[&](int i,int j){if(V[i].size()!=V[j].size())return V[i].size()<V[j].size();return i<j;});
   int t=o[4],u=o[5],i0=o[0],i1=o[1],i2=o[2],i3=o[3],D=iv[md(S[t]-S[u])],cv[6],F[6][17];
   for(int i=0;i<6;i++){fill(F[i],F[i]+17,9999);for(auto [c,v]:V[i])F[i][c]=v;}
   for(auto [c0,v0]:V[i0])for(auto [c1,v1]:V[i1])if(v0+v1<=cap)
   for(auto [c2,v2]:V[i2])if(v0+v1+v2<=cap)
   for(auto [c3,v3]:V[i3])if(v0+v1+v2+v3<=cap){
    int s=md(c0+c1+c2+c3),q=md(S[i0]*c0+S[i1]*c1+S[i2]*c2+S[i3]*c3);
    int ct=md(D*(S[u]*s-q)),cu=md(-s-ct);if(v0+v1+v2+v3+F[t][ct]+F[u][cu]>cap)continue;fc++;
    cv[i0]=c0;cv[i1]=c1;cv[i2]=c2;cv[i3]=c3;cv[t]=ct;cv[u]=cu;
    int lb[7]={};for(int j=5;j>=0;j--)lb[j]=lb[j+1]+C[A[j]][B[j]][cv[j]][0].k;
    array<int,6> R,L;
    auto dfs=[&](auto&& self,int i,int val,int con)->void {
      if(i==6){ if(val!=1224)return; vc++;
       if(md(con-45))return;cc++;
       int q=0;
       for(int x=0;x<17;x++)for(int y=0;y<17;y++){
        int s=0;for(int j=0;j<6;j++){int z=md(y-S[j]*x);s+=md(A[j]*sq(sq(z))+B[j]*sq(z)+cv[j]*z+R[j])+17*((L[j]>>z)&1);}
        if(s==62)q++;else if(s!=45)return;
       }
       if(q!=153)return;ok++; cout<<"SOL "<<m<<" "<<h<<" "<<r0<<" "<<r1<<" "<<r2<<" "<<c0<<" "<<c1<<" "<<c2<<" "<<c3<<" ";for(int j=0;j<6;j++)cout<<A[j]<<","<<B[j]<<","<<cv[j]<<","<<R[j]<<","<<L[j]<<" ";cout<<endl;
       return;
      }
      for(auto z:C[A[i]][B[i]][cv[i]]){if(val+z.k+lb[i+1]>1224)break;R[i]=z.d;L[i]=z.lift;self(self,i+1,val+z.k,con+z.d);}
    };
    dfs(dfs,0,0,0);
   }
  }
  cout<<"COUNT "<<m<<" "<<h<<" "<<qc<<" "<<fc<<" "<<vc<<" "<<cc<<" "<<ok<<endl;
 }
}
