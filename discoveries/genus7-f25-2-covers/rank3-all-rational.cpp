#include <bits/stdc++.h>
using namespace std;
#ifndef NS
#define NS 2
#endif
int A[25][25],M[25][25],Q[25][25],cv[25];
struct Code { int row[3], col[7]; uint8_t syndrome[128]; };
vector<Code> codes;
int parity(int k){return __builtin_parity(k);}
void init_codes(){
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<6;k++){
  int p[3]={i,j,k}; vector<pair<int,int>> free;
  for(int r=0;r<3;r++)for(int b=p[r]+1;b<6;b++)if(b!=i&&b!=j&&b!=k)free.emplace_back(r,b);
  for(int m=0;m<(1<<free.size());m++){
   Code c{};for(int r=0;r<3;r++)c.row[r]=1<<p[r];
   for(size_t idx=0;idx<free.size();idx++)if((m>>idx)&1){auto [r,b]=free[idx];c.row[r]|=1<<b;}
   for(int r=0;r<3;r++)c.row[r]|=parity(c.row[r])<<6;
   for(int b=0;b<7;b++)for(int r=0;r<3;r++)c.col[b]|=((c.row[r]>>b)&1)<<r;
   if(find(c.col,c.col+7,0)!=c.col+7)continue;
   for(int b=0;b<128;b++)for(int r=0;r<3;r++)c.syndrome[b]|=parity(b&c.row[r])<<r;
   codes.push_back(c);
  }
 }
}
int main(){
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){
  A[a][b]=(a%5+b%5)%5+5*((a/5+b/5)%5);
  M[a][b]=(a%5*(b%5)+NS*(a/5)*(b/5))%5+5*((a%5*(b/5)+(a/5)*(b%5))%5);
 }
 for(int i=0;i<25;i++)cv[i]=i%5+5*((i/5)*(NS==2?1:2)%5);
 bool square[25]{};for(int i=1;i<25;i++)square[M[i][i]]=1;
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){
  int right=cv[b],neg=A[A[right][right]][A[right][right]];
  Q[a][b]= a!=b && !square[A[cv[a]][neg]];
 }
 init_codes(); int mx=0;long long hist[105]{}, nch=0, nw=0;
 for(int a=2;a<25;a++)for(int b=a+1;b<25;b++)for(int d=b+1;d<25;d++)for(int e=d+1;e<25;e++){
  const int br[6]={0,1,a,b,d,e};int mask[25]{}, bm[7]{}, nfree[19]{}, f=0;
  for(int x=0;x<25;x++){
   int idx=-1;
   for(int i=0;i<6;i++){
    mask[x]|=Q[x][br[i]]<<i;
    if(x==br[i])idx=i;
   }
   if(idx>=0)bm[idx]=mask[x];
   else nfree[f++]=mask[x];
  }
  assert(f==19);nch++;
  for(const auto &c:codes){
   int h[8]{};
   for(int x:nfree)h[c.syndrome[x]]+=8;
   for(int i=0;i<7;i++){int u=c.syndrome[bm[i]];h[u]+=4;h[u^c.col[i]]+=4;}
   for(int t=0;t<8;t++){
    assert(h[t]>=0&&h[t]<=104);
    hist[h[t]]++;
    if(h[t]>=85){nw++;cout<<"WITNESS "<<h[t]<<' '<<a<<' '<<b<<' '<<d<<' '<<e<<' '<<c.row[0]<<' '<<c.row[1]<<' '<<c.row[2]<<' '<<t<<'\n';}
    if(h[t]>mx){mx=h[t];cout<<"BEST "<<mx<<' '<<a<<' '<<b<<' '<<d<<' '<<e<<' '<<c.row[0]<<' '<<c.row[1]<<' '<<c.row[2]<<' '<<t<<'\n';}
   }
  }
 }
 cout<<"boxes "<<nch<<" codes "<<codes.size()<<" max "<<mx<<" >=85 "<<nw<<'\n';
 for(int x=0;x<=104;x++)if(hist[x])cout<<"HIST "<<x<<' '<<hist[x]<<'\n';
}
