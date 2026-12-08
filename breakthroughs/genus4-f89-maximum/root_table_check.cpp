#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
using namespace std;
constexpr int p=89,F=p*p*p*p;
static unsigned char compact[p][p][p], full[F];
int mod(int x){x%=p;return x<0?x+p:x;}
int idx(int a,int b,int c,int d){return a+p*(b+p*(c+p*d));}
int main(){
 int inv[p]={},ns[p]={};
 for(int x=1;x<p;++x)for(int y=1;y<p;++y)if(x*y%p==1){inv[x]=y;break;}
 for(int x=0;x<p;++x)ns[x*x%p]++;
 for(int b=0;b<p;++b)for(int c=0;c<p;++c)for(int t=0;t<p;++t)compact[b][c][mod(-t*(t*(t+b)+c))]++;
 // Same orientation and solved-coefficient table as exhaustive scanner.
 for(int d=0;d<p;++d)for(int c=0;c<p;++c)for(int b=0;b<p;++b){
  if(!d)for(int a=0;a<p;++a)full[idx(a,b,c,d)]++;
  full[idx(0,b,c,d)]++;
  for(int x=1;x<p;++x){
   int a=mod(-(b*x*x+c*x+d)*inv[x*x*x%p]);
   full[idx(a,b,c,d)]++;
  }
 }
 long long n=0;
 for(int a=0;a<p;++a)for(int b=0;b<p;++b)for(int c=0;c<p;++c)for(int d=0;d<p;++d){
   if(!(a||b||c||d))continue;
   // Independent formula: if cubic, scale to monic; otherwise test quadratic discriminant and add infinity.
   int r=a?compact[b*inv[a]%p][c*inv[a]%p][d*inv[a]%p]:1+(b?ns[mod(c*c-4*b*d)]:c!=0);
   assert(r==full[idx(a,b,c,d)]);
   n++;
 }
 printf("%lld nonzero binary cubics verified by two methods\n",n);
}
