#include <cstdio>
#include <vector>
using namespace std;
constexpr int p=29;
int m(int x){return (x%p+p)%p;}
struct e{int r,i; e operator*(e b){return {m(r*b.r+2*i*b.i),m(r*b.i+i*b.r)};}};
int A[841][5][29],B[841][5][29];e v[841];int ch[29];
int main(){for(int i=1;i<p;i++)ch[i]=-1;for(int i=1;i<p;i++)ch[i*i%p]=1;
 int k=0;for(int x=0;x<p;x++)for(int y=0;y<p;y++,k++){
  e xi{1,0},z{x,y};
  for(int i=0;i<6;i++){if(i<5)for(int c=0;c<p;c++){A[k][i][c]=c*xi.r%p;B[k][i][c]=c*xi.i%p;}xi=xi*z;}
  v[k]=xi;
 }
 int a,b,c,d,e,N;while(scanf("%d %d %d %d %d %d",&a,&b,&c,&d,&e,&N)==6){
  int N2=843;
  for(k=0;k<841;k++){
   int r=(v[k].r+A[k][0][a]+A[k][1][b]+A[k][2][c]+A[k][3][d]+A[k][4][e])%p;
   int i=(v[k].i+B[k][0][a]+B[k][1][b]+B[k][2][c]+B[k][3][d]+B[k][4][e])%p;
   N2+=ch[m(r*r-2*i*i)];
  }
  if((N==48||N==12)?N2==790:(N==49||N==11)?N2==775:N2==758)printf("%d %d %d %d %d %d %d\n",a,b,c,d,e,N,N2);
 }
}
