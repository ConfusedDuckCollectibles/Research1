#include <cstdio>
using namespace std;
const int p=29;
int w[29],m[5][29][29],v[29];
int main(){
 w[0]=0;for(int i=1;i<p;i++)w[i]=-1;for(int i=1;i<p;i++)w[i*i%p]=1;
 for(int x=0;x<p;x++){int xi=1;for(int i=0;i<6;i++){if(i<5)for(int c=0;c<p;c++)m[i][c][x]=xi*c%p;xi=xi*x%p;}v[x]=xi;}
 for(int a=0;a<p;a++)for(int b=0;b<p;b++)for(int c=0;c<p;c++)for(int d=0;d<p;d++)for(int e=0;e<p;e++){
  int pos=1,neg=0,z=0;
  for(int x=0;x<p;x++){
   int k=w[(v[x]+m[0][a][x]+m[1][b][x]+m[2][c][x]+m[3][d][x]+m[4][e][x])%p];
   if(k==1)++pos;else if(k==-1)++neg;else ++z;
   if(2*neg+z>12&&2*pos+z>12)break;
  }
  int N=30+pos-neg;
  if(pos+neg+z==30&&(N==48||N==49||N==50||N==12||N==11||N==10))printf("%d %d %d %d %d %d\n",a,b,c,d,e,N);
 }
}
