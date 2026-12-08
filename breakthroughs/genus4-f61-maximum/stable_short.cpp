#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
constexpr int p=61,n=74,T=p*p*p;
using U=uint32_t;
unsigned char counts[1u<<24];
U raw[n][6][p];
static inline U idx(U v){
 return (v&63u)|((v>>2)&(63u<<6))|((v>>4)&(63u<<12))|((v>>6)&(63u<<18));
}
static inline U addp(U a,U b) {U s=a+b;return s-61u*(((s+0x03030303)&0x40404040)>>6);}
static inline U pack(int a,int b,int c,int d){return U(a)|(U(b)<<8)|(U(c)<<16)|(U(d)<<24);}
struct Dat{U x[n];};
int main(int argc,char**argv){
 int k=argc>=2?atoi(argv[1]):0,offset=argc>=3?atoi(argv[2]):0,lim=argc>=4?atoi(argv[3]):1000000;
 assert(0<=k&&k<=2);
 char s[40];snprintf(s,sizeof(s),"stable%d.txt",k);FILE*fp=fopen(s,"r");assert(fp);
 for(int j=0;j<n;j++)for(int i=0;i<6;i++){
  int a,b,c,d;assert(fscanf(fp,"%d%d%d%d",&a,&b,&c,&d)==4);
  for(int t=0;t<p;t++)raw[j][i][t]=pack(a*t%p,b*t%p,c*t%p,d*t%p);
 }
 fclose(fp);
 for(int a=0;a<p;a++)for(int b=0;b<p;b++)for(int c=0;c<p;c++){
  for(int d=0;d<p;d++)counts[idx(pack(a,b,c,d))]=(a==0);
  for(int z=0;z<p;z++){int d=(p-((a*z+b)*z+c)*z%p)%p;counts[idx(pack(a,b,c,d))]++;}
 }
 counts[0]=255; // reject polynomials vanishing identically on one fiber.
 vector<Dat> right(T);
 for(int a=0;a<p;a++)for(int b=0;b<p;b++)for(int c=0;c<p;c++){
  auto& V=right[(a*p+b)*p+c];
  for(int j=0;j<n;j++)V.x[j]=addp(raw[j][3][a],addp(raw[j][4][b],raw[j][5][c]));
 }
 vector<array<int,3>> left;
 left.push_back({0,0,0});
 for(int a=0;a<p;a++)for(int b=0;b<p;b++)for(int c=0;c<p;c++)
  if((a?a:(b?b:c))==1)left.push_back({a,b,c});
 if(lim>(int)left.size())lim=left.size(); long long tested=0,hits=0,validN=0;
 #pragma omp parallel for schedule(dynamic) reduction(+:tested,hits) reduction(max:validN)
 for(int l=offset;l<lim;l++){
  auto [a,b,c]=left[l];
  Dat L;for(int j=0;j<n;j++)L.x[j]=addp(raw[j][0][a],addp(raw[j][1][b],raw[j][2][c]));
  for(int r=0;r<T;r++){
   if(l==0){
    int d=r/(p*p),e=r/p%p,f=r%p;
    if((d?d:(e?e:f))!=1)continue;
   }
   int d=r/(p*p),e=r/p%p,f=r%p;
   if(c && c>30)continue;
   if(!c && d+e+f!=0 && f){
    if(a||b||d||e){if(f>30)continue;}
   }
   // Negation leaves c=f=0 fixed; when only odd entries are nonzero
   // their common sign is removed by projective normalization.
   const Dat &R=right[r];
   int v=0; // zero cubic is scored 255, thus cannot hit 119.
   for(int j=0;j<n;j++)v+=counts[idx(addp(L.x[j],R.x[j]))];
   tested++;
   if(v<=222&&v>validN) validN=v;
   if(v==119){
    hits++;
    #pragma omp critical
    printf("HIT k=%d c=%d,%d,%d,%d,%d,%d\n",k,a,b,c,r/(p*p),r/p%p,r%p);
   }
  }
 }
 printf("base %d charts [%d,%d) tested=%lld hits=%lld nonzero-model maximum=%lld\n",k,offset,lim,tested,hits,validN);
}
