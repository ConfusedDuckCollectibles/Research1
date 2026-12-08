#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <immintrin.h>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
constexpr int q=89, N=108;
using V=__m128i;
const V Z=_mm_setzero_si128();
const V Ones=_mm_set1_epi32(-1);
int chi[q],mat[N][6]; V square[q][2];
uint64_t tested=0,hits=0;
void add(V planes[7],V b){
  V c;
  for(int j=0;j<7;++j){c=planes[j]&b;planes[j]^=b;b=c;}
}
V geq(const V planes[7],int n) {
 V gt=Z, eq=Ones;
 for(int j=6;j>=0;--j){
   V a=planes[j];
   if(n>>j&1)eq&=a;
   else {gt|=eq&a;eq&=~a;}
 }
 return gt|eq;
}
int score(const int x[N],int a) {
 int ss=N;
 for(int i=0;i<N;++i)ss+=chi[(x[i]+a*mat[i][0])%q];
 return ss;
}
void hitmask(V v,const int x[N],const array<int,6>& a) {
 uint64_t b[]={uint64_t(_mm_cvtsi128_si64(v)),uint64_t(_mm_extract_epi64(v,1))};
 for(int j=0;j<2;++j)while(b[j]){
   int u=j*64+countr_zero(b[j]); b[j]&=b[j]-1;
   if(u>=q)continue;
   int s=score(x,u);
   if(s==162||s==54){++hits;cout<<"hit "<<s<<" : "<<u;for(int d=1;d<6;++d)cout<<" "<<a[d];cout<<endl;}
 }
}
void pass(int x[N],const array<int,6>& a) {
 V ct[7]={};
 // Plane 0 counts the parity, plane 6 the carry into 64.
 for(int i=0;i<N;++i){
   add(ct,square[x[i]][mat[i][0]]);
 }
 V h=geq(ct,78)|~geq(ct,28);
 hitmask(h,x,a);
 tested+=q;
}
void visit(int t,int pivot,int x[N],array<int,6>& a) {
 if(t==pivot){pass(x,a);return;}
 int old[N];copy(x,x+N,old);
 for(a[t]=0;a[t]<q;++a[t]){
   visit(t+1,pivot,x,a);
   for(int i=0;i<N;++i){int y=x[i]+mat[i][t];x[i]=y<q?y:y-q;}
 }
 copy(old,old+N,x);
}
int main(int argc,char**argv){
 if(argc<2)return 1;
 ifstream f(argv[1]); if(!f)return 2;
 chi[0]=0;fill(chi+1,chi+q,-1);for(int i=1;i<q;++i)chi[i*i%q]=1;
 for(auto& row:mat)for(int& x:row)f>>x;
 for(int s=0;s<q;++s)for(int w=0;w<2;++w){
   uint64_t b[2]={};for(int a=0;a<q;++a)if(chi[(s+w*a)%q]==1)b[a/64]|=uint64_t(1)<<(a%64);
   square[s][w]=_mm_set_epi64x(b[1],b[0]);
 }
 for(int pivot=1;pivot<6;++pivot){
   array<int,6> a{};a[pivot]=1;int x[N];for(int i=0;i<N;++i)x[i]=mat[i][pivot];
   visit(1,pivot,x,a);
   cout<<"through pivot "<<pivot<<" tested "<<tested<<" hits "<<hits<<endl;
 }
 // The one excluded projective constant section and its twist: N plus/minus the number of nonzero finite rows.
 int x[N]={}; cout<<"constant "<<score(x,1)<<" twist "<<2*N-score(x,1)<<endl;
}
