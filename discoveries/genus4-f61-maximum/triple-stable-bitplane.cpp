#include <immintrin.h>
#include <vector>
#include <array>
#include <fstream>
#include <string>
#include <map>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <filesystem>
#include <cassert>
using namespace std;
constexpr int p=61,p2=p*p,p3=p2*p,p4=p3*p;
using C=array<int,4>;
int md(int x){return (x%p+p)%p;}
int id(C x){return ((x[0]*p+x[1])*p+x[2])*p+x[3];}
using Mat=array<array<int,6>,4>;
struct Fiber{C d; Mat m,orig; int pivot,table;};
int main(int argc,char** argv){
 assert(argc==2);
 const string base=argv[1], root="triple-stable-bitshards-"+base;
 filesystem::create_directories(root);
 ifstream file("triple-stable-"+base+".txt");
 assert(file);
 vector<unsigned char> rl(p4);
 for(int b=0;b<p;b++)for(int c=0;c<p;c++)for(int d=0;d<p;d++){
  int idx=(b*p+c)*p+d;
  if(d==0)for(int a=0;a<p;a++)rl[a*p3+idx]=1;
  for(int t=0;t<p;t++){
   int a=md(-t*(b+t*(c+t*d)));
   ++rl[a*p3+idx];
  }
 }
 assert(rl[0]==62);
 rl[0]=255;
 vector<Fiber> F;
 using Plane=array<unsigned long long,3>;
 vector<vector<Plane>> tbl;
 map<C,int> ids;
 for(int pass=0;pass<74;pass++){
   Mat m;
   for(auto &row:m)for(auto &v:row)file>>v;
   for(auto &row:m)reverse(row.begin(),row.end());
   Mat orig=m;
   C d;
   for(int j=0;j<4;j++)d[j]=m[j][0];
   int k=0;
   while(k<4&&d[k]==0)k++;
   if(k==4){F.push_back({d,m,orig,4,-1});continue;}
   int u=1;while(u*d[k]%p!=1)u++;
   for(int j=0;j<4;j++)d[j]=d[j]*u%p;
   C raw; for(int j=0;j<4;j++)raw[j]=m[j][0];
   if(!ids.count(raw)){
    ids[raw]=tbl.size();
    tbl.emplace_back(p3);
    auto &T=tbl.back();
    for(int b=0;b<p;b++)for(int c=0;c<p;c++)for(int e=0;e<p;e++){
     C w;int digits[3]={b,c,e};
     for(int j=0,jj=0;j<4;j++)w[j]=(j==k?0:digits[jj++]);
     array<unsigned char,61> L{};
     for(int t=0;t<p;t++){
      L[t]=rl[id(w)];
      for(int j=0;j<4;j++){w[j]+=raw[j];if(w[j]>=p)w[j]-=p;}
     }
     Plane mask{};
     for(int t=0;t<p;t++){
      unsigned long long bit=1ULL<<t;int r=L[t];
      if(r==255)mask[2]|=bit;
      else{if(r&1)mask[0]|=bit;if(r&2)mask[1]|=bit;}
     }
     T[(b*p+c)*p+e]=mask;
    }
   }
   // Normalize lower columns to pivot + 3 transverse components.
   for(int j=0;j<4;j++)if(j!=k)for(int l=0;l<6;l++)m[j][l]=md(m[j][l]-d[j]*m[k][l]);
   for(int l=0;l<6;l++)m[k][l]=md(u*m[k][l]);
   F.push_back({d,m,orig,k,ids[raw]});
 }
 printf("base %s: %zu projective directions\n",base.c_str(),tbl.size());fflush(stdout);
 for(int top=5;top>=0;--top)for(int shard=0;shard<(top>=2?p:1);shard++){
  string stem=root+"/"+to_string(top)+"-"+to_string(shard);
  if(filesystem::exists(stem))continue;
  FILE *out=fopen((stem+".work").c_str(),"w");assert(out);
  int X[6]={0,0,0,0,0,0}; X[top]=1;
  if(top>=2)X[top-1]=shard;
  int active=max(0,top-2);
  int maxN=0;long long tried=0,hits=0;
  int end=1;for(int j=0;j<active;j++)end*=p;
  for(int q=0;q<end;q++){
   int temp=q;for(int j=1;j<=active;j++){X[j]=temp%p;temp/=p;}
   constexpr auto ALL=(1ULL<<61)-1;
   unsigned long long n[8]={}, invalid=0;
   for(auto &f:F){
    C w{};
    for(int j=0;j<4;j++)for(int l=1;l<6;l++)w[j]+=f.m[j][l]*X[l];
    for(int j=0;j<4;j++)w[j]=md(w[j]);
    Plane L{};
    if(f.pivot==4){
     int x=rl[id(w)];
     if(x==255){invalid=ALL;break;}
     if(x&1)L[0]=ALL;if(x&2)L[1]=ALL;
    }else{
      int i=0;for(int j=0;j<4;j++)if(j!=f.pivot)i=i*p+w[j];
      L=tbl[f.table][i];
      int shift=w[f.pivot];
      for(auto &v:L)v=((v>>shift)|(v<<(61-shift)))&ALL;
    }
    invalid|=L[2];
    auto c=L[0]&n[0];n[0]^=L[0];
    auto d=L[1]^c;
    c=(L[1]&c)|(n[1]&d);n[1]^=d;
    for(int j=2;j<8;j++){d=n[j]&c;n[j]^=c;c=d;}
   }
   unsigned long long mask=ALL&~invalid;
   for(int j=0;j<8;j++)mask&=(119&(1<<j))?n[j]:~n[j];
   if(top==0)mask=(mask>>1)&1ULL;
   if(q==0)for(int c=0;c<p;c++){
    int n=0;
    for(auto &f:F){
     C w{};
     for(int j=0;j<4;j++){
      for(int l=1;l<6;l++)w[j]+=f.orig[j][l]*X[l];
      w[j]=md(w[j]+c*f.orig[j][0]);
     }
     n+=rl[id(w)];
    }
    if(top==0&&c!=1)continue;
    int actual=top?((mask>>c)&1):mask;
    assert(actual==(n==119));
   }
   for(;mask;mask&=mask-1){
    X[0]=top?__builtin_ctzll(mask):1;
    ++hits;fprintf(out,"candidate %d %d %d %d %d %d\n",X[0],X[1],X[2],X[3],X[4],X[5]);
   }
   tried+=top?p:1;
  }
  if(top>=2)assert(tried==end*61);
  fprintf(out,"shard %d %d tried %lld hits119 %lld\n",top,shard,tried,hits);
  fclose(out);filesystem::rename(stem+".work",stem);
 }
}
