#include "helper.cpp"
#include <omp.h>
using I64=uint64_t;
M inversep(M A,int p){
 M B=eye();
 for(int j=0;j<n;j++){
  int h=j;while(h<n&&!mod(A[h][j],p))h++;assert(h<n);swap(A[h],A[j]);swap(B[h],B[j]);
  int z=1;while(mod(z*A[j][j],p)!=1)z++;
  for(int i=0;i<n;i++)A[j][i]=mod(z*A[j][i],p),B[j][i]=mod(z*B[j][i],p);
  for(int k=0;k<n;k++)if(k!=j){int a=A[k][j];for(int i=0;i<n;i++)A[k][i]=mod(A[k][i]-a*A[j][i],p),B[k][i]=mod(B[k][i]-a*B[j][i],p);}
 }
 assert(A==eye());return B;
}
M coords(const Rep& P,int p){
 auto m=morita(P,p);M T{};
 for(int j=0;j<8;j++){auto y=mul(m.Rr,m.w[j]);for(int i=0;i<n;i++)T[i][j]=m.w[j][i],T[i][j+8]=y[i];}
 auto A=inversep(T,p);auto C=mul(T,A);for(auto &row:C)for(auto &x:row)x=mod(x,p);assert(C==eye());return A;
}
bool kill(const SV&a,const SV&b){
 int d=a.s*b.s/4-qnorm(a,b);if(d<=0||d>5)return false;
 for(int k=2;k<a.s/2&&k<b.s/2;k++)if(a.s/2%k==0&&b.s/2%k==0){
  bool div=true;for(int j=0;j<4;j++)div&=dot(a.gx,b.R[j])%k==0;
  if(div)return false;
 }
 return true;
}
struct Mark{array<int,8> coeff;vector<I64> good;};
vector<Mark> make(const Rep&P,const vector<SV>&v,const SV*line,int p){
 auto U=coords(P,p);vector<::V> W;for(auto&z:v)W.push_back(modv(mul(U,z.x),p));
 ::V c{};if(line)c=modv(mul(U,line->x),p);
 auto ev=[&](const array<int,8>&a,const ::V&b){int z=0,w=0;for(int i=0;i<8;i++){z+=a[i]*b[i];w+=a[i]*b[i+8];}return z%p==0&&w%p==0;};
 vector<Mark> normals;
 for(int i=0;i<8;i++){
  int end=1;for(int t=i+1;t<8;t++)end*=p;
  for(int k=0;k<end;k++){
   array<int,8>a{};a[i]=1;int u=k;for(int j=i+1;j<8;j++){a[j]=u%p;u/=p;}
   if(!ev(a,c))continue;
   vector<I64> good((v.size()+63)/64);
   for(size_t j=0;j<v.size();j++)if(ev(a,W[j]))good[j/64]|=I64(1)<<(j%64);
   normals.push_back({a,move(good)});
  }
 }
 assert(normals.size()==(line?(p==2?63:364):(p==2?255:3280)));
 return normals;
}

// c coordinates are G^{-1} trace pairings. The diagonal units are ±1,±w,±w².
using Q4=array<int,4>;
int main(int argc,char**argv){
 ifstream f("principal.txt"),mfile("orbitsets.txt");int count;f>>count;assert(count==8);
 set<Q4> allowed33,allowed34;
 int a,b,c,d,norm;while(mfile>>norm>>a>>b>>c>>d)(norm==3?allowed33:allowed34).insert({a,b,c,d});
 assert(allowed33.size()==24&&allowed34.size()==72);
 static const int M0[4][4]={{4,3,1,-2},{3,6,2,-4},{1,2,2,-3},{-2,-4,-3,6}};
 for(int h=0;h<count;h++){
  auto P=load(f);auto all=exact_vectors(P,8);vector<SV> v;
  for(auto&a:all)for(auto x:a.x)if(x){if(x>0)v.push_back(a);break;}
  int ns=0,n3=0;while(ns<(int)v.size()&&v[ns].s<=4)ns++;while(n3<(int)v.size()&&v[n3].s<=6)n3++;
  int k=ns/64,nb=(v.size()+63)/64;
  vector<vector<I64>> g(v.size(),vector<I64>(nb)),hit(v.size(),vector<I64>(nb));
  for(int i=ns;i<(int)v.size();i++)for(int j=ns;j<i;j++){
   int n=qnorm(v[i],v[j]),deg=v[i].s*v[j].s/4-n;
   if(deg>0&&deg<=5&&kill(v[i],v[j]))g[i][j/64]|=I64(1)<<(j%64);
   if(deg!=6||j>=n3)continue;
   Q4 z{},c{};
   for(int t=0;t<4;t++)z[t]=dot(v[j].gx,v[i].R[t]);
   for(int a=0;a<4;a++){for(int b=0;b<4;b++)c[a]+=M0[a][b]*z[b];assert(c[a]%5==0);c[a]/=5;}
   if((i<n3?allowed33:allowed34).count(c))hit[i][j/64]|=I64(1)<<(j%64);
  }
  auto A=make(P,v,nullptr,2),B=make(P,v,nullptr,3);
  vector<Mark> A3{{{},vector<I64>(nb,~I64(0))}};if(v.size()%64)A3[0].good.back()=(I64(1)<<(v.size()%64))-1;
  int full=argc>1?atoi(argv[1]):6;if(full==3)A=A3;
  long long S0=0,S1=0,S2=0,S3=0;
  #pragma omp parallel reduction(+:S0,S1,S2,S3)
  {
  vector<I64> z(nb); 
  #pragma omp for schedule(dynamic)
  for(int a=0;a<(int)A.size();a++)for(int b=0;b<(int)B.size();b++){
   bool sh=false;
   for(int j=0;j<k;j++)sh|=bool(A[a].good[j]&B[b].good[j]);
   if(ns%64)sh|=bool((A[a].good[k]&B[b].good[k])&((I64(1)<<(ns%64))-1));
   if(sh){S0++;continue;}
   for(int j=k;j<nb;j++)z[j]=A[a].good[j]&B[b].good[j];
   bool gone=false, known=false;
   for(int j=k;j<nb&&!gone;j++){I64 q=z[j];while(q&&!gone){
    int i=64*j+__builtin_ctzll(q);q&=q-1;
    for(int l=k;l<=j;l++){gone|=bool(g[i][l]&z[l]);known|=bool(hit[i][l]&z[l]);if(gone)break;}
   }}
   if(gone)S1++;else if(known)S2++;else S3++;
  }}
  assert(S0+S1+S2+S3==A.size()*B.size());
  cout<<full<<' '<<h<<' '<<S0<<' '<<S1<<' '<<S2<<' '<<S3<<endl;
 }
}
