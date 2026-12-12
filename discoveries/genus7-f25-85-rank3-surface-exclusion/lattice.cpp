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
int main(int argc,char**argv){
 int rank=argc>1?atoi(argv[1]):3,lim=argc>2?atoi(argv[2]):5;
 int lo=argc>3?atoi(argv[3]):0,hi=argc>4?atoi(argv[4]):8;
 ifstream f("principal.txt");int count;f>>count;assert(count==8);
 for(int h=0;h<count;h++){
  auto P=load(f);if(h<lo||h>=hi)continue;
  if(rank==3&&h!=0&&h!=2&&h!=5)continue;
  auto all=exact_vectors(P,2*lim);const SV*line=rank==3?&all.front():nullptr;if(line)assert(line->s==2);
  vector<SV> v;for(auto&a:all){
   if(line&&qnorm(*line,a))continue;
   for(auto x:a.x)if(x){if(x>0)v.push_back(a);break;}
  }
  int ns=0;while(ns<(int)v.size()&&v[ns].s<=4)ns++;
  vector<vector<I64>> g(v.size(),vector<I64>((v.size()+63)/64));
  #pragma omp parallel for schedule(dynamic)
  for(int i=ns;i<(int)v.size();i++)for(int j=ns;j<i;j++)if(kill(v[i],v[j]))g[i][j/64]|=I64(1)<<(j%64);
  auto A=make(P,v,line,2),B=make(P,v,line,3);
  if(rank==3)for(auto &w:B){
   bool ok=false;for(int i=0;i<ns;i++)ok|=(w.good[i/64]>>(i%64))&1;assert(ok);
  }
  cerr<<rank<<" "<<h<<" "<<v.size()<<" "<<ns<<" spaces "<<A.size()<<" "<<B.size()<<endl;
  long long S[3]={};int minhist[12]={};map<tuple<int,int,int,int>,long long> extras; map<array<int,5>,long long> shape;
  #pragma omp parallel
  {
   vector<I64> inter(g.front().size());
   int local[3]={};int hist[12]={};map<tuple<int,int,int,int>,long long> ex; map<array<int,5>,long long> sf;
   #pragma omp for schedule(dynamic)
   for(int a=0;a<(int)A.size();a++)for(int b=0;b<(int)B.size();b++){
    bool shortv=false;const int k=ns/64,shift=ns%64;
    for(int j=0;j<k&&!shortv;j++)shortv=A[a].good[j]&B[b].good[j];
    if(shift&&!shortv)shortv=(A[a].good[k]&B[b].good[k])&((I64(1)<<shift)-1);
    if(shortv){local[0]++;continue;}
    int min=0;
    for(size_t j=k;j<inter.size();j++)inter[j]=A[a].good[j]&B[b].good[j];
    bool pair=false;
    for(size_t j=k;j<inter.size()&&!pair;j++){
     I64 u=inter[j];
     while(u&&!pair){int i=64*j+__builtin_ctzll(u);u&=u-1;if(!min)min=v[i].s/2;for(size_t l=k;l<=j&&!pair;l++)pair=g[i][l]&inter[l];}
    }
    if(pair){local[1]++;continue;}
    
    local[2]++;hist[min]++;
    vector<int> s3,s4;
    for(int i=ns;i<(int)v.size()&&v[i].s<=8;i++)if(inter[i/64]>>(i%64)&1){
     if(v[i].s==6)s3.push_back(i);else s4.push_back(i);}
    int small=30;
    for(int i:s3)for(int j:s3)if(i>j){int d=9-qnorm(v[i],v[j]);if(d>0)small=std::min(small,d);}
    int small34=30;
    for(int i:s3)for(int j:s4){int d=12-qnorm(v[i],v[j]);if(d>0)small34=std::min(small34,d);}
    ex[{s3.size(),s4.size(),small,small34}]++;
    if(rank==3&&small!=6&&small34!=6){
     bool det7=false;for(int i:s3)for(int j:s4)if(qnorm(v[i],v[j])==5){array<int,5>z{7};for(int t=0;t<4;t++)z[t+1]=dot(v[i].gx,v[j].R[t]);sf[z]++;det7=true;}assert(det7);
     vector<int>w;for(int i=ns;i<(int)v.size();i++)if(inter[i/64]>>(i%64)&1)w.push_back(i);
     set<std::pair<int,int>> D;
     for(int i:w)for(int j:w)if(i>j){
      int a=v[i].s/2,b=v[j].s/2;if(a*b-qnorm(v[i],v[j])==6)D.emplace(b,a);
     }
     if(D.empty())ex[{0,0,0,0}]++;else for(auto [b,a]:D)ex[{a,b,0,0}]++;
    }
    set<array<int,5>> mark;
    auto add=[&](int i,int j,int d){array<int,5> k{d};for(int t=0;t<4;t++)k[t+1]=dot(v[i].gx,v[j].R[t]);mark.insert(k);};
    for(int i:s3)for(int j:s3)if(i>j&&qnorm(v[i],v[j])==3)add(i,j,3);
    for(int i:s3)for(int j:s4)if(qnorm(v[i],v[j])==6)add(i,j,4);
    for(const auto &k:mark)sf[k]++;

    if(argc>5){
     #pragma omp critical
     {cout<<"remaining "<<rank<<' '<<h<<" min "<<min<<" a";for(int z:A[a].coeff)cout<<' '<<z;cout<<" b";for(int z:B[b].coeff)cout<<' '<<z;cout<<endl;}
    }
   }
   #pragma omp critical
   {for(int i=0;i<3;i++)S[i]+=local[i];for(int i=0;i<12;i++)minhist[i]+=hist[i];for(auto&[a,b]:ex)extras[a]+=b;for(auto&[a,b]:sf)shape[a]+=b;}
  }
  assert(S[0]+S[1]+S[2]==int(A.size()*B.size()));
  cout<<"finish "<<rank<<' '<<h<<' '<<S[0]<<' '<<S[1]<<' '<<S[2]<<" minima";for(int i=0;i<12;i++)if(minhist[i])cout<<' '<<i<<'='<<minhist[i];cout<<endl;
  for(auto&[a,b]:shape){cout<<"cross "<<h;for(int u:a)cout<<' '<<u;cout<<' '<<b<<endl;}
  for(auto&[a,b]:extras){auto [z,v,p,q]=a;cout<<"extra "<<rank<<' '<<h<<' '<<z<<' '<<v<<' '<<p<<' '<<q<<' '<<b<<endl;}
 }
}

