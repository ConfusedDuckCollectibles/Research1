#include <bits/stdc++.h>
#include <immintrin.h>
#include <omp.h>
using namespace std;
using U=uint16_t;using B=uint8_t;
int add(int a,int b){int s=0,k=1;for(int i=0;i<4;i++,k*=5){s+=(a%5+b%5)%5*k;a/=5;b/=5;}return s;}
int mul25(int a,int b){return ((a%5)*(b%5)+2*(a/5)*(b/5))%5+5*((a%5*(b/5)+a/5*(b%5))%5);}
int mm(int a,int b){
 int x=a%25,y=a/25,u=b%25,v=b/25;
 return add(mul25(x,u),mul25(5,mul25(y,v)))+25*add(mul25(x,v),mul25(y,u));
}
int neg(int a){return mm(4,a);}
U M[625][625],A[625][625];
const int np=576;
struct Bin{
 int kind,p,q,nx,ny,nk,N;
 vector<int>K,X,Y,G,conj;
 int x(int p,int j,int v=0)const{return X[(p*nx+j)*2+v];}
 int y(int p,int j)const{return Y[(p*ny+j)*2];}
};
Bin read(string path){
 ifstream f(path,ios::binary);auto in=[&](){U v;f.read((char*)&v,2);assert(f.good());return int(v);};
 Bin b; b.kind=in();b.p=in();b.q=in();b.nx=in();b.ny=in();b.nk=in();b.N=in();assert(b.nk==6&&b.N==np);
 auto get=[&](int n){vector<int>v;while(n--)v.push_back(in());return v;};
 b.K=get(6*b.nx*b.ny);b.X=get(b.N*b.nx*2);b.Y=get(b.N*b.ny*2);b.G=get(b.N);b.conj=get(b.N);
 return b;
}
using CW=array<int,6>;
int cnt2(const Bin&b,const CW&c){
 vector<int>u;u.reserve(b.nx*b.ny);
 for(int i=0;i<b.nx*b.ny;i++){int e=0;for(int k=0;k<6;k++)e=A[e][M[c[k]][b.K[b.nx*b.ny*k+i]]];u.push_back(e);}
 int sum=0;
 for(int j=0;j<np;j++){
  if(j>b.conj[j])continue;
  int Z[10]{}, g=b.G[j];
  for(int a=0;a<b.nx;a++)for(int k=0;k<b.ny;k++)Z[a]=A[Z[a]][M[u[a*b.ny+k]][b.y(j,k)]];
  for(int i=0;i<np;i++){
   if(j==b.conj[j]&&i>b.conj[i])continue;
   const int s=i==g;
   int y=0;for(int a=0;a<b.nx;a++)y=A[y][M[Z[a]][b.x(i,a,s)]];
   if(!y)sum+=j!=b.conj[j]||i!=b.conj[i]?2:1;
  }
  if(sum>461)return 999;
 }
 return sum;
}
struct Row{
 alignas(32) B arr[36][64]{};
 array<int,3> c;
};
struct Stats{long long hit=0,test=0,through=0,surv=0;
 void merge(const Stats&x){hit+=x.hit;through+=x.through;test+=x.test;surv+=x.surv;}
};
int main(int argc,char**argv){
 for(int i=0;i<625;i++)for(int j=0;j<625;j++)M[i][j]=mm(i,j),A[i][j]=add(i,j);
 int wcount=argc>1?atoi(argv[1]):1;
 ifstream f("reps.txt");int form,j,n;vector<pair<int,int>>forms;
 while(f>>form>>j>>n){if(argc<=2||form==atoi(argv[2]))forms.emplace_back(form,j);}
 int lo=argc>3?atoi(argv[3]):0,hi=argc>4?atoi(argv[4]):forms.size();hi=min(hi,(int)forms.size());
 #pragma omp parallel for num_threads(wcount) schedule(dynamic)
 for(int k=lo;k<hi;k++){
  auto [form,idx]=forms[k];const auto b=read("form"+to_string(form)+"-"+to_string(idx)+".bin");
  int V[36][36][6]{};
  for(int j=0;j<36;j++)for(int i=0;i<36;i++)for(int t=0;t<6;t++){
   int d=0;
   for(int a=0;a<b.nx;a++)for(int v=0;v<b.ny;v++){
    auto z=M[b.x(i,a,i==b.G[j])][b.y(j,v)];
    d=A[d][M[z][b.K[t*b.nx*b.ny+a*b.ny+v]]];
   }
   assert(d<25);
   V[j][i][t]=d;
  }
  auto row=[&](int s,int a,int b,int c){Row o{};o.c={a,b,c};for(int j=0;j<36;j++)for(int i=0;i<36;i++){
    auto v=V[j][i];int r=A[A[M[a][v[s]]][M[b][v[s+1]]]][M[c][v[s+2]]];
    if(s)r=neg(r);o.arr[j][i]=r;
   }return o;};
  vector<Row>L,R,Q;R.reserve(15625);
  for(int a=0;a<25;a++)for(int b=0;b<25;b++)for(int c=0;c<25;c++)R.push_back(row(3,a,b,c));
  for(int a=0;a<25;a++)for(int b=0;b<25;b++)L.push_back(row(0,1,a,b));
  for(int a=0;a<25;a++)L.push_back(row(0,0,1,a));L.push_back(row(0,0,0,1));
  for(int a=0;a<25;a++)for(int b=0;b<25;b++)Q.push_back(row(3,1,a,b));
  for(int a=0;a<25;a++)Q.push_back(row(3,0,1,a));Q.push_back(row(3,0,0,1));auto zero=row(0,0,0,0);
  assert(L.size()*R.size()+Q.size()==10172526);
  vector<string>out;Stats S;
  auto test=[&](const Row&u,const Row&v){
   int n=0;
   for(int j=0;j<36;j++){
    auto a=_mm256_load_si256((__m256i*)u.arr[j]),b=_mm256_load_si256((__m256i*)v.arr[j]);
    int z=__builtin_popcount((unsigned)_mm256_movemask_epi8(_mm256_cmpeq_epi8(a,b)));
    if(z<=3)for(int i=32;i<36;i++)z+=(u.arr[j][i]==v.arr[j][i]);
    if(z>3)return;
    n+=z;if(n>85||n+3*(35-j)<85)return;
   }
   if(n!=85)return;S.hit++;
   for(int i=0;i<36;i++){
    int s=0;for(int j=0;j<36;j++)s+=(u.arr[j][i]==v.arr[j][i]);
    if(s>(form<2?3:4))return;
   }
   S.through++;
   CW c{u.c[0],u.c[1],u.c[2],v.c[0],v.c[1],v.c[2]};
   int m=cnt2(b,c);S.test++;
   if(m==447||m==449||m==459||m==461){S.surv++;
    ostringstream z;z<<"hit "<<form<<" "<<idx<<" "<<m;for(auto a:c)z<<' '<<a;out.push_back(z.str());
   }
  };
  for(const Row&a:L)for(const Row&b:R)test(a,b);
  for(const Row&b:Q)test(zero,b);
  #pragma omp critical
  {cout<<"finish "<<form<<' '<<idx<<" q "<<b.p<<' '<<b.q<<" stage "<<S.hit<<' '<<S.through<<' '<<S.test<<' '<<S.surv<<endl;for(auto&x:out)cout<<x<<endl;}
 }
}

