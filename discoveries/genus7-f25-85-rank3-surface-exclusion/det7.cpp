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
 int x(int p,int j,int v=0)const{return X[(p*nx+j)*3+v];}
 int y(int p,int j,int v=0)const{return Y[(p*ny+j)*3+v];}
};
Bin read(string path){
 ifstream f(path,ios::binary);auto in=[&](){U v;f.read((char*)&v,2);assert(f.good());return int(v);};
 Bin b; b.kind=in();b.p=in();b.q=in();b.nx=in();b.ny=in();b.nk=in();b.N=in();assert(b.nk==7&&b.N==np);
 auto get=[&](int n){vector<int>v;while(n--)v.push_back(in());return v;};
 b.K=get(7*b.nx*b.ny);b.X=get(b.N*b.nx*3);b.Y=get(b.N*b.ny*3);b.G=get(b.N);b.conj=get(b.N);
 return b;
}
using CW=array<int,7>;
int cnt2(const Bin&b,const CW&c){
 vector<int>u;u.reserve(b.nx*b.ny);
 for(int i=0;i<b.nx*b.ny;i++){int e=0;for(int k=0;k<7;k++)e=A[e][M[c[k]][b.K[b.nx*b.ny*k+i]]];u.push_back(e);}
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

using V=array<int,7>;
vector<V> kernel(vector<V> a){
 int r=0;vector<int>p;
 for(int j=0;j<7&&r<(int)a.size();j++){
  int k=r;while(k<(int)a.size()&&!a[k][j])k++;if(k==(int)a.size())continue;
  swap(a[r],a[k]);int z=1;while(M[z][a[r][j]]!=1)z++;
  for(auto &v:a[r])v=M[v][z];
  for(int k=0;k<(int)a.size();k++)if(k!=r){z=neg(a[k][j]);for(int i=0;i<7;i++)a[k][i]=A[a[k][i]][M[z][a[r][i]]];}
  r++;p.push_back(j);
 }
 vector<V>q;
 for(int j=0;j<7;j++)if(find(p.begin(),p.end(),j)==p.end()){
  V v{};v[j]=1;for(int i=0;i<r;i++)v[p[i]]=neg(a[i][j]);q.push_back(v);
 }
 return q;
}
struct Row{alignas(32) B d[36][64]{};int a,b;};
int main(int argc,char**argv){
 for(int i=0;i<625;i++)for(int j=0;j<625;j++)M[i][j]=mm(i,j),A[i][j]=add(i,j);
 int idx=argc>1?atoi(argv[1]):0,rev=argc>2?atoi(argv[2]):0;
 auto b=read("d7form"+to_string(idx)+".bin");
 auto val=[&](int i,int j,int u,int v){V d{};
  for(int t=0;t<7;t++)for(int p=0;p<b.nx;p++)for(int q=0;q<b.ny;q++){
   auto z=M[b.x(i,p,u)][b.y(j,q,v)];
   d[t]=A[d[t]][M[z][b.K[t*b.nx*b.ny+p*b.ny+q]]];
  }
  for(int r:d)assert(r<25);return d;
 };
 V base[36][36];vector<V>K[1296];
 for(int j=0;j<36;j++)for(int i=0;i<36;i++){
  bool on=i==b.G[j];base[j][i]=val(i,j,on,0);
  K[36*j+i]=kernel({base[j][i],val(i,j,on+1,0),val(i,j,on,1)});
  assert(K[36*j+i].size()==4);
 }
 long long s2=0,s1=0,s=0,sec=0;
 #pragma omp parallel for schedule(dynamic) reduction(+:s2,s1,s,sec)
 for(int jj=0;jj<1296;jj++){
  const auto &q=K[rev?1295-jj:jj];
  int D[36][36][4]{};
  for(int j=0;j<36;j++)for(int i=0;i<36;i++)for(int a=0;a<4;a++)for(int t=0;t<7;t++)
    D[j][i][a]=A[D[j][i][a]][M[base[j][i][t]][q[a][t]]];
  auto mrow=[&](int off,int a,int b){Row r{};r.a=a;r.b=b;for(int j=0;j<36;j++)for(int i=0;i<36;i++){
   auto w=A[M[a][D[j][i][off]]][M[b][D[j][i][off+1]]];r.d[j][i]=off?neg(w):w;
  }return r;};
  vector<Row>left,right,tail;
  if(!rev){
   for(int b=0;b<25;b++)left.push_back(mrow(0,1,b));left.push_back(mrow(0,0,1));
   for(int a=0;a<25;a++)for(int b=0;b<25;b++)right.push_back(mrow(2,a,b));
   for(int b=0;b<25;b++)tail.push_back(mrow(2,1,b));tail.push_back(mrow(2,0,1));
  }else{
   for(int a=0;a<25;a++)for(int b=0;b<25;b++)left.push_back(mrow(0,a,b));
   for(int a=0;a<25;a++)right.push_back(mrow(2,a,1));right.push_back(mrow(2,1,0));
   for(int a=0;a<25;a++)tail.push_back(mrow(0,a,1));tail.push_back(mrow(0,1,0));
  }
  assert(left.size()*right.size()+tail.size()==16276);
  auto test=[&](const Row&u,const Row&v){
   int n=0;
   for(int j0=0;j0<36;j0++){
    int j=rev?35-j0:j0;auto a=_mm256_load_si256((__m256i*)u.d[j]),b=_mm256_load_si256((__m256i*)v.d[j]);
    int z=__builtin_popcount((unsigned)_mm256_movemask_epi8(_mm256_cmpeq_epi8(a,b)));
    if(z<=3)for(int i=32;i<36;i++)z+=(u.d[j][i]==v.d[j][i]);
    if(z>3)return;
    n+=z;if(n>86||n+3*(35-j0)<84)return;
   }
   s1++;
   for(int i=0;i<36;i++){int t=0;for(int j=0;j<36;j++)t+=(u.d[j][i]==v.d[j][i]);if(t>4)return;}
   int t[4]={u.a,u.b,v.a,v.b};CW c{};for(int i=0;i<7;i++)for(int j=0;j<4;j++)c[i]=A[c[i]][M[t[j]][q[j][i]]];
   s2++;int n2=cnt2(b,c);
   if((n==85&&(n2==459||n2==461))||(n!=85&&(n2==458||n2==460))){
    sec++;
    #pragma omp critical
    {cout<<"hit "<<idx<<' '<<n<<' '<<n2;for(int v:c)cout<<' '<<v;cout<<endl;}
   }
  };
  for(auto&a:left)for(auto&b:right)test(a,b);
  auto z=mrow(rev?2:0,0,0);
  for(auto&a:tail){if(rev)test(a,z);else test(z,a);}
  s+=16276;
 }
 cout<<"finish "<<idx<<' '<<rev<<' '<<s<<' '<<s1<<' '<<s2<<' '<<sec<<endl;
}

