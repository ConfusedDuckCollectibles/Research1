#include <array>
#include <cmath>
#include <complex>
#include <iostream>
#include <vector>
using namespace std;
using Z=complex<double>;
using V=array<int,14>;
using W=array<Z,7>;
struct K{long a,b; K(long a=0,long b=0):a(a),b(b){}};
K add(K x,K y){return {x.a+y.a,x.b+y.b};}
K mul(K x,K y){return {x.a*y.a-5*x.b*y.b,x.a*y.b+x.b*y.a+x.b*y.b};}
K cj(K x){return{x.a+x.b,-x.b};}
long norm(K x){return x.a*x.a+x.a*x.b+5*x.b*x.b;}
Z z(K x){return Z(x.a+.5*x.b,sqrt(19.)*.5*x.b);}
#define T 14
struct Job{
 K H[7][7]; Z G[7][7];double R[T][T]={};
 vector<V> vs; V v={};
 void setup(){
  Z w(0.5,sqrt(19.)*.5);
  for(int i=0;i<7;i++)for(int j=0;j<7;j++)G[i][j]=z(H[i][j]);
  for(int j=0;j<T;j++)for(int k=j;k<T;k++){
   double u=(conj(j%2?w:Z(1,0))*G[j/2][k/2]*(k%2?w:Z(1,0))).real();
   for(int l=0;l<j;l++)u-=R[l][j]*R[l][k];
   R[j][k]=j==k?sqrt(u):u/R[j][j];
  }
 }
 void rec(int j,double rem){
  if(j<0){for(int a:v)if(a){if(a>0)vs.push_back(v);break;} return;}
  if(rem< -1e-7)return;
  double t=0;for(int k=j+1;k<T;k++)t+=R[j][k]*v[k];
  double s=sqrt(max(0.,rem)); int lo=ceil((-s-t)/R[j][j]-1e-7),hi=floor((s-t)/R[j][j]+1e-7);
  for(int u=lo;u<=hi;u++){v[j]=u;double a=t+u*R[j][j];rec(j-1,rem-a*a);}
 }
 K ip(const V&a,const V&b){
  K r;
  for(int i=0;i<7;i++)for(int j=0;j<7;j++)r=add(r,mul(cj(K(a[2*i],a[2*i+1])),mul(H[i][j],K(b[2*j],b[2*j+1]))));
  return r;
 }
 bool cert(double bound,int detlim,int id){
  vs.clear();rec(13,bound);vector<W> w,gw;vector<long> d; size_t n=vs.size();
  for(auto &u:vs){K v=ip(u,u);if(v.b||v.a<=0)abort(); if(v.a<=2){cout<<id<<" norm "<<v.a;for(int x:u)cout<<" "<<x;cout<<"\n";return true;}d.push_back(v.a);
   W a{},b{};for(int i=0;i<7;i++)a[i]=z(K(u[2*i],u[2*i+1]));for(int i=0;i<7;i++)for(int j=0;j<7;j++)b[i]+=G[i][j]*a[j];w.push_back(a);gw.push_back(b);}
  for(size_t i=0;i<n;i++)for(size_t j=i+1;j<n;j++){
   long th=d[i]*d[j];Z t=0;for(int k=0;k<7;k++)t+=conj(w[i][k])*gw[j][k];
   double a=th-std::norm(t);if(a<.5||a>detlim+.5)continue;
   K h=ip(vs[i],vs[j]);long det=th-norm(h);
   if(det<=0||det>detlim)continue;
   cout<<id<<" minor "<<det<<" "<<d[i]<<" "<<d[j]<<" "<<h.a<<" "<<h.b;for(int a:vs[i])cout<<" "<<a;for(int a:vs[j])cout<<" "<<a;cout<<"\n";return true;
  }return false;
 }
};
int main(){ios::sync_with_stdio(false);int i,aut,n1,n2;while(cin>>i>>aut>>n1>>n2){Job j;for(int a=0;a<7;a++)for(int b=0;b<=a;b++){long u,v; cin>>u>>v;j.H[a][b]=K(u,v);j.H[b][a]=cj(j.H[a][b]);}
 if(aut>2){if(aut%3&&aut%5&&aut%7&&aut%4)cout<<i<<" odd-other "<<aut<<"\n";else cout<<i<<" sym "<<aut<<"\n";continue;}
 j.setup();
 if((n1||n2)&&j.cert(2.0000001,5,i)) continue;
 if(j.cert(4.0000001,5,i)||j.cert(6.0000001,5,i))continue;
 cout<<i<<" remains "<<aut<<"\n";
 }}
