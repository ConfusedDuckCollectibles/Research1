#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>
#include <vector>
#include <iomanip>
using namespace std;
int main(int argc,char**argv){
 int n,d;cin>>n>>d; vector<double> y(d),is(d); vector<vector<double>> x(n,vector<double>(d));
 for(int k=0;k<d;++k){double v;cin>>y[k]>>v;is[k]=1.0/(8*v);for(int j=0;j<n;++j)cin>>x[j][k];}
 vector<double> alpha(n,1.0); if(argc>3)for(double&a:alpha)cin>>a;
 int N=atoi(argv[2]); mt19937_64 gen(strtoull(argv[1],nullptr,10));
 uniform_real_distribution<double> U; uniform_int_distribution<int>A(0,n-1),B(0,n-2);
 vector<double> w(n),r=y,rr(d);double sum=0;
 for(int j=0;j<n;++j){gamma_distribution<double> G(alpha[j]); w[j]=G(gen);sum+=w[j];}for(double&v:w)v/=sum;
 for(int i=0;i<n;++i)for(int k=0;k<d;++k)r[k]-=w[i]*x[i][k];
 auto ll=[&](const auto&q){double v=0;for(int k=0;k<d;++k)v+=log1p(q[k]*q[k]*is[k]);return -3.5*v;};
 double logp=ll(r);int m=0;
 cout<<setprecision(9);
 for(int it=0;it<N;++it){
  int i=A(gen),j=B(gen);j+=(j>=i);
  double t=(w[i]+w[j])*U(gen)-w[i];
  for(int k=0;k<d;++k)rr[k]=r[k]+t*(x[j][k]-x[i][k]);
  double tlog=ll(rr);
  double ratio=tlog-logp;
  if(alpha[i]!=1)ratio+=(alpha[i]-1)*log1p(t/w[i]);
  if(alpha[j]!=1)ratio+=(alpha[j]-1)*log1p(-t/w[j]);
  if(log(1-U(gen))<=ratio){w[i]+=t;w[j]-=t;r.swap(rr);logp=tlog;++m;}
  if(it>N/5&&it%60==0){for(double v:w)cout<<v<<' ';cout<<'\n';}
 }
 cerr<<double(m)/N<<'\n';
}
