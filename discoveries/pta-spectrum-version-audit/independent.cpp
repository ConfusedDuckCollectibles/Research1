#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
const double pi=acos(-1), yr=365.25*86400, h0=67.4e3/3.085677581491367e22;
vector<double> read_npy(string p){
 ifstream f(p,ios::binary);unsigned char fixed[10]; 
 f.read(reinterpret_cast<char*>(fixed),10);
 if(!f||fixed[0]!=0x93||fixed[6]!=1)throw runtime_error(p);
 const int size=fixed[8]+256*fixed[9];string head(size,' ');f.read(head.data(),size);
 if(head.find("'<f8'")==string::npos||head.find("False")==string::npos)throw runtime_error(head);
 vector<double> a;for(double d;f.read(reinterpret_cast<char*>(&d),8);)a.push_back(d);
 return a;
}
struct Nodes { vector<double>x,w;explicit Nodes(int n):x(n),w(n){
 for(int q=0;q<(n+1)/2;q++){
   double t=cos(pi*(q+.75)/(n+.5)), slope=0, value;
   for(int it=0;it<100;it++){
     double prev=0, cur=1;
     for(int j=1;j<=n;j++){value=((2*j-1)*t*cur-(j-1)*prev)/j;prev=cur;cur=value;}
     slope=n*(t*cur-prev)/(t*t-1);
     double step=cur/slope;t-=step;if(abs(step)<2e-15)break;
   }
   x[q]=(1-t)/2;x[n-1-q]=(1+t)/2;
   w[q]=w[n-1-q]=1/((1-t*t)*slope*slope);
 }
}};
const array<int,5> tails={0,1,2,3,5};
struct Dataset{
 vector<double> nu,g,L;explicit Dataset(string dir):nu(read_npy(dir+"/freqs.npy")),g(read_npy(dir+"/log10rhogrid.npy")),L(read_npy(dir+"/density.npy")){
  if(nu.size()!=30||g.size()!=10000||L.size()!=300000)throw runtime_error("shape");
 }
 array<array<double,5>,2> integrate(int model,const Nodes& n){
   array<array<long double,5>,2> total{};
   const size_t NN=n.x.size(), mMax=model?NN:1, bMax=model>=2?NN:1;
   vector<double> profiles(nu.size());
   vector<double> table(nu.size());
   for(int i=0;i<30;i++)table[i]=nu[0]/(12*pi*pi*pow(nu[i],3));
   const double dlog=g[1]-g[0];
   for(size_t b=0;b<mMax;b++)for(size_t c=0;c<bMax;c++){
     double power; 
     for(int i=0;i<30;i++){
       const double f=nu[i], fY=f*yr;
       if(model==3){
        const double y=f/pow(10.,-9+2*n.x[b]), post=2+2*n.x[c];
        const double Omega=(3+post)*pow(y,3)/(post+3*pow(y,3+post));
        power=table[i]*3*h0*h0/(2*pi*pi*f*f)*Omega;
       }else{
        const double gamma=model==1?7*n.x[b]:13./3;
        power=table[i]*pow(fY,3.-gamma);
        if(model==2)power/=1+pow(pow(10.,-9.4+1.4*n.x[b])/f,4*n.x[c]);
       }
       profiles[i]=log10(sqrt(power));
     }
     const double prior=(model?n.w[b]:1)*(model>=2?n.w[c]:1);
     for(size_t a=0;a<NN;a++){
       const double logamp=model==3?-6+3.5*n.x[a]:-17+3*n.x[a];
       double sum=0.;bool in=true;
       array<double,5> parts{};
       array<bool,5> viable{}; viable.fill(true);
       for(int i=29;i>=0;i--){
        double t=(logamp+profiles[i]-g[0])/dlog;
        if(t<0 || t>9999) in=false;
        t=clamp(t,0.,9999.); int j=min(9998,int(t)); const double l=L[10000*i+j],u=L[10000*i+j+1];
        sum+=l+(t-j)*(u-l);
        for(int q=0;q<5;q++)if(i==tails[q]){parts[q]=sum;viable[q]=in;}
       }
       const double weight=prior*n.w[a];
       for(int q=0;q<5;q++){
        long double qval=exp(parts[q])*weight;
        total[0][q]+=qval;
        if(viable[q])total[1][q]+=qval;
       }
     }
   }
   array<array<double,5>,2> out{};
   for(int i=0;i<2;i++)for(int j=0;j<5;j++)out[i][j]=log(total[i][j]);
   return out;
 }
};
int main(int argc,char**argv){
 if(argc<3)return 2;
 Nodes n(stoi(argv[1]));
 cout<<setprecision(8)<<fixed;
 for(int i=2;i<argc;i++){
  Dataset d(argv[i]);cout<<argv[i]<<endl;auto zero=d.integrate(0,n);
  for(int k=1;k<=3;k++){
   auto r=d.integrate(k,n);
   cout<<k;
   for(int b=0;b<2;b++){cout<<" |";for(int j=0;j<5;j++)cout<<" "<<r[b][j]-zero[b][j];}
   cout<<endl;
  }
 }
}
