#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
#include <cstdlib>
using namespace std;
constexpr int K=4;
constexpr double G=43007., SQPIINV2=1.1283791670955125739, SQ2=1.4142135623730950488;
struct V {double x,y,z; V operator+(V b)const{return {x+b.x,y+b.y,z+b.z};}
 V operator-(V b)const{return {x-b.x,y-b.y,z-b.z};} V operator*(double a)const{return {a*x,a*y,a*z};}
 void operator+=(V b){*this=*this+b;} double sq()const{return x*x+y*y+z*z;}};
struct B {V p,v;double m,rs,r200,vmax,gc,eps;};
using S=array<B,K>;
using W=array<V,K>;
W force(const S&s,double soft,bool clip,bool &neg){
 W out{};
 for(int i=0;i<K;i++)for(int j=0;j<i;j++){
   if(!(s[i].m>0&&s[j].m>0)) continue;
   V dx=s[j].p-s[i].p;
   double rr=dx.sq(), rsoft=rr+soft*soft;
   V grav=dx*(G/(rsoft*sqrt(rsoft)));
   out[i]+=grav*s[j].m;out[j]+=grav*(-s[i].m);
   int a = (s[i].m<s[j].m)?i:j,b=i+j-a;
   if(s[a].m==s[b].m||rr>=s[b].r200*s[b].r200)continue;
   double r=max(10.,sqrt(rr));
   const double rrlog=log(r/s[a].eps); if(rrlog<0)neg=true;
   if(clip&&rrlog<0)continue;
   V v=s[a].v-s[b].v;
   double vr=sqrt(v.sq()),qr=max(vr,5.);
   double rtrs=r+s[b].rs, rrs=r/s[b].rs;
   double rho=s[b].m/(4.*acos(-1.)*s[b].gc*r*rtrs*rtrs);
   double sig=s[b].vmax*1.4393*pow(rrs,.354)/(1.+1.1756*pow(rrs,.725));
   double y=vr/(SQ2*sig), integral=erf(y)-SQPIINV2*y*exp(-y*y);
   V df=v*(4.*acos(-1.)*G*G*rrlog*s[a].m*rho*integral/(qr*qr*qr));
   double total=s[a].m+s[b].m;
   out[a]+=df*(-s[b].m/total);out[b]+=df*(s[a].m/total);
 }
 return out;
}
void mix(B& a,B& b,bool update){
 double n=a.m+b.m,u=b.m/n;
 a.p=a.p*(1-u)+b.p*u;a.v=a.v*(1-u)+b.v*u;
 if(update){double s=cbrt(n/a.m);a.rs*=s;a.r200*=s;a.vmax*=s;a.eps=a.rs>8?2.2*a.rs-14.:.45*a.rs;}
 a.m=n;b.m=0;
}
array<double,4> track(S s,double dt,double end,double rt,double soft,bool clip,bool update){
 bool neg=false;W acc=force(s,soft,clip,neg);V baryv{}; double total=0;
 for(const auto& b:s){baryv+=b.v*b.m;total+=b.m;}for(auto& b:s)b.v+=baryv*(-1./total);
 double low=1e10;
 for(int i=0;i<int(ceil(end/dt));i++){
    for(int k=0;k<K;k++){s[k].v+=acc[k]*(dt*.5);s[k].p+=s[k].v*dt;}
    acc=force(s,soft,clip,neg);for(int k=0;k<K;k++)s[k].v+=acc[k]*(dt*.5);
    low=min(low,sqrt((s[0].p-s[1].p).sq()));
    for(int q=0;q<K;q++)for(int r=0;r<q;r++)if(s[q].m>0 && s[r].m>0 && (s[q].p-s[r].p).sq()<rt*rt){
      if(q==1&&r==0)return {i*dt,neg?1.:0.,low,1.};
      if(s[q].m>s[r].m)mix(s[q],s[r],update);else mix(s[r],s[q],update);
      if(s[0].m==0||s[1].m==0)return {i*dt,neg?1.:0.,low,0.};
    }
 }
 return {-1.,neg?1.:0.,low,0.};
}
int main(int argc,char**argv){
 if(argc!=8)return 2;
 ifstream f(argv[1],ios::binary); int64_t n=0; f.read(reinterpret_cast<char*>(&n),sizeof(n)); if(n<=0) return 3;
 vector<S> ss(n); f.read((char*)ss.data(),n*sizeof(S)); if(!f) return 4;
 double dt=atof(argv[2]),end=atof(argv[3]),rt=atof(argv[4]),soft=atof(argv[5]);bool clip=atoi(argv[6]),update=atoi(argv[7]);
 vector<array<double,4>> r(n);
 #pragma omp parallel for schedule(static)
 for(int64_t i=0;i<n;i++) r[i]=track(ss[i],dt,end,rt,soft,clip,update);
 for(const auto& a:r) cout<<setprecision(10)<<a[0]<<' '<<a[1]<<' '<<a[2]<<' '<<a[3]<<'\n';
}
