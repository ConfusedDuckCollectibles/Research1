// Independent certificate replay. Build: c++ -O3 -std=c++17 verify.cpp -o verify
// Run: ./verify /path/to/bolometric_lightcurve_faraway_60565.58.txt
#include <cmath>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <limits>
#include <sstream>
#include <string>
#include <vector>
using F=long double;
F gamma_fraction(F s,F t){
    return -std::expm1(-s*s/(t*t));
}
F nickel(F t,F s){
    const auto n=std::exp(-t/8.76L),c=std::exp(-t/111.4L);
    return (6.54L*n+1.38L*c)*gamma_fraction(s,t)+.0464L*(c-n);
}
int main(int argc,char**argv) {
    if(argc!=2) return 1;
    std::ifstream stream(argv[1]); std::string row;
    F date,l,e,prior_t=0,prior_l=0,inte=0,T=0,final_l=0; int count=0;
    while(std::getline(stream,row)){
        if(row.empty() || row[0]=='#') continue;
        std::istringstream in(row); if(!(in>>date>>l>>e)) return 2;
        const F t=date-60565.58L;
        if(count++>0) inte+=(t-prior_t)*(t*l+prior_t*prior_l)/2;
        else if(std::abs(t)>1e-8L) return 2;
        prior_t=T=t; prior_l=final_l=l;
    }
    if(count<2 || std::abs(T-56)>1e-8L) return 2;
    const F W=60766.3396L-60565.58L;
    const F X=inte/(1000*final_l),Y=1.45e39L/final_l;
    // Independently choose different time partition. Bound positron integral
    // below by taking Co at the cell's right and Ni at its left endpoint.
    constexpr int nt=10000;
    std::vector<F> t(nt),g(nt);
    F part=0;
    for(int k=0;k<nt;++k){
        F a=T*k/nt,b=T*(k+1)/nt,w=(b*b-a*a)/2;
        t[k]=b;
        g[k]=w*(6.54L*std::exp(-b/8.76L)+1.38L*std::exp(-b/111.4L));
        part+=w*.0464L*(std::exp(-b/111.4L)-std::exp(-a/8.76L));
    }
    F slack1=1,slack2=1;
    for(int j=0;j<=45000;++j) {
        F s=F(j)/100, upper=j==45000?std::numeric_limits<F>::infinity():F(j+1)/100;
        F lower=part;
        for(int k=0;k<nt;++k) lower+=g[k]*gamma_fraction(s,t[k]);
        F a=lower/(1000*nickel(T,upper)), b=nickel(W,s)/nickel(T,upper);
        int low=(j<4500);
        slack1=std::min(slack1,.898L*a+17.22L*b-3.33262L-low);
        slack2=std::min(slack2,.794L*a+7.74L*b-2.50336L-low);
    }
    std::cout<<std::setprecision(12)<<"ratios "<<X<<" "<<Y<<" min slacks "<<slack1<<" "<<slack2<<"\n";
    if(slack1<=1e-8L || slack2<=1e-8L) return 3;
    const F u0=.898L*X+17.22L*Y-3.33262L;
    const F u1=.794L*X*1.05L+7.74L*Y*1.10L-2.50336L;
    const F u2=.794L*X*1.10L+7.74L*Y*1.20L-2.50336L;
    std::cout<<"upper (fractions) "<<u0<<" "<<u1<<" "<<u2<<"\n";
    return !(u0<.0061L && u1<.1773L && u2<.3256L);
}
