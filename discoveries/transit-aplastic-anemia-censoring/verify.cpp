#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>
#include <string>
#include <cassert>
using namespace std;
struct Spec {int n; long double p,l,u,pt,ut;};
using Set=set<string>;
Set enumerate(Spec a,int first) {
  Set out;
  // A run of k consecutive events with r at risk telescopes:
  // survival multiplier (r-k)/r, Greenwood increment 1/(r-k)-1/r.
  auto run=[&](auto&& recurse,int r,long double p,long double v,string history,bool init)->void {
    for(int c=(init?first:1);c<r-1;++c) {
      int R=r-c;
      for(int k=1;k<R;++k) {
        long double f=p*(R-k)/R;
        if(100*f<a.p-a.pt-1e-10L) break;
        long double w=v+1.L/(R-k)-1.L/R;
        string h=history+string(c,'C')+string(k,'E');
        if(100*f>a.p+a.pt+1e-10L) {recurse(recurse,R-k,f,w,h,false);continue;}
        long double logH=logl(-logl(f)),delta=1.959963984540054L*sqrtl(w)/(-logl(f));
        long double lower=100*expl(-expl(logH+delta)),upper=100*expl(-expl(logH-delta));
        if(fabsl(lower-a.l)<=.05L+1e-10L && fabsl(upper-a.u)<=a.ut+1e-10L) out.insert(h);
      }
    }
  };
  run(run,a.n,1.L,0.L,"",true);
  return out;
}
int main() {
  Spec b{27,87.4,65.7,95.8,.05,.05}, i{26,39.1,19.9,58,.05,.05},
       ba{23,95.7,72.3,99.4,.05,.05}, ia{25,36,18.2,54.2,.5,.05};
  Set bs{"CCEECCCE"}, is{"CCCEEEEEEEEEEEEEE"}, ias{"EEEEEEEEEEEEEEEE"};
  assert(enumerate(b,0)==bs && enumerate(b,2)==bs);
  assert(enumerate(i,0)==is && enumerate(i,2)==is);
  i.ut=.5;
  Set wide{"CCCEEEEEEEEEEEEEE","EEEEEEECEEEEEEECCCE","EEEEEEEEEEECCEECEE"};
  assert(enumerate(i,0)==wide && enumerate(i,2)==is);
  assert(enumerate(ba,0).empty() && enumerate(ia,0)==ias);
  cout<<"Whole-event-run verifier agreed with both rounding conventions.\n";
}
