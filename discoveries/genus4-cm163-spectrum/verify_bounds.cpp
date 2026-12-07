#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
using U=std::uint64_t; using Wide=__uint128_t;
U power(U a,U d,U n){U r=1;for(;d;d>>=1,a=(Wide)a*a%n)if(d&1)r=(Wide)r*a%n;return r;}
bool prime(U n){
 if(n<2)return false;
 for(U p:{2,3,5,7,11,13,17,19,23,29,31,37})if(n%p==0)return n==p;
 U d=n-1,s=0; while(!(d&1)){d>>=1;++s;}
 for(U a:{2ULL,325ULL,9375ULL,28178ULL,450775ULL,9780504ULL,1795265022ULL}){
  if(a%n==0)continue;
  U x=power(a%n,d,n);
  if(x==1||x==n-1)continue;
  bool found=false;
  for(U j=1;j<s;++j){x=(Wide)x*x%n;if(x==n-1){found=true;break;}}
  if(!found)return false;
 }
 return true;
}
int main(int argc,char**argv){
 assert(argc==2);
 std::ifstream f(argv[1]);assert(f.is_open());
 std::set<U> exceptions;
 for(std::string line;std::getline(f,line);){
  std::istringstream in(line);U p;in>>p;assert(in&&exceptions.insert(p).second);
 }
 std::cout<<"field,trace_m,upper_bound\n";
 for(U m=1;true;m+=2){
  U p=(m*m+163)/4;
  if(p>1000000000000ULL)break;
  if(4*p>=(m+1)*(m+1)||!prime(p))continue;
  std::cout<<p<<","<<m<<","<<(p+4*m+(exceptions.erase(p)?1:-1))<<"\n";
 }
 assert(exceptions.empty());
}
