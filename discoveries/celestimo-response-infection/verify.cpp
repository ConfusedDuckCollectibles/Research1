#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
using Tab=array<int,6>;
vector<Tab> make(int n,int P,int C,int present,int missing){
 vector<Tab> v;
 for(int plus=0;plus<=missing;plus++){
  const int total=present+plus;
  for(int p=0;p<=P;p++)for(int c=0;c<=C;c++){
   const int u=total-p-c, U=n-P-C;
   if(u<0||u>U) continue;
   v.push_back({U-u,u,P-p,p,C-c,c});
  }
 }
 return v;
}
array<int,2> limits(vector<Tab> const &v){
 array<int,2> r{100000,0};
 for(auto a:v){r[0]=min(r[0],a[4]);r[1]=max(r[1],a[4]);}
 return r;
}
array<int,2> compare(vector<Tab> const &aa,vector<Tab> const &bb,Tab ranks){
 int lo=100000,hi=0;
 for(auto b:bb){
  int counts[6]={};
  for(int j=0;j<6;j++)counts[ranks[j]]+=b[j];
  int twice_coefficient[6]={};int sum=0;
  for(int j=0;j<6;j++){twice_coefficient[j]=sum+counts[j];sum+=2*counts[j];}
  for(auto a:aa){
   int score=0;
   for(int j=0;j<6;j++)score+=a[j]*twice_coefficient[ranks[j]];
   lo=min(lo,score);hi=max(hi,score);
  }
 }
 return {lo,hi};
}
int main(){
 const auto aa=make(204,10,180,71,1), bb=make(200,25,128,34,5);
 assert((limits(aa)==array<int,2>{108,133})&&(limits(bb)==array<int,2>{89,128}));
 assert((compare(aa,bb,{1,0,3,2,5,4})==array<int,2>{41968,50904}));
 assert((compare(aa,bb,{3,0,4,1,5,2})==array<int,2>{36596,43196}));
 assert((compare(aa,bb,{2,0,3,1,4,2})==array<int,2>{37532,45405}));
 auto check=[](int sev,int covid){
  int min=10000,max=0;
  for(int non=0;non<=sev;non++){
    int both=non+covid-sev;
    if(both<0 || both>non || both>covid)continue;
    min=std::min(min,non);max=std::max(max,non);
  }
  return array<int,2>{min,max};
 };
 assert((check(71,34)==array<int,2>{37,71}));
 assert((check(34,11)==array<int,2>{23,34}));
 cout<<"Independent sorted-rank and overlap enumeration agrees.\n";
}
