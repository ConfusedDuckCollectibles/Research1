#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <set>
#include <algorithm>
#include <vector>
#include <stdexcept>
using namespace std;
using I=__int128_t;
using P=vector<I>;
I mul(I a,I b){I out;if(__builtin_mul_overflow(a,b,&out))throw overflow_error("polynomial product");return out;}
I add(I a,I b){I out;if(__builtin_add_overflow(a,b,&out))throw overflow_error("polynomial sum");return out;}
I sub(I a,I b){I out;if(__builtin_sub_overflow(a,b,&out))throw overflow_error("polynomial difference");return out;}
I ab(I a){return a<0?sub(0,a):a;}
I gcd(I a,I b){a=ab(a);b=ab(b);while(b){I r=a%b;a=b;b=r;}return a;}
I val(const P &a,int x){I q=0;for(I t:a)q=add(mul(q,x),t);return q;}
P remainder(P a,const P& b){
 I scaling=ab(b[0]);
 while(a.size()>=b.size()){
   I fac=b[0]<0?sub(0,a[0]):a[0];
   I g=0;
   for(size_t i=0;i<a.size();i++){
     a[i]=sub(mul(a[i],scaling),i<b.size()?mul(fac,b[i]):0);
     g=gcd(g,a[i]);
   }
   a.erase(a.begin(),find_if(a.begin(),a.end(),[](I x){return x!=0;}));
   if(g>1)for(I &x:a)x/=g;
 }
 return a;
}
int variation(const vector<P>& s,int a){
 int r=0,prev=0;
 for(auto &p:s){
  I u=val(p,a);int sign=(u>0)-(u<0);
  if(sign){r+=(prev&&prev!=sign);prev=sign;}
 }
 return r;
}
bool allreal(P a){
 while(a.size()>1&&!a.back())a.pop_back();
 while(a.size()>1&&!val(a,20)){
  P d{a[0]};
  for(size_t i=1;i+1<a.size();i++)d.push_back(add(mul(d.back(),20),a[i]));
  assert(add(mul(d.back(),20),a.back())==0);
  a=d;
 }
 if(a.size()<2)return true;
 P d;
 for(size_t i=0;i+1<a.size();i++)d.push_back(mul(a[i],a.size()-1-i));
 vector<P> s{a,d};
 while(s.back().size()>1){
  P r=remainder(s[s.size()-2],s.back());
  if(r.empty())break;
  for(I &u:r)u=sub(0,u);
  s.push_back(r);
 }
 return variation(s,0)-variation(s,20)==int(a.size()-s.back().size());
}
int ipow(int n,int k){int p=1;while(k--)p*=n;return p;}
int main(int argc,char** argv){
 int d=argc>1?stoi(argv[1]):22;
 assert(d==19||d==22||d==25||d==28);
 constexpr int fact[6]={1,1,2,6,24,120},c[6]={1,5,10,10,5,1};
 int mod[6]={1,-10,29,-25,0,0};
 vector<vector<int>> all{{1,-d}};
 int first=2;
 if(argc>2){
  set<pair<int,int>> seen;
  int a,b;all.clear();
  while(cin>>a>>b)if(seen.emplace(a,b).second)all.push_back({1,-d,a,b});
  first=4;
 }
 for(int j=first;j<=5;j++){
  int cap=c[j]*ipow(d,j)/ipow(5,j);
  int residue=((j%2?-mod[j]:mod[j])%3+3)%3;
  vector<vector<int>> out;
  for(auto p:all)for(int e=residue;e<=cap;e+=3){
   p.resize(j+1);
   p[j]=j%2?-e:e;
   P a;
   for(int k=0;k<=j;k++)a.push_back(p[k]*(fact[5-k]/fact[j-k]));
   if(allreal(a))out.push_back(p);
  }
  all.swap(out);
 }
 cerr<<"exact real polynomials "<<all.size()<<endl;
 for(auto &p:all){for(int s:p)cout<<s<<" ";cout<<'\n';}
}
