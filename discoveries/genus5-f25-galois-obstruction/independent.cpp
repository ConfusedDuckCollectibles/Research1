#include <bits/stdc++.h>
using namespace std;
constexpr int q=25, n=26;
using Array=array<int8_t,n>;
int plusf(int a,int b){return (a%5+b%5)%5+5*((a/5+b/5)%5);}
int timesf(int a,int b){int a0=a%5,a1=a/5,b0=b%5,b1=b/5;return (a0*b0+4*a1*b1)%5+5*((a0*b1+a1*b0+4*a1*b1)%5);}
int opp(int a){return timesf(4,a);}
vector<Array> vals;
vector<int> closed;
Array one;
Array multiply(const Array& a,const Array& b){Array r;for(int i=0;i<n;i++)r[i]=a[i]*b[i];return r;}
int sum(const Array& a){return accumulate(a.begin(),a.end(),0);}
struct Set {
 vector<int> ids;
 Array a;
};
Set make(vector<int> ids){
 auto p=one;for(int i:ids)p=multiply(p,vals[i]);return {ids,p};
}
template<class Fn> void rec(int lo,int hi,int count,vector<int>& v, Fn &fn){if(!count){fn(v);return;}for(int i=lo;i<=hi-count;i++){v.push_back(i);rec(i+1,hi,count-1,v,fn);v.pop_back();}}
template<class Fn>void choose(int lo,int hi,int count,Fn fn){vector<int> v;rec(lo,hi,count,v,fn);}
bool disjoint(const Set&a,const Set&b){for(int x:a.ids)for(int y:b.ids)if(x==y)return false;return true;}
int check(int a,int b,int c){
 int ans=0;for(int s:{1,-1})for(int t:{1,-1})ans=max(ans,26+s*a+t*b+s*t*c);return ans;
}
struct Stat {uint64_t tested=0;int maxn=0;void add(int a,int b,int c){tested++;maxn=max(maxn,check(a,b,c));}};
int main(){
 one.fill(1);
 int ch[q];fill(ch,ch+q,-1);ch[0]=0;for(int y=1;y<q;y++)ch[timesf(y,y)]=1;
 for(int a=0;a<n;a++){
  Array f=one;
  if(a==q)f[q]=0;else for(int x=0;x<q;x++)f[x]=ch[plusf(x,opp(a))];
  vals.push_back(f);
 }
 for(int b=0;b<q;b++)for(int a=0;a<q;a++){
  Array f=one;for(int x=0;x<q;x++)f[x]=ch[plusf(timesf(x,x),plusf(timesf(a,x),b))];
  if(count(f.begin(),f.end(),0)==0){closed.push_back(vals.size());vals.push_back(f);}
 }
 assert(closed.size()==300);
 vector<Set> G2,G3,Eall,P2;
 auto collect=[&](int len,int s,vector<Set>& es){
  choose(0,n,len,[&](const auto& v){auto f=make(v);if(abs(sum(f.a))==s)es.push_back(move(f));});
 };
 collect(6,20,G2);collect(8,30,G3);collect(4,10,Eall);
 auto nr=Eall.size();
 choose(n,n+300,2,[&](const auto& v){auto f=make(v);if(abs(sum(f.a))==10)Eall.push_back(move(f));});
 choose(0,n,2,[&](const auto& v){P2.push_back(make(v));});
 for(int x:closed)P2.push_back(make({x}));
 array<Stat,5> s;
 for(auto &h:G3)for(int c:{2,4})choose(0,8,c,[&](auto const& subset){
  if(c==4&&subset.front()!=0)return;
  vector<int> i,j;
  for(int k=0;k<8;k++)(binary_search(subset.begin(),subset.end(),k)?i:j).push_back(h.ids[k]);
  auto a=make(i),b=make(j);
  s[c==2?0:2].add(sum(a.a),sum(b.a),sum(h.a));
 });
 for(auto &a:G2)for(auto &b:P2)if(disjoint(a,b)){
  s[1].add(sum(a.a),sum(b.a),sum(multiply(a.a,b.a)));
  choose(0,6,2,[&](auto const& subset){
   vector<int> i,j;
   for(int k=0;k<6;k++)(binary_search(subset.begin(),subset.end(),k)?i:j).push_back(a.ids[k]);
   auto x=make(i),y=make(j);
   s[4].add(sum(multiply(x.a,b.a)),sum(a.a),sum(multiply(y.a,b.a)));
  });
 }
 for(size_t i=0;i<Eall.size();i++)for(size_t j=0;j<i;j++)if(disjoint(Eall[i],Eall[j])){
  auto& a=Eall[i].a;auto& b=Eall[j].a;
  s[3].add(sum(a),sum(b),sum(multiply(a,b)));
 }
 cout<<"maximal branch sets: genus2 "<<G2.size()<<", genus3 "<<G3.size()<<", elliptic split "<<nr<<", elliptic two pairs "<<Eall.size()-nr<<'\n';
 for(unsigned i=0;i<s.size();i++)cout<<i<<' '<<s[i].tested<<' '<<s[i].maxn<<" 0\n";
 assert(s[0].tested==0 && s[1].maxn<=52 && s[2].tested==0 && s[3].maxn<=64 && s[4].maxn<=68);
}
