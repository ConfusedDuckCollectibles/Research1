// Canonical finite-field section keys in lexicographic coefficient order.
#define main earlier_main
#include "cover.cpp"
#undef main
#include <cstdint>
#include <cstring>
#include <sstream>
using V=array<int,10>;
using U=uint64_t;
unsigned char maps[10][25][12][10][25];
U encode(const V& a){U z=0;for(auto n:a){assert(0<=n&&n<25);z=25*z+n;}return z;}
void init(){
 int ns=1;while(k.chi[ns]!=-1)ns++;
 const auto mul=[&](int a,int b){return k.M[a][b];};
 for(int i=0;i<10;i++)for(int a=1;a<25;a++){
  int id=0;
  for(int e:{1,5})for(int z=1;z<25;z++)if(k.power(z,3)==1)for(int sign:{1,4}){
   const auto f=[&](int j){return mul(k.power(z,j<6?j:j-6),j<6?1:sign);};
   const int leading=mul(k.power(a,e),f(i));
   const int sc=mul(k.inv[leading],k.chi[leading]==1?1:ns);
   assert(k.chi[sc]==1);
   for(int j=0;j<10;j++)for(int x=0;x<25;x++)maps[i][a][id][j][x]=mul(k.power(x,e),mul(f(j),sc));
   id++;
  }
  assert(id==12);
 }
}
U orbit(const V& a){
 int i=9;while(i>=0&&!a[i])i--;
 assert(i>=0);const auto& v=maps[i][a[i]];
 U best=~U(0);
 for(const auto& row:v){
  U z=0;for(int j=0;j<10;j++)z=25*z+row[j][a[j]];
  best=min(best,z);
 }
 return best;
}
int main(int argc,char**argv){
 bool alt=argc==2;
 if(alt)assert(string(argv[1])=="--alternate");
 init();
 string s;vector<U> raw,keys;long long totals=0,reported=0;
 while(getline(cin,s)){
  if(s.rfind("tasks ",0)==0){
   stringstream in(s);string tag;long long t,f,n,v;
   in>>tag>>t>>tag>>f>>tag>>n>>tag>>v;
   assert(in&&tag=="smooth"&&0<t&&0<f&&0<=v&&v<=n);
   totals+=n;reported+=v;continue;
  }
  const char* p=s.c_str();const char* pref="candidate N 61 A";
  assert(strncmp(p,pref,strlen(pref))==0);p+=strlen(pref);
  V a;
  for(int i=0;i<10;i++){
   if(i==6){assert(*p++==' ');assert(*p++=='B');}
   assert(*p++==' ');assert('0'<=*p&&*p<='9');
   int x=*p++-'0';if(*p>='0'&&*p<='9')x=10*x+*p++-'0';
   assert(x<25);a[i]=alt?x%5+5*(2*(x/5)%5):x;
  }
  assert(*p==0);
  raw.push_back(encode(a));keys.push_back(orbit(a));
 }
 assert(size_t(reported)==raw.size());
 sort(raw.begin(),raw.end());
 assert(adjacent_find(raw.begin(),raw.end())==raw.end());
 sort(keys.begin(),keys.end());
 size_t unique=keys.empty()?0:1;
 for(size_t i=1;i<keys.size();i++)unique+=keys[i]!=keys[i-1];
 cerr<<"raw sections "<<totals<<"; smooth sections "<<keys.size()<<"; section orbits "<<unique<<"\n";
 ios::sync_with_stdio(false);
 for(auto u:keys)cout<<u<<'\n';
}
