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

int main(){
 ios::sync_with_stdio(false);
 init();
 string s;
 vector<U> out;
 uint64_t expected=0;
 while(getline(cin,s)){
  if(s.rfind("tasks ",0)==0){
   stringstream in(s);string tag;long long t,f,n,v;
   in>>tag>>t>>tag>>f>>tag>>n>>tag>>v;
   assert(in&&tag=="smooth"&&0<t&&0<f&&0<=v&&v<=n);
   expected+=v;continue;
  }
  stringstream in(s);string a,b,t;int n;
  in>>t>>a>>n>>b;assert(t=="candidate"&&a=="N"&&b=="A"&&n==58);
  V co;
  for(int j=0;j<6;j++)in>>co[j];
  in>>t;assert(t=="B");
  for(int j=6;j<10;j++)in>>co[j];
  assert(in);
  out.push_back(orbit(co));
 }
 assert(expected==out.size());
 sort(out.begin(),out.end());
 for(size_t i=0;i<out.size();){
   const auto h=out[i];size_t j=i+1;
   while(j<out.size()&&out[j]==h)j++;
   V a;auto m=h;
   for(int x=9;x>=0;x--){a[x]=m%25;m/=25;}
   assert(h==orbit(a));
   cout<<(j-i)<<" candidate N 58 A";
   for(int x=0;x<6;x++)cout<<" "<<a[x];
   cout<<" B";for(int x=6;x<10;x++)cout<<" "<<a[x];
   cout<<char(10);
   i=j;
 }
}
