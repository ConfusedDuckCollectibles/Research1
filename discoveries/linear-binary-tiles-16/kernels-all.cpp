#include <bits/stdc++.h>
using namespace std;
int word(string s){int x=stoi(s,nullptr,16);assert(!(x&8));return (x&7)|((x&0xfff0)>>1);}
void fw(vector<int>& a){for(int l=1;l<32768;l*=2)for(int i=0;i<32768;i+=2*l)for(int j=i;j<i+l;j++){auto x=a[j],y=a[j+l];a[j]=x+y;a[j+l]=x-y;}}
int gf2rank(vector<int> a){int p[15]{};int s=0;for(int x:a){while(x){int i=31-__builtin_clz(x);if(!p[i]){p[i]=x;s++;break;}x^=p[i];}}return s;}
int main(int argc,char**argv){
  bool walsh=(argc>1);array<int,16> cnt{};
  ifstream f("perfect15.direct");string line;
  int n=0;
  while(getline(f,line)){
   n++;istringstream in(line);vector<int>C;vector<int>A(32768);
   string h;while(in>>h){int x=word(h);C.push_back(x);assert(!A[x]);A[x]=1;}assert(C.size()==2048);
   for(int y=0;y<32768;y++) {
      int c=A[y];for(int k=0;k<15;k++)c+=A[y^(1<<k)];
      if(!walsh)assert(c==1);
      if(walsh)break;
   }
   vector<int>M;
   if(!walsh){
     for(int y:C){int t=y^C[0];bool good=true;for(int x:C)if(!A[x^t]){good=false;break;}if(good)M.push_back(t);}
   }else{
     fw(A);
     vector<int>S;for(int i=0;i<32768;i++)if(A[i])S.push_back(i);
     int p[15]{}; vector<int>T;
     for(int v:S){while(v){int i=31-__builtin_clz(v);if(!p[i]){p[i]=v;T.push_back(v);break;}v^=p[i];}}
     for(int t=0;t<32768;t++){bool g=true;for(int x:T)if(__builtin_parity(t&x)){g=false;break;}if(g)M.push_back(t);}
   }
   int d=gf2rank(M),span=gf2rank([&](){vector<int> v;for(int x:C)v.push_back(x^C[0]);return v;}());assert(M.size()==(1u<<d));cnt[d]++;
   if(d>=0){sort(M.begin(),M.end());cout<<n<<" "<<d<<" "<<span;for(int v:M)cout<<" "<<v;cout<<"\n";}
  }
  assert(n==5983);
  for(int i=0;i<16;i++)if(cnt[i])cerr<<i<<" "<<cnt[i]<<"\n";
}
