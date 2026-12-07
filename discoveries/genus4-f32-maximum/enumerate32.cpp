#include <array>
#include <iostream>
#include <fstream>
#include <vector>
using namespace std;
using A=array<int,5>;
int M[32][32], I[32]; 
int mul(int a,int b){int c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&32)a^=37;}return c;}
long long hist[1937];
int main(){
 for(int a=0;a<32;++a)for(int b=0;b<32;++b)M[a][b]=mul(a,b);
 for(int a=1;a<32;++a)for(int b=1;b<32;++b)if(M[a][b]==1)I[a]=b;
 vector<A> v;A p;ifstream f("eval32.txt");
 while(f>>p[0]>>p[1]>>p[2]>>p[3]>>p[4])v.push_back(p);
 if(v.size()!=1936)return 1;
 // For a leading 1, each suffix up to the last term contributes
 // to the whole last-coordinate scan via one histogram update.
 for(int i=0;i<5;++i){
  int done=1; for(int j=i+1;j<4;++j)done*=32;
  for(int n=0;n<done;++n){
   A c{};c[i]=1;
   for(int j=i+1,m=n;j<4;++j,m>>=5)c[j]=m&31;
   int cnt[32]={},all=0;
   for(A r:v){
    int a=r[i];
    for(int j=i+1;j<4;++j)a^=M[r[j]][c[j]];
    if(i==4||!r[4])all+=a==0;
    else{int b=I[r[4]]; ++cnt[M[a][b]];}
   }
   for(int t=0;t<(i==4?1:32);++t){
    int k=all+cnt[t]; ++hist[k];
    if(k>=70)cout<<k<<' '<<c[0]<<' '<<c[1]<<' '<<c[2]<<' '<<c[3]<<' '<<(i==4?1:t)<<'\n';
   }
  }
 }
 for(int i=0;i<1937;++i)if(hist[i])cerr<<i<<' '<<hist[i]<<'\n';
}
