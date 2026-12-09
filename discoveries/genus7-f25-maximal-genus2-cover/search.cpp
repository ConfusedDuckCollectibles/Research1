#include <array>
#include <vector>
#include <fstream>
#include <iostream>
#include <algorithm>
#include <stdexcept>
#include <cassert>
#include <omp.h>
using namespace std;
using Pt=array<unsigned char,46>;
using Word=array<unsigned char,7>;
int add[25][25],mul[25][25];
int penalty[25];
using System=array<Word,46>;
int main(){
 for(int a=0;a<25;a++)for(int b=0;b<25;b++){
  add[a][b]=(a%5+b%5)%5+5*((a/5+b/5)%5);
  mul[a][b]=(a%5*(b%5)+2*(a/5)*(b/5))%5+5*((a%5*(b/5)+a/5*(b%5))%5);
 }
 fill(penalty,penalty+25,2);penalty[0]=1;
 for(int a=1;a<25;a++)penalty[mul[a][a]]=0;
 vector<int> allowed{0};for(int a=1;a<25;a++)if(!penalty[a])allowed.push_back(a);
 ifstream f("near86.bin",ios::binary);vector<System> systems;
 for(System A;f.read((char*)&A,sizeof(System));)systems.push_back(A);
 assert(f.eof()&&!f.gcount()&&(systems.size()==44||systems.size()==5184));
 vector<array<long long,8>> cnt(systems.size());
 vector<vector<Word>> near(systems.size());
 #pragma omp parallel for schedule(dynamic)
 for(unsigned si=0;si<systems.size();si++){
  const auto &S=systems[si];
  for(int i=0;i<7;i++)for(int j=0;j<7;j++)assert(S[i][j]==(i==j));
  Word codes{};
  for(int first=0;first<7;first++){
   auto all=[&](int u,int v){
    vector<pair<Word,Pt>> vv;
    Word w{};
    if(first>=u&&first<v)w[first]=1;
    auto walk=[&](auto &self,int i)->void{
     if(i>=v){
      Pt r{};
      for(int j=0;j<46;j++)for(int h=u;h<v;h++)r[j]=add[r[j]][mul[S[j][h]][w[h]]];
      vv.emplace_back(w,r);return;
     }
     if(i<=first)self(self,i+1);
     else for(int h:allowed){w[i]=h;self(self,i+1);}
    };
    walk(walk,u);
    return vv;
   };
   auto L=all(0,4), R=all(4,7);
   int pre=first;
   for(const auto &[lu,l]:L)for(const auto &[ru,r]:R){
    int cost=pre;
    for(int j=first+1;j<7;j++)cost+=penalty[lu[j]+ru[j]];
    for(int j=7;j<46&&cost<=7;j++)cost+=penalty[add[l[j]][r[j]]];
    if(cost<=7){
     cnt[si][cost]++;
     if(cost==7){
      for(int j=0;j<7;j++)codes[j]=lu[j]+ru[j];
      near[si].push_back(codes);
     }
    }
   }
  }
 }
 array<long long,8> all{};
 size_t nout=0;
 for(unsigned k=0;k<systems.size();k++){
  long long n=0;for(int i=0;i<8;i++){n+=cnt[k][i];all[i]+=cnt[k][i];}
  assert(n==651&&cnt[k][5]==0&&cnt[k][6]==0&&cnt[k][7]==0);cout<<k;for(auto a:cnt[k])cout<<" "<<a;
  cout<<endl;
  for(auto a:near[k]){cout<<"TARGET "<<k;for(auto v:a)cout<<" "<<int(v);cout<<endl;nout++;}
 }
 cout<<"Total";for(auto c:all)cout<<" "<<c;cout<<endl;
}
