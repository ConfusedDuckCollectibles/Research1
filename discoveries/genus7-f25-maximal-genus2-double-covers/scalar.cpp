#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
struct F{int x,y;};
F unpack(int a){return {a%5,a/5};}
int pack(F a){return a.x+5*a.y;}
F add(F a,F b){return {(a.x+b.x)%5,(a.y+b.y)%5};}
F m(F a,F b){return {(a.x*b.x+2*a.y*b.y)%5,(a.y*b.x+a.x*b.y)%5};}
int expchar(int a){if(!a)return 0;F b=unpack(a),v{1,0};for(int i=0;i<12;i++)v=m(v,b);assert(v.y==0&&(v.x==1||v.x==4));return v.x==1?1:-1;}
int S[25][25];
struct Row{int k,b,w,p,sp[7],skip[6],a[45][6];};
struct Set{array<unsigned char,46>a{};};

struct W{int k,w,a[46][7];};
int main(){
 for(int a=0;a<25;a++)for(int b=0;b<25;b++)S[a][b]=expchar(pack(add(unpack(a),unpack(b))));
 ifstream f("alltasks");int n,d,r,e;f>>n>>d>>r>>e;assert(n==46&&d==1296);
 vector<W>A(r);for(auto&t:A){f>>t.k>>t.w;for(auto &a:t.a)for(int &x:a)f>>x;}
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<r;i++){
  auto &t=A[i];vector<Set> all,first,second;int count[9]{};
  auto form=[&](int h,int a,int b,int c,int d){Set T;
   for(int j=0;j<46;j++){
    auto r=t.a[j];F z=add(add(m(unpack(a),unpack(r[h])),m(unpack(b),unpack(r[h+1]))),m(unpack(c),unpack(r[h+2])));
    if(h)z=add(z,m(unpack(d),unpack(r[6])));
    T.a[j]=pack(z);
   }return T;
  };
  // Visit the three most significant scalar slots in reverse order.
  for(int a=0;a<25;a++)for(int b=0;b<25;b++)for(int c=0;c<25;c++)first.push_back(form(0,a,b,c,0));
  for(int a=0;a<25;a++)for(int b=0;b<25;b++)for(int c=0;c<25;c++)second.push_back(form(3,a,b,c,1));
  for(int a=0;a<25;a++)for(int b=0;b<25;b++)second.push_back(form(3,a,b,1,0));
  for(int a=0;a<25;a++)second.push_back(form(3,a,1,0,0));
  second.push_back(form(3,1,0,0,0));
  for(int a=0;a<25;a++)for(int b=0;b<25;b++)all.push_back(form(0,a,b,1,0));
  for(int a=0;a<25;a++)all.push_back(form(0,a,1,0,0));
  all.push_back(form(0,1,0,0,0));auto zero=form(3,0,0,0,0);
  long long examined=0;
  auto test=[&](const Set&x,const Set&y){
   ++examined;int u=0,v=0;for(int j=0;j<46;j++){auto c=S[x.a[j]][y.a[j]];u+=1-c;v+=1+c;if(u>8&&v>8)return;}
   if(u<=8)count[u]++;
   if(v<=8)count[v]++;
  };
  for(auto&y:second)for(auto&x:first)test(x,y);
  for(auto&x:all)test(x,zero);
  assert(examined==254313151);
  #pragma omp critical
  {cout<<i<<' '<<t.k<<" orbit "<<t.w;for(int c:count)cout<<' '<<c;cout<<endl;}
 }
}
