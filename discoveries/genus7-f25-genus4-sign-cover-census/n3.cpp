#define main cover_main
#include "cover.cpp"
#undef main
#include <cstdint>
#include "smooth.hpp"
int main(int ac,char**av){
 int id=stoi(av[1]); Ext e(1),w(3);
 vector<Pt> reps;set<Pt> seen;int z=2;while(k.power(z,3)!=1)z++;
 for(auto p:points(e))if(add(add(p,p),p)==O&&!seen.contains(p)){
   reps.push_back(p);if(p!=O)for(int a=0,zz=1;a<3;a++,zz=k.M[z][zz])for(int b:{p.second,k.N[p.second]})seen.insert({k.M[p.first][zz],b});else seen.insert(p);
 }
 auto rr=mat(reps[id],w);auto pp=points(w);assert(pp.size()==15876);
 vector<array<array<uint32_t,25>,6>> products;
 vector<int> fr(w.size);
 for(int i=0;i<w.size;i++)fr[i]=w.pow(i,25);
 auto pack=[](int x){uint32_t p=0;for(int j=0;j<6;j++,x/=5)p|=uint32_t(x%5)<<(5*j);return p;};
 array<int,32768> tab{};
 for(int j=0;j<32768;j++)tab[j]=(j%32)%5+5*(((j>>5)%32)%5)+25*(((j>>10)%32)%5);
 for(int i=1;i<(int)pp.size();i++){
  auto [x,y]=pp[i];Pt a{fr[x],fr[y]},b{fr[a.first],fr[a.second]};
  if(pp[i]==a||pp[i]>a||pp[i]>b)continue;
  array<array<uint32_t,25>,6> m{};
  for(int j=0;j<6;j++)for(int c=0;c<25;c++)m[j][c]=pack(w.scalar(rr[i][j],c));
  products.push_back(m);
 }
 assert(products.size()==5280);
 set<array<int,6>> allowed;ifstream in("patterns.txt");int a,b,c,r,s,u;
 while(in>>a>>b>>c>>r>>s>>u)allowed.insert({a,b,c,r,s,u});
 vector<uint32_t> prefix(products.size());int prev=-1,id2,x,y,sgn,n1,n2,z1,z2,n=0;
 while(cin>>id2>>x>>y>>sgn>>n1>>n2>>z1>>z2){
  assert(id2==id);
  if(prev!=x){
    prev=x;int i=x/625,j=(x/25)%25,k=x%25;
    for(int a=0;a<(int)products.size();a++){
      auto &M=products[a];prefix[a]=M[0][i]+M[1][j]+M[2][k];
    }
  }
  int i=y/625,j=(y/25)%25,k=y%25;int sum=0,z3=0;
  for(int a=0;a<(int)products.size();a++){
   auto &M=products[a];uint32_t u=prefix[a]+M[3][i]+M[4][j]+M[5][k];
   int v=tab[u&32767]+125*tab[u>>15];sum+=w.leg[v];z3+=!v;
  }
  int n3=15876+n1-36+3*(sgn?-sum:sum);
  if(allowed.contains({n1,n2,n3,z1,z2,z3}) && smooth(reps[id],Row{x/625,(x/25)%25,x%25,y/625,(y/25)%25,y%25})){n++;cout<<id<<" "<<x<<" "<<y<<" "<<sgn<<" "<<n1<<" "<<n2<<" "<<n3<<" "<<z1<<" "<<z2<<" "<<z3<<"\n";}
 }
 cerr<<id<<" passed n3 "<<n<<endl;
}
