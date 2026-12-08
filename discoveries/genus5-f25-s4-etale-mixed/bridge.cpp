#define main prior_main
#include "high.cpp"
#undef main
int main(int argc,char**argv){
 string tag=argv[1];base(atoi(argv[1]));Field<2> fld(non2);K=&fld;
 for(int x=1;x<625;x++)for(int i=0;i<3;i++)if(K->pw(x,208)==K->pw(tw[i],208))cl2[x]=i;
 ifstream in("low-input-"+tag+".txt");
 int rt,a,b,n1,n2;P T;array<P,4> ps;
 map<array<int,3>,pair<vector<Point>,vector<Point>>> cache;
 while(in>>rt>>a>>b>>T[0]>>T[1]){
  for(auto& p:ps)in>>p[0]>>p[1];in>>n1>>n2;
  auto key=array<int,3>{a,b,T[0]};
  if(!cache.count(key))cache[key]={prep(K->pts(a,b,true),a),prep(K->pts(a,b),a)};
  auto& [p,w]=cache[key];
  array<R,4> L{},Q{};
  for(int i=0,j=0;i<4;i++){
   auto e=K->eval(ps[i]),f=K->eval(K->translate(ps[i],T,a));
   if(ps[i]==O||(ps[i][0]<25&&ps[i][1]<25))L[j]=e,Q[j++]=f;
   else{
    assert(i+1<4 && K->frob(ps[i])==ps[i+1]);++i;
    for(int k=0;k<5;k++){L[j][k]=e[k]%25;Q[j][k]=f[k]%25;L[j+1][k]=e[k]/25;Q[j+1][k]=f[k]/25;}j+=2;
   }
  }
  R l=kernel(L),r=kernel(Q); int c=-1;
  vector<P> negs;for(P q:ps)negs.push_back(K->translate(q,T,a));
  auto branch=[&](P q){return find(ps.begin(),ps.end(),q)!=ps.end()||find(negs.begin(),negs.end(),q)!=negs.end();};
  for(auto& e:p)if(!branch(e.p)){
   P s=K->translate(e.p,T,a);auto it=find_if(p.begin(),p.end(),[&](const Point& t){return t.p==s;});
   assert(it!=p.end());c=(clbase[ratio(e,l,r)]+clbase[ratio(*it,l,r)])%3;break;
  }
  assert(c>=0);
  int m1=0,m2=0;
  for(auto& e:p)m1+=branch(e.p)?1:((clbase[ratio(e,l,r)]+c)%3==0?3:0);
  for(auto& e:w)m2+=branch(e.p)?1:((cl2[ratio(e,l,r)]+c)%3==0?3:0);
  assert(m1==n1&&m2==n2);
  cout<<"LOW "<<rt<<' '<<a<<' '<<b<<' '<<T[0]<<' '<<n1<<' '<<n2<<' '<<c;
  for(P p:ps)cout<<' '<<p[0]<<' '<<p[1];for(int t:l)cout<<' '<<t;for(int t:r)cout<<' '<<t;cout<<'\n';
 }
}
