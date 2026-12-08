#include <sstream>
#define main prior_main
#include "high.cpp"
#undef main
int main(int argc,char**argv){
 int d=atoi(argv[1]);base(d);Field<4> k(non2);
 vector<int> cube(k.q);for(int r=1;r<k.q;r++)cube[k.mul(k.mul(r,r),r)]=1;
 map<array<int,3>,set<int>> target;ifstream ff("lowfourth-targets.txt");int n1,n2,n3,n4;
 while(ff>>n1>>n2>>n3>>n4)target[{n1,n2,n3}].insert(n4);
 ifstream f(string("lowthird")+argv[1]+".txt");string s;
 map<pair<int,int>,vector<Point>> saved;
 auto E=[&](int a,int b)->vector<Point>&{
  auto key=pair{a,b};if(saved.count(key))return saved[key];
  auto& out=saved[key];
  for(auto p:k.pts(a,b)){
   R de{};if(p!=O){int x=p[0],y=p[1];
    if(y){int u=k.mul(k.add(k.scl[k.mul(x,x)][3],a),k.inv[k.scl[y][2]]);
      de={0,1,u,k.scl[x][2],k.add(y,k.mul(x,u))};}
    else de={0,0,1,0,x};
   }
   out.push_back({p,k.eval(p),de});
  }
  return out;
 };
 map<array<int,4>,long long> h1,h2;
 while(getline(f,s)){
  if(s.rfind("THIRD LOW ",0))continue;
  istringstream z(s.substr(10));int t,a,b,T,c;R l,r;array<P,4> ps;
  z>>t>>a>>b>>T>>n1>>n2>>c;for(P& p:ps)z>>p[0]>>p[1];for(int& e:l)z>>e;for(int& e:r)z>>e;z>>n3;
  auto key=array<int,3>{n1,n2,n3};
  assert(target.count(key));n4=0;int branches=0;
  vector<P> br;for(P p:ps){if(p!=O)for(int& u:p)u=u%25+625*(u/25); assert(p==O||k.mul(p[1],p[1])==k.poly(p[0],a,b));br.push_back(p);br.push_back(k.translate(p,{T,0},a));}
  assert((int)br.size()==8);
  for(const auto& o:E(a,b)){
   if(find(br.begin(),br.end(),o.p)!=br.end()){n4++;branches++;continue;}
   int vv,e;
   if(o.p==O){
    int j=leading(l),jj=leading(r);assert(j==jj);vv=l[j];e=r[jj];
   }else{
    auto dot=[&](const R& a,const R& b){int s=0;for(int i=0;i<5;i++)s=k.add(s,k.scl[b[i]][a[i]]);return s;};
    vv=dot(l,o.eval);e=dot(r,o.eval);
    if(!vv&&!e){vv=dot(l,o.der);e=dot(r,o.der);}
   }
   assert(vv&&e);
   n4+=3*cube[k.mul(k.scl[vv][tw[c]],k.inv[e])];
  }
  assert(branches==8);
  h1[{t,n1,n2,n3}]++;
  if(target.at(key).count(n4)){
    h2[{t,n1,n2,n3}]++;
    cout<<"FOURTH "<<s<<' '<<n4<<endl;
  }
 }
 for(auto [k,v]:h1)cout<<"COUNT "<<k[0]<<' '<<k[1]<<' '<<k[2]<<' '<<k[3]<<' '<<v<<' '<<h2[k]<<endl;
}
