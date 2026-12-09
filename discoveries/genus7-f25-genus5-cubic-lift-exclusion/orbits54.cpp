#define G5_LIBRARY
#include "cover54.cpp"
using Mat8=array<R8,8>;
Mat8 translate(Pt p,Pt q){
 Ext e(1);
 auto pp=points(e);auto M=basis(p,e);
 if(q==O){Mat8 out{};for(int i=0;i<8;i++)out[i][i]=1;return out;}
 vector<array<int,16>> rows;
 for(int j=0;j<(int)pp.size();j++){
  Pt v=pp[j],w=add(v,q);
  if(v==O||v==p||w==O||w==p)continue;
  auto [x,y]=v;int d=k.A[x][k.N[q.first]], h=0;
  if(p==O)h=k.M[d][d];
  else if(p==q)h=d;
  else h=k.M[k.M[d][y]][k.inv[k.A[x][k.N[p.first]]]];
  assert(h);
  int i=find(pp.begin(),pp.end(),w)-pp.begin();assert(i<(int)pp.size());
  array<int,16> r{};
  for(int c=0;c<8;c++)r[c]=M[j][c],r[8+c]=k.M[M[i][c]][k.M[h][h]];
  rows.push_back(r);
 }
 assert(rows.size()>8);
 auto saved=rows;
 for(int j=0;j<8;j++){
  int i=j;while(i<(int)rows.size()&&!rows[i][j])i++;
  assert(i<(int)rows.size());swap(rows[i],rows[j]);
  int a=k.inv[rows[j][j]];for(int& z:rows[j])z=k.M[z][a];
  for(i=0;i<(int)rows.size();i++)if(i!=j){
   int a=k.N[rows[i][j]];for(int l=j;l<16;l++)rows[i][l]=k.A[rows[i][l]][k.M[a][rows[j][l]]];
  }
 }
 Mat8 T{};
 for(int j=0;j<8;j++)for(int c=0;c<8;c++)T[j][c]=rows[j][8+c];
 for(const auto& row:saved)for(int c=0;c<8;c++){
  int s=0;for(int j=0;j<8;j++)s=k.A[s][k.M[row[j]][T[j][c]]];
  assert(s==row[8+c]);
 }
 return T;
}
int main(int argc,char**argv){
 assert(argc==2 || argc==3);int id=stoi(argv[1]);bool translation=argc==2||string(argv[2])!="linear";
 Pt p=id?Pt{4,0}:O;Ext e(1);auto pps=points(e);vector<Mat8>T;
 for(auto q:pps)if(q==O||(translation&&q.second==0))T.push_back(translate(p,q));
 assert(T.size()==(translation?4:1));
 int root=2;while(k.power(root,3)!=1)root++;
 assert(root!=1);
 int powx[8]={0,1,0,2,1,3,2,4};int negy[8]={0,0,1,0,1,0,!id,id};
 vector<array<array<int,25>,8>> diags;
 for(int xpow=0;xpow<(id?1:3);xpow++)for(int ysign=0;ysign<2;ysign++)for(int frob=0;frob<2;frob++){
  array<array<int,25>,8> d{};
  for(int j=0;j<8;j++)for(int v=0;v<25;v++){
   int t=k.M[v][k.power(root,xpow*powx[j])];if(ysign&&negy[j])t=k.N[t];
   d[j][v]=frob?k.power(t,5):t;
  }
  diags.push_back(d);
 }
 long long total=0,kept=0,orbit_sum=0;
 int j,l,r,s,n1,n2,z1;
 while(cin>>j>>l>>r>>s>>n1>>n2>>z1){
  assert(j==id&&n1==54);total++;
  bool minimal=true;auto f=co(l,r);
  for(auto& M:T){
   R8 g{};for(int a=0;a<8;a++)for(int b=0;b<8;b++)g[a]=k.A[g[a]][k.M[M[a][b]][f[b]]];
   int pos=0;while(pos<8&&!g[pos])pos++;
   assert(pos<8);
   int fp=0;while(!f[fp])fp++;
   if(pos>fp){minimal=false;break;}
   if(pos<fp)continue;
   for(auto& d:diags){
    int inv=k.inv[d[pos][g[pos]]];
    for(int iq=pos+1;iq<8;iq++){
     int delta=k.M[inv][d[iq][g[iq]]]-f[iq];
     if(delta){minimal=delta>0;break;}
    }
    if(!minimal)break;
   }
   if(!minimal)break;
  }
  if(!minimal)continue;
  set<R8> orbit;
  for(const auto& M:T){
   R8 g{};for(int a=0;a<8;a++)for(int b=0;b<8;b++)g[a]=k.A[g[a]][k.M[M[a][b]][f[b]]];
   int pos=0;while(pos<8&&!g[pos])pos++;assert(pos<8);
   for(auto& d:diags){
    int inv=k.inv[d[pos][g[pos]]];R8 v{};
    for(int i=pos;i<8;i++)v[i]=k.M[inv][d[i][g[i]]];
    orbit.insert(v);
   }
  }
  assert(*orbit.begin()==f);
  orbit_sum+=orbit.size();
  kept++;
  cout<<j<<' '<<l<<' '<<r<<' '<<s<<' '<<n1<<' '<<n2<<' '<<z1<<'\n';
 }
 assert(orbit_sum==total);
 cerr<<"class "<<id<<" input "<<total<<" kept "<<kept<<" using "<<T.size()*diags.size()<<" maps; orbit-size sum "<<orbit_sum<<"\n";
}
