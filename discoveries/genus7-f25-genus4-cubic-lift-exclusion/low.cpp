#define main cover_main
#include "cover.cpp"
#undef main
#include <cstdint>
int mod(int n){return (n%3+3)%3;}
uint32_t pack(int x){uint32_t z=0;for(int i=0;i<6;i++,x/=5)z|=uint32_t(x%5)<<(5*i);return z;}
struct Cubic {
 array<array<uint32_t,25>,6> col;
};
int main(int argc,char**argv){
 int want=argc>1?stoi(argv[1]):22;assert(1<=want&&want<=31);
 Ext e(1),e3(3);
 int ns=2,zet=2;while(k.chi[ns]!=-1)ns++;while(k.power(zet,3)!=1)zet++;
 auto pp=points(e),pp3=points(e3);
 vector<int> fr(e3.size),clog(e3.size);
 for(int i=0;i<e3.size;i++){
  fr[i]=e3.pow(i,25);int z=e3.pow(i,5208);
  assert(!i||z==1||z==zet||z==k.M[zet][zet]);
  clog[i]=z==1?0:z==zet?1:2;
 }
 array<Pt,3> line{O,Pt{0,4},Pt{1,20}};
 array<vector<Row>,3> rat;
 array<vector<Cubic>,3> cube;
 array<vector<array<unsigned char,36>>,3> gc;
 for(int id=0;id<3;id++){
   Pt p=line[id];int jg=p==O?2:4;
   rat[id]=mat(p,e);
   gc[id].resize(15625);
   for(int z=0;z<15625;z++){
    int a=z/625,b=(z/25)%25,c=z%25;
    for(int j=0;j<36;j++)gc[id][z][j]=pp[j]==O?(p==O?c:b):pp[j]==p?c:k.A[a][k.A[k.M[b][rat[id][j][1]]][k.M[c][rat[id][j][jg]]]];
   }
   auto m3=mat(p,e3);
   for(int j=1;j<(int)pp3.size();j++){
    auto [x,y]=pp3[j];Pt a{fr[x],fr[y]},b{fr[a.first],fr[a.second]};
    if(!(pp3[j]<a&&pp3[j]<b))continue;
    Cubic q{};for(int z=0;z<6;z++)for(int c=0;c<25;c++)q.col[z][c]=pack(e3.scalar(m3[j][z],c));
    cube[id].push_back(q);
   }
   assert(cube[id].size()==5280);
 }
 array<int,32768> tab{};
 for(int i=0;i<32768;i++)tab[i]=(i%32)%5+5*((i/32)%32%5)+25*(i/1024%5);
 auto unpack=[&](uint32_t x){return tab[x&32767]+125*tab[x>>15];};
 int id,x,y,s,n1,n2,n3,z1,z2,z3;
 while(cin>>id>>x>>y>>s>>n1>>n2>>n3>>z1>>z2>>z3){
  assert(n1==50||n1==53);
  auto p=line.at(id);int jg=p==O?2:4;
  Row v{x/625,(x/25)%25,x%25,y/625,(y/25)%25,y%25};
  if(s)for(auto& a:v)a=k.M[ns][a];
  vector<int> sp;
  int w[36],neg[36];
  for(int i=0;i<36;i++){w[i]=k.root[eval(rat[id][i],v,e)];neg[i]=w[i]<0?-1:k.N[w[i]];if(w[i]>0)sp.push_back(i);}
  assert((int)sp.size()*2+z1==n1);
  vector<array<int,3>> rows;
  vector<uint64_t> signature(sp.size());set<uint64_t> seen;
  // A permutation allows independent rechecks from different subsets.
  int skip=argc>2?stoi(argv[2]):4591;
  assert(skip%5!=0);
  for(int k0=0,g=0;k0<15625&&(int)rows.size()<want;k0++,g=(g+skip)%15625){
   const auto& gg=gc[id][g];
   int zeros=0;
   for(int i=0;i<36;i++)zeros+=gg[i]==w[i]||gg[i]==neg[i];
   if(zeros!=6)continue;
   uint64_t a=0,b=0;
   for(int j=0;j<(int)sp.size();j++){
    int i=sp[j],val=gg[i]==neg[i]?1:gg[i]==w[i]?2:0;
    a|=uint64_t(val)<<(2*j);b|=uint64_t(3*int(val>0)-val)<<(2*j);
   }
   if(!a||!seen.insert(min(a,b)).second)continue;
   for(int j=0;j<(int)sp.size();j++)signature[j]|=((a>>(2*j))&3)<<(2*rows.size());
   rows.push_back({g/625,(g/25)%25,g%25});
  }
  if((int)rows.size()!=want){cout<<"SHORT "<<id<<" "<<x<<" "<<y<<" "<<n1<<" "<<rows.size()<<endl;continue;}
  vector<uint64_t> sigs;
  if(n1==50)sigs.push_back(0);
  else {
   const uint64_t low=0x5555555555555555ULL,high=low<<1;
   for(auto t:signature){sigs.push_back(t);sigs.push_back(((t&low)<<1)|((t&high)>>1));}
   sort(sigs.begin(),sigs.end());sigs.erase(unique(sigs.begin(),sigs.end()),sigs.end());
  }
  int split=0,hit=0;
  for(const auto& q:cube[id]){
   uint32_t zz=0;for(int i=0;i<6;i++)zz+=q.col[i][v[i]];
   int ww=e3.sgn[unpack(zz)];
   if(ww<=0)continue;
   int nn=e3.neg[ww];split++;
   uint64_t rhs=0,allowed=(uint64_t(1)<<sigs.size())-1;
   for(int i=0;i<want&&allowed;i++){
    auto [a,b,c]=rows[i];
    int gv=unpack(q.col[0][a]+q.col[1][b]+q.col[jg][c]);
    int u=e3.add(gv,ww),d=e3.add(gv,nn);assert(u&&d);
    unsigned z=mod(clog[u]-clog[d]);
    for(auto mask=allowed;mask;mask&=(mask-1)){
     int j=__builtin_ctzll(mask);
     if(((sigs[j]>>(2*i))&3)!=z)allowed&=~(uint64_t(1)<<j);
    }
   }
   hit+=allowed!=0;
  }
  cout<<id<<" "<<x<<" "<<y<<" "<<n1<<" "<<split<<" "<<hit<<'\n';
 }
}
