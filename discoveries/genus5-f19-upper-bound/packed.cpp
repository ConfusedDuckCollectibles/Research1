#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include <unordered_set>
using namespace std;
constexpr const int q=19,F=361,W=5; int EXTRAS=1; using U=uint64_t;
int add0(int x){x%=q;return x<0?x+q:x;}
uint16_t A[F][F],M[F][F],neg[F],con[F],inv[F]; int chi[F],ch1[F];
vector<int> sq[F];
int power(int x,int e){int r=1;for(;e;e>>=1,x=M[x][x])if(e&1)r=M[r][x];return r;}
void init(){
 for(int x=0;x<F;x++)for(int y=0;y<F;y++){
   int a=x%q,b=x/q,c=y%q,d=y/q;
   A[x][y]=add0(a+c)+q*add0(b+d);M[x][y]=add0(a*c+3*b*d)+q*add0(a*d+b*c); // 3 nonsquare
 }
 for(int x=0;x<F;x++){
  neg[x]=add0(-(x%q))+q*add0(-(x/q));con[x]=x%q+q*add0(-(x/q));inv[x]=power(x,359);sq[M[x][x]].push_back(x);
  int p=power(x,120);chi[x]=p==1?0:p==7?1:p==11?2:-1;
  if(x<q){int p=power(x,6);ch1[x]=p==1?0:p==7?1:p==11?2:-1;}
 }
}
struct Pt {int x,y,d;array<int,8> col;int dy;};
vector<Pt> elliptic(int a,int b){
 vector<Pt> out;
 for(int x=0;x<F;x++){int x2=M[x][x],x3=M[x2][x];
  for(int y:sq[A[A[x3][M[a][x]]][b]])if(F*x+y<=F*con[x]+con[y]){
   int d=x<q&&y<q?1:2;
   if(!y)throw runtime_error("singular local chart in degree<=2");
   out.push_back({x,y,d,{1,x,y,x2,M[x][y],x3,M[x2][y],M[x2][x2]},M[A[M[3][x2]][a]][inv[M[2][y]]]});
  }
 }
 return out;
}
struct V {Pt E;int z,zprime;};
struct B {array<U,W> a{},b{};};
int coef(const B&v,int i){U k=U(1)<<(i%64);return v.a[i/64]&k?1:v.b[i/64]&k?2:0;}
void setc(B&v,int i,int c){(c==1?v.a:v.b)[i/64]|=U(1)<<(i%64);}
void addmul(B&v,const B&s,int c,int words){
 for(int i=0;i<words;i++){
  auto a=v.a[i],b=v.b[i],x=c==1?s.a[i]:s.b[i],y=c==1?s.b[i]:s.a[i];
  v.a[i]=(~(a|b)&x)|(a&~(x|y))|(b&y);
  v.b[i]=(~(a|b)&y)|(b&~(x|y))|(a&x);
 }
}
int next(const B&v,int k,int n){
 for(int i=k/64;i<=(n-1)/64;i++){
  U z=v.a[i]|v.b[i];if(i==k/64)z&=~U(0)<<(k%64);
  if(z){int h=i*64+countr_zero(z);return h<n?h:n;}
 }
 return n;
}
U addS(U x,U y){
 uint32_t a=x,b=x>>32,c=y,d=y>>32;
 return U((~(a|b)&c)|(a&~(c|d))|(b&d))|(U((~(a|b)&d)|(b&~(c|d))|(a&c))<<32);
}
U twoS(U x){return (x<<32)|(x>>32);}
void choice(const vector<U>& col,unordered_set<U>& out,int k,int j,U v){
 out.insert(v);if(!k)return;
 for(int i=j;i<(int)col.size();i++)if(col[i]){
   choice(col,out,k-1,i+1,addS(v,col[i]));
   choice(col,out,k-1,i+1,addS(v,twoS(col[i])));
 }
}
struct R {int sum=0,n=0;array<int,10> j{},k{};};
struct N {int a,b,tw,n1,n2,n3;array<int,8> f;};
map<pair<int,int>,vector<Pt>> geom;
map<pair<int,int>,pair<long long,long long>> tallies;
long long cores=0, tested=0, viable=0,conflicts=0,rowschecked=0;
bool run(const N&m,int r,bool direct){
 auto& pts=geom[{m.a,m.b}]; vector<V> v;
 struct Z {Pt point;int roots[2],j,n;};
 vector<Z> zz;
 auto add=[&](int a,int b){return A[a][b];};
 auto mul=[&](int a,int b){return M[a][b];};
 for(const Pt& P:pts){
  int z=0;for(int j=0;j<8;j++)z=add(z,mul(m.f[j],P.col[j]));
  z=mul(m.tw,z); if(sq[z].empty() || (P.d==1&&sq[z][0]>=q))continue;
  int id=-1;
  if(z){
    id=v.size();
    int dp=add(add(m.f[1],mul(m.f[2],P.dy)),mul(mul(2,m.f[3]),P.x));
    dp=add(dp,mul(m.f[4],add(P.y,mul(P.x,P.dy))));
    dp=add(dp,mul(mul(3,m.f[5]),P.col[3]));
    int Z0=sq[z][0];v.push_back({P,Z0,mul(mul(m.tw,dp),inv[mul(2,Z0)])});
  }
  zz.push_back({P,{sq[z][0],neg[sq[z][0]]},id,z?2:1});
 }
 vector<int> branch;
 for(int i=0;i<(int)v.size();i++)if(v[i].E.d==(r==2?2:1))branch.push_back(i);
 const auto& inf=sq[mul(m.tw,m.f[5])];
 if(r==1&&m.f[5]&&!inf.empty()&&inf[0]<q)branch.push_back(-1);
 if(r==0)branch={-2}; if(branch.empty())return false;
 array<R,6859> rows,check;
 auto put=[&](R& row,int d,int j,int k){
   row.sum+=d;
   if(j>=0&&row.n<10){row.j[row.n]=j;row.k[row.n++]=k+1;}
 };
 int top=mul(m.tw,m.f[r==0?7:5]);
 const int n=v.size(), bcount=branch.size(), words=(n+bcount+63)/64;
 vector<int> ren(n),rev,selectedPivots;
 for(int d:{2,1})for(int j=0;j<n;j++)if(v[j].E.d==d){ren[j]=rev.size();rev.push_back(j);}
 int off=0;while(off<n&&v[rev[off]].E.d==2)off++;

 if(words>W)throw runtime_error("packed dimension");
 vector<B> base(n); vector<char> seen(n),contr(bcount);int rank=0;
 for(int c4=0;c4<=EXTRAS;c4++){
 rows.fill(R{});check.fill(R{});
 for(const Z& P:zz)for(int k=0;k<P.n;k++)for(int w=(c4?0:1);w<q;w++){
  if(!c4&&r==1&&mul(w,w)==top)continue; if(c4&&r==0&&mul(c4,c4)==top)continue;
  const int rhs=add(P.roots[k],neg[add(mul(w,P.point.y),mul(c4,P.point.col[3]))]);
  const int x=P.point.x;
  if(x<q){if(rhs>=q)continue;for(int z=0;z<q;z++){int u=add0(rhs-z*x);put(rows[u+q*z+F*w],P.point.d,P.j,k);}}
  else {const int z=mul(rhs/q,inv[x/q]),u=add0(rhs%q-z*(x%q));put(rows[u+q*z+F*w],P.point.d,P.j,k);}
 }
 if(direct&&!c4)for(int i=F;i<6859;i++){
   int u=i%q,z=(i/q)%q,w=i/F;if(!c4&&r==1&&mul(w,w)==top)continue; if(c4&&r==0&&mul(c4,c4)==top)continue;
   auto& rr=check[i];for(auto& P:zz){
     int h=add(u,add(mul(z,P.point.x),mul(w,P.point.y)));
     for(int k=0;k<P.n;k++)if(h==P.roots[k])put(rr,P.point.d,P.j,k);
   }
   if(rr.sum!=rows[i].sum || rr.n!=rows[i].n || rr.j!=rows[i].j || rr.k!=rows[i].k)throw runtime_error("direct row mismatch");
   rowschecked++;
 }
 for(int i=(c4?0:F);i<6859;i++)if(rows[i].sum==(r==0?(c4||m.f[7]?8:7):(c4?8:6))){
  auto& rr=rows[i]; int u=i%q,z=(i/q)%q,w=i/F;
  B x;
  for(int j=0;j<rr.n;j++)setc(x,ren[rr.j[j]],rr.k[j]);
  for(int k=0;k<bcount;k++){
    int j=branch[k],f,c;if(r==0)continue;
    if(j<0){
      f=c4?1:mul(add(inf[0],w),inv[add(neg[inf[0]],w)]);c=ch1[f];
    }else{
      auto& P=v[j];int h=add(u,add(add(mul(z,P.E.x),mul(w,P.E.y)),mul(c4,P.E.col[3])));
      int a=add(P.z,neg[h]),b=add(neg[P.z],neg[h]);
      if(!a||!b){
        int hd=add(add(z,mul(w,P.E.dy)),mul(mul(2,c4),P.E.x));
        if(!a)a=add(P.zprime,neg[hd]);
        else b=add(neg[P.zprime],neg[hd]);
      }
      if(!a||!b)throw runtime_error("local unit vanishes");
      f=mul(a,inv[b]); c=r==1?ch1[f]:chi[f];
    }
    if(c<0)throw runtime_error("invalid cube character");
    if(c)setc(x,n+k,c);
  }
  int j=0;bool inserted=false;
  for(; (j=next(x,j,n))<n;j++){
   int a=coef(x,j);
   if(!seen[j]){if(a==2)swap(x.a,x.b);base[j]=x;seen[j]=1;rank++;inserted=true;break;}
   addmul(x,base[j],3-a,words);
  }
  if(!inserted)for(int k=0;k<bcount;k++)if(coef(x,n+k))contr[k]=1;
 }
 }

 if(r==0){
   cores++;tested++;
   const int req=(m.n2-m.n1+136)/6,budget=(m.n1-32)/3;
   bool ratO=top&&!sq[top].empty()&&sq[top][0]<19;
   if((m.n2-m.n1+136)%6||req>off){tallies[{m.n1,1}].first++;return false;}
   vector<int> free(n);int k=0;
   for(int i=0;i<n;i++)if(!seen[i])free[k++]=i;

   vector<B> generators(k); B support;
   for(int g=0;g<k;g++){
    auto& bv=generators[g];setc(bv,free[g],1);
    for(int i=n-1;i>=0;i--)if(seen[i]){
     int sum=0; for(int w=i/64;w<words;w++) {
       sum+=popcount(base[i].a[w]&bv.a[w])+popcount(base[i].b[w]&bv.b[w])
         +2*(popcount(base[i].a[w]&bv.b[w])+popcount(base[i].b[w]&bv.a[w]));
     }
     int c=(3-sum%3)%3;if(c)setc(bv,i,c);
    }
    for(int w=0;w<words;w++)support.a[w]|=bv.a[w]|bv.b[w];
   }
   auto wt=[&](const B& b){
     int d2=0,rat=0;
     for(int j=0;j<words;j++){
       U u=b.a[j]|b.b[j], mask=(off>=64*(j+1)?~U(0):off<=64*j?U(0):(U(1)<<(off%64))-1);
       d2+=popcount(u&mask);rat+=popcount(u&~mask);
     }
     return pair{d2,rat};
   };
   auto [maxd2,maxrat]=wt(support);
   if(maxd2<req||maxrat<budget-ratO){tallies[{m.n1,4}].first++;return false;}
   if(k>13){tallies[{m.n1,2}].first++;return true;}
   auto dfs=[&](auto&& self,int g,const B& cur,bool nonzero)->bool{
      if(g==k){if(!nonzero)return false;auto [x,y]=wt(cur);return x==req&&y>=budget-ratO&&y<=budget;}
      if(self(self,g+1,cur,nonzero))return true;
      B next=cur; addmul(next,generators[g],1,words); if(self(self,g+1,next,true))return true;
      if(nonzero){addmul(next,generators[g],1,words);if(self(self,g+1,next,true))return true;}
      return false;
   };
   if(dfs(dfs,0,B{},false)){tallies[{m.n1,0}].first++;viable++;return true;}
   tallies[{m.n1,3}].first++;return false;
 }
 vector<U> cols(n-off); int rp=0;
 for(int j=off;j<n;j++)if(seen[j]){
   for(int i=off;i<n;i++) {int c=coef(base[j],i);if(c)cols[i-off]|=U(1)<<(rp+32*(c-1));}
   selectedPivots.push_back(j);rp++;
 }
 const int budget=(m.n1-(r==2?32:34))/3;
 unordered_set<U> can;choice(cols,can,budget,0,0);
 ++cores;bool keep=false;
 for(int h=0;h<bcount;h++){
   ++tested;
   U e=0;for(int z=0;z<rp;z++){int c=coef(base[selectedPivots[z]],n+h);if(c)e|=U(1)<<(z+32*(c-1));}
   bool feasible=can.count(e);
   if(r==1&&branch[h]>=0){
     U c=cols[ren[branch[h]]-off];
     feasible=feasible||can.count(addS(e,c))||can.count(addS(e,twoS(c)));
   }
   const int margin=feasible?0:1;
   auto& t=tallies[{m.n1,margin}];t.first++;
   if(contr[h]){conflicts++;t.second++;continue;}
   if(margin>0)continue;
   keep=true;viable++; 
   cout<<"SURV "<<r<<" "<<m.a<<" "<<m.b<<" "<<m.tw<<" "<<m.n1<<" "<<m.n2;
   for(auto c:m.f)cout<<" "<<c;
   int j=branch[h];cout<<" "<<(j<0?-1:v[j].E.x)<<" "<<(j<0?-1:v[j].E.y)<<" rank "<<rank<<" margin "<<margin<<endl;
 }
 return keep;
}

void census1(){
 for(auto &[key,pts]:geom){
  auto [a,b]=key;long long n0=0,n1=0,n2=0,n3=0; 
  array<int,6> c{};
  for(int j=0;j<6;j++){
   int z=1;for(int i=j+1;i<6;i++)z*=19;
   c.fill(0);c[j]=1;
   for(int k=0;k<z;k++,n0++){
    for(int t=k,i=j+1;i<6;i++,t/=19)c[i]=t%19;
    int S1=c[5]?(sq[c[5]][0]<19?1:-1):0;
    for(auto &P:pts)if(P.d==1){
      int v=0;for(int i=0;i<6;i++)v+=c[i]*P.col[i];
      v%=19;S1+=v?(sq[v][0]<19?1:-1):0;
    }
    int N1=0,tw=1;
    if(25+S1>=34&&(25+S1)%3==1)N1=25+S1;
    if(25-S1>=34&&(25-S1)%3==1)N1=25-S1,tw=2;
    if(!N1)continue;
    n1++;
    int N2=375+(c[5]?1:0),b1=c[5]?0:1;bool bad=!c[4]&&!c[5];
    int b2=c[5]?0:1;
    for(auto &P:pts){
      int x=0;for(int i=0;i<6;i++)x=A[x][M[c[i]][P.col[i]]];
      if(x)N2+=(sq[x].empty()?-1:1)*P.d;
      else {
       b2+=P.d;if(P.d==1)b1++;
       int d=A[A[c[1]][M[c[2]][P.dy]]][M[(2*c[3])%19][P.x]];
       d=A[d][M[c[4]][A[P.y][M[P.x][P.dy]]]];
       d=A[d][M[(3*c[5])%19][P.col[3]]];if(!d)bad=true;
      }
    }
    if(N2%3||N2<N1+272||bad)continue;
    n2++;
    // A rational transposition of E becomes six points of W over F_(19^2),
    // in addition to the F_19 W count and all contribution from degree-two places.
    const int ccount=(N1-34)/3,nF=(16-3*ccount-b1);
    if(ccount<0||nF<0||nF%2||N2<N1+272+3*nF)continue;
    n3++;
    cout<<a<<" "<<b<<" "<<tw<<" "<<N1<<" "<<N2<<" "<<0;
    for(int v:c)cout<<" "<<v;
    cout<<"\n";
   }
  }
  cerr<<a<<" "<<b<<" "<<n0<<" "<<n1<<" "<<n2<<" "<<n3<<endl;
 }
}

static int tchi(int f,int degree){return f==0?0:sq[f].empty()||(degree==1&&sq[f][0]>=q)?-1:1;}
void census0(pair<int,int> ab, int c7, int from,int to){
 auto [a,b]=ab; auto& pts=geom.at(ab);
 struct Ev {int x,y;array<int,8> val;array<int,8> der;int deg;};
 vector<Ev> pp;for(auto& p:pts){Ev t{p.x,p.y,p.col,{},p.d};
    t.der={0,1,p.dy,M[2][p.x],A[p.y][M[p.x][p.dy]],M[3][p.col[3]],A[M[M[2][p.x]][p.y]][M[p.col[3]][p.dy]],M[4][p.col[5]]};pp.push_back(t);}
 stable_sort(pp.begin(),pp.end(),[](auto& a,auto& b){return a.deg<b.deg;});
 int np=pp.size(),nr=0;while(nr<np&&pp[nr].deg==1)nr++;
 vector<vector<uint16_t>> lo(130321,vector<uint16_t>(nr)),di(130321,vector<uint16_t>(nr));
 for(int h=0;h<130321;h++){
    array<int,4> c{};for(int v=h,i=0;i<4;i++,v/=19)c[i]=v%19;
    for(int p=0;p<nr;p++){int w=0,d=0;for(int i=0;i<4;i++){w+=c[i]*pp[p].val[i];d+=c[i]*pp[p].der[i];}lo[h][p]=w%19;di[h][p]=d%19;}
 }
 long long total=0,first=0,second=0,third=0,passed=0;
 for(int hi=from;hi<to;hi++){
  array<int,8> c{}; c[7]=c7;
  if(c7){c[4]=hi%19;c[5]=hi/19%19;c[6]=hi/361;}
  else {c[4]=hi%19;c[5]=hi/19;c[6]=1;}
  if(c[6]>9||(!c[6]&&c[4]>9))continue;
  vector<uint16_t> hv(np),hd(np);for(int p=0;p<np;p++)for(int i=4;i<8;i++){hv[p]=A[hv[p]][M[c[i]][pp[p].val[i]]];hd[p]=A[hd[p]][M[c[i]][pp[p].der[i]]];}
  for(int h=0;h<130321;h++){
   c[2]=h/361%19;if(!c[6]&&!c[4]&&c[2]>9)continue;
   total++;int s1=c7,b1=!c7;bool bad=false;
   for(int p=0;p<nr;p++){int v=A[hv[p]][lo[h][p]];s1+=tchi(v,1);
      if(!v){b1++;if(!A[hd[p]][di[h][p]]){bad=true;break;}}}
   if(bad)continue;
   const int N1=25+abs(s1),tw=s1>0?1:2;
   if(N1<32||N1%3!=2)continue;
   first++;
   for(int v=h,i=0;i<4;i++,v/=19)c[i]=v%19;
   int N2=375+(nr+1-b1),b2=0;
   for(int p=nr;p<np;p++){
    int v=hv[p];for(int i=0;i<4;i++)v=A[v][M[c[i]][pp[p].val[i]]];
    N2+=2*tchi(v,2); if(!v){b2++;int d=hd[p];for(int i=0;i<4;i++)d=A[d][M[c[i]][pp[p].der[i]]];if(!d){bad=true;break;}}
   }
   if(bad||(N2-N1+136)%6)continue;
   second++;
   int tr=18-(N1-32)-b1;
   const int F2=N2-N1-272-3*tr-6*b2;
   if(tr<0||tr%2||b1+2*b2>8||F2<0||F2%12||N2<422-2*N1-3*b1+6*b2)continue;
   third++;
   const int maxextra=EXTRAS; EXTRAS=0;
   const N model{a,b,tw,N1,N2,0,c}; bool maybe=run(model,0,false); EXTRAS=maxextra;
   if(maybe && (!maxextra||run(model,0,false))){
      passed++;cout<<"R0_SURV "<<a<<" "<<b<<" "<<tw<<" "<<N1<<" "<<N2;
      for(int i:c)cout<<" "<<i;cout<<"\n";
   }
  }
 }
 cout<<"R0_CENSUS "<<a<<" "<<b<<" "<<c7<<" "<<from<<" "<<to<<" "<<total<<" "<<first<<" "<<second<<" "<<third<<" "<<passed<<"\n";
 for(auto const& [k,v]:tallies)cout<<"TALLY "<<k.first<<" "<<k.second<<" "<<v.first<<"\n";
}

int main(int argc,char** argv){
 if(argc<3)return 1;
 const int r=stoi(argv[1]);const int limit=argc>3?stoi(argv[3]):-1; if(argc>4)EXTRAS=stoi(argv[4]);
 init();geom[{1,14}]=elliptic(1,14);geom[{2,11}]=elliptic(2,11);
 if(r==21){if(argc!=7)return 2;auto ab=stoi(argv[2])==1?make_pair(1,14):make_pair(2,11);EXTRAS=stoi(argv[6]);census0(ab,stoi(argv[3]),stoi(argv[4]),stoi(argv[5]));return 0;}
 if(r==11){census1();return 0;}
 if(r==20){
  mt19937 gen(12142026);int keep=0,prev=0;
  for(int l=0;l<limit;l++){
   auto idx=(l&1)?make_pair(1,14):make_pair(2,11);
   auto [a,b]=idx;
   N m{a,b,1,0,0,0,{}};for(auto &i:m.f)i=gen()%19;
   if(!m.f[7]&&!m.f[6])continue;
   auto &pts=geom[idx];int S1=0;if(m.f[7])S1=sq[m.f[7]][0]<19?1:-1;
   for(auto &P:pts)if(P.d==1){int h=0;for(int i=0;i<8;i++)h+=m.f[i]*P.col[i];h%=19;if(h)S1+=sq[h][0]<19?1:-1;}
   if(25+S1>=32&&(25+S1)%3==2)m.n1=25+S1;
   if(25-S1>=32&&(25-S1)%3==2)m.n1=25-S1,m.tw=2;
   if(!m.n1)continue;
   m.n2=375+(m.f[7]?1:0);int b1=m.f[7]?0:1;
   for(auto &P:pts){int h=0;for(int i=0;i<8;i++)h=A[h][M[m.f[i]][P.col[i]]];if(h)m.n2+=(sq[h].size()?1:-1)*P.d;else b1+=P.d==1;}
   if((m.n2-m.n1+136)%6||m.n2<m.n1+272+(18-3*((m.n1-32)/3)-b1)*3)continue;
   prev++;keep+=run(m,0,false);
  }
  for(auto const& [k,v]:tallies)cout<<"TALLY "<<k.first<<" "<<k.second<<" "<<v.first<<"\n";
  cout<<"PILOT raw "<<limit<<" n1n2 "<<prev<<" kept "<<keep<<" viable "<<viable<<endl;return 0;
 }
 ifstream in(argv[2]);N m;int i=0;long long mkept=0;
 while(in>>m.a>>m.b>>m.tw>>m.n1>>m.n2>>m.n3){
  for(int& c:m.f)in>>c;
  if(limit>=0&&i>=limit)break;
  mkept+=run(m,r,i<6);i++;
 }
 for(auto const& [k,v]:tallies)cout<<"TALLY "<<k.first<<" "<<k.second<<" "<<v.first<<" "<<v.second<<"\n";
 cout<<"MODELS "<<i<<" WITH_BRANCH "<<cores<<" MODEL_KEPT "<<mkept<<" BRANCHES "<<tested<<" BRANCH_KEPT "<<viable<<" INCONSISTENT "<<conflicts<<" DIRECT_CHECKED "<<rowschecked<<endl;
}

