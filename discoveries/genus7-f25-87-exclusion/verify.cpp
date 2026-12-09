#define main principalmain
#include "../genus7-f25-88-exclusion/quatern.cpp"
#undef main
using I=__int128;
I iabs(I a){return a<0?-a:a;}
I igcd(I a,I b){while(b){I t=a%b;a=b;b=t;}return iabs(a);}
I ck_mul(I a,I b){I z;assert(!__builtin_mul_overflow(a,b,&z));return z;}
I ck_add(I a,I b){I z;assert(!__builtin_add_overflow(a,b,&z));return z;}
struct Q {
 I n=0,d=1;
 Q()=default;
 Q(I a,I b=1){assert(b);I g=igcd(a,b);n=a/g;d=b/g;if(d<0){n=-n;d=-d;}}
 I numerator()const{return n;} I denominator()const{return d;}
 friend Q operator+(Q a,Q b){return Q(ck_add(ck_mul(a.n,b.d),ck_mul(b.n,a.d)),ck_mul(a.d,b.d));}
 friend Q operator-(Q a,Q b){return a+Q(-b.n,b.d);}
 friend Q operator*(Q a,Q b){I g=igcd(a.n,b.d),h=igcd(b.n,a.d);return Q(ck_mul(a.n/g,b.n/h),ck_mul(a.d/h,b.d/g));}
 friend Q operator/(Q a,Q b){return a*Q(b.d,b.n);}
 Q& operator+=(Q b){return *this=*this+b;}
 Q& operator-=(Q b){return *this=*this-b;}
 Q& operator/=(Q b){return *this=*this/b;}
 friend bool operator==(Q a,Q b){return a.n==b.n&&a.d==b.d;}
 friend bool operator<(Q a,Q b){return ck_mul(a.n,b.d)<ck_mul(b.n,a.d);}
 friend bool operator>(Q a,Q b){return b<a;}
 friend ostream& operator<<(ostream& s,Q a){assert(iabs(a.n)<(I(1)<<62)&&a.d<(I(1)<<62));return s<<static_cast<long long>(a.n)<<'/'<<static_cast<long long>(a.d);}
};
I fl(I a,I b){assert(b>0);I z=a/b;return a<0&&a%b!=0?z-1:z;}
I isqrt(I a){assert(a>=0);if(!a)return 0;I g=static_cast<I>(sqrtl(static_cast<long double>(a)));while(g>a/g)--g;while(g+1<=a/(g+1))++g;return g;}
Q ratio(long long n,long long d=1){return Q(n,d);}
vector<SV> exact_vectors(const Rep& r,int bound){
 Q mu[n][n],d[n];
 for(int i=0;i<n;i++){d[i]=ratio(r.G[i][i]);for(int j=0;j<i;j++){
    Q a=ratio(r.G[i][j]);for(int k=0;k<j;k++)a-=mu[i][k]*mu[j][k]*d[k];
    mu[i][j]=a/d[j];d[i]-=mu[i][j]*mu[i][j]*d[j];
 }assert(d[i]>ratio(0));}
 V x{};vector<SV> v;
 auto walk=[&](auto &self,int k,Q b)->void{
  if(k<0){auto gx=mul(r.G,x);int s=dot(x,gx);
    if(s){assert(s<=bound);SV z{x,gx,{},s};for(int j=0;j<4;j++)z.R[j]=mul(r.R[j],x);v.push_back(z);}return;}
  if(b<ratio(0))return;
  Q a;for(int j=k+1;j<n;j++)a+=mu[j][k]*ratio(x[j]);
  Q q=b/d[k];I numer=a.numerator(),den=a.denominator();
  I L=ck_mul(ck_mul(q.numerator(),den),den)/q.denominator(); I u=isqrt(L);
  int lo=static_cast<int>(-fl(u+numer,den)),hi=static_cast<int>(fl(u-numer,den));
  for(int j=hi;j>=lo;j--){x[k]=j;Q t=ratio(j)+a;self(self,k-1,b-d[k]*t*t);}
 };
 walk(walk,n-1,ratio(bound));
 stable_sort(v.begin(),v.end(),[](auto&a,auto&b){return a.s<b.s;});
 return v;
}
struct Adj{array<array<long long,n>,n> B{};long long den;};
Adj inverse_exact(const M& F){
 Q R[n][2*n];
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){R[i][j]=ratio(F[i][j]);R[i][j+n]=ratio(i==j);}
 for(int j=0;j<n;j++){
   int k=j;while(k<n&&R[k][j]==ratio(0))k++;assert(k<n);
   for(int t=0;t<2*n;t++)swap(R[k][t],R[j][t]);
   Q t=R[j][j]; for(auto &u:R[j])u/=t;
   for(int k=0;k<n;k++)if(k!=j){auto a=R[k][j];if(a!=ratio(0))for(int h=0;h<2*n;h++)R[k][h]-=a*R[j][h];}
 }
 long long den=1;for(int i=0;i<n;i++)for(int j=n;j<2*n;j++){
  long long d=static_cast<long long>(R[i][j].denominator());
  assert(I(d)==R[i][j].denominator());
  den=lcm(den,d);assert(den>0&&den<10000000);
 }
 Adj A{{},den};for(int i=0;i<n;i++)for(int j=0;j<n;j++){
  Q c=R[i][j+n]*ratio(den);assert(c.denominator()==1);
  A.B[i][j]=static_cast<long long>(c.numerator());assert(abs(A.B[i][j])<10000000);
 }
 return A;
}
long long exact_aut(const Rep&a,const vector<SV>&v){
 // The exact enumerator has reverse internal ordering at each shell,
 // usually yielding a different spanning quaternion frame than the seed search.
 auto f=frame(v);auto A=inverse_exact(f.F);
 array<const SV*,4> w;long long total=0;
 auto scan=[&](auto &self,int t)->void{
  if(t==4){
    M X{},F2{};for(int i=0;i<n;i++)for(int j=0;j<n;j++)F2[i][j]=w[j/4]->R[j%4][i];
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
     long long z=0;for(int k=0;k<n;k++)z+=F2[i][k]*A.B[k][j];
     if(z%A.den)return;X[i][j]=z/A.den;
    }
    assert(mul(X,f.F)==F2);
    if(total%503==0){assert(mul(tr(X),mul(a.G,X))==a.G);for(int j=1;j<4;j++)assert(mul(X,a.R[j])==mul(a.R[j],X));}
    total++;return;
  }
  for(const auto &z:v)if(z.s==v[f.idx[t]].s){
   bool ok=true;for(int h=0;h<t&&ok;h++)for(int u=0;u<4;u++)if(dot(z.gx,w[h]->R[u])!=f.products[t][h][u]){ok=false;break;}
   if(ok){w[t]=&z;self(self,t+1);}
  }
 };
 scan(scan,0);return total;
}
M inverse3(M A){
 M B=eye();
 for(int j=0;j<n;j++){
  int h=j;while(h<n&&!mod(A[h][j],3))h++;assert(h<n);swap(A[h],A[j]);swap(B[h],B[j]);
  int q=mod(A[j][j],3);
  for(int i=0;i<n;i++){A[j][i]=mod(q*A[j][i],3);B[j][i]=mod(q*B[j][i],3);}
  for(int k=0;k<n;k++)if(k!=j){int a=A[k][j];for(int i=0;i<n;i++){A[k][i]=mod(A[k][i]-a*A[j][i],3);B[k][i]=mod(B[k][i]-a*B[j][i],3);}}
 }
 assert(A==eye());return B;
}
int qnorm(const SV&a,const SV&b){
 static const int M[4][4]={{20,15,5,-10},{15,30,10,-20},{5,10,10,-15},{-10,-20,-15,30}};
 int z[4];for(int i=0;i<4;i++)z[i]=dot(a.gx,b.R[i]);
 int v=0;for(int i=0;i<4;i++)for(int j=0;j<4;j++)v+=z[i]*M[i][j]*z[j];
 assert(v>=0&&v%50==0);return v/50;
}
#ifndef VERIFY_AS_LIB
int main(){
 ifstream f("principal.txt");int k;f>>k;assert(k==8);
 set<array<long long,10>> signatures;
 Q mass;
 for(int h=0;h<k;h++){
   auto P=load(f);
   auto V=exact_vectors(P,8);auto sig=fp(V);assert(signatures.insert(sig).second);
   auto au=exact_aut(P,V);
   mass+=ratio(1,au);
   cout<<"principal "<<h<<" aut "<<au<<" spectrum ";
   for(auto r:sig)cout<<r<<',';
   cout<<endl;
   auto m=morita(P,3);M T{};
   for(int j=0;j<8;j++){auto y=mul(m.Rr,m.w[j]);for(int i=0;i<n;i++){T[i][j]=m.w[j][i];T[i][j+8]=y[i];}}
   auto R=inverse3(T);
   vector<::V> U;for(auto&x:V)U.push_back(modv(mul(R,x.x),3));
   vector<pair<int,int>> edges;
   for(size_t i=0;i<V.size();i++)if(V[i].s==6)for(size_t j=0;j<i;j++)if(V[j].s==6){
    auto a=qnorm(V[i],V[j]);if(a>=4&&a<9)edges.push_back({i,j});
   }
   int cut0=0,cut1=0,rest=0;
   vector<char> ok(V.size());
   auto scan=[&](std::array<int,8> F){
    for(size_t i=0;i<V.size()&&V[i].s<=6;i++){
     int a=0,b=0;for(int k=0;k<8;k++){a+=F[k]*U[i][k];b+=F[k]*U[i][k+8];}
     ok[i]=(a%3==0&&b%3==0);if(ok[i]&&V[i].s<=4){cut0++;return;}
    }
    for(auto [a,b]:edges)if(ok[a]&&ok[b]){cut1++;return;}
    rest++;
   };
   for(int d=0;d<8;d++)for(int s=0,e=round(pow(3,7-d));s<e;s++){
    array<int,8> f{};f[d]=1;int u=s;for(int i=7;i>d;i--){f[i]=u%3;u/=3;}scan(f);
   }
   assert(cut0+cut1+rest==3280);
   cout<<"hyperplanes "<<cut0<<' '<<cut1<<' '<<rest<<endl;
   assert(rest==0);
 }
 cout<<"mass "<<mass<<endl;assert(mass==ratio(126139,21772800));
}
#endif
