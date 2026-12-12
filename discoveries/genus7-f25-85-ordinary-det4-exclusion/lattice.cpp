#define VERIFY_AS_LIB
#include "../genus7-f25-87-exclusion/verify.cpp"
#undef main
#include <tuple>
#include <string>
#include <sstream>
struct E{int a,b;};
E operator+(E x,E y){return {x.a+y.a,x.b+y.b};}
E operator*(E x,E y){return {x.a*y.a-5*x.b*y.b,x.b*y.a+x.a*y.b+x.b*y.b};}
E bar(E x){return {x.a+x.b,-x.b};}
int norm(E x){return x.a*x.a+x.a*x.b+5*x.b*x.b;}
E h[7][7],base[2]={{1,0},{0,1}};
int main(int ac,char**av){
 int dim=atoi(av[1]),m=2*dim,C;cin>>C;int count[5]{}; int lim=atoi(av[2]),mark=atoi(av[3]); assert(dim<=7&&lim>=4&&lim<20);
 for(int id=1;id<=C;id++){
  for(int i=0;i<dim;i++)for(int j=0;j<=i;j++){E z;cin>>z.a>>z.b;h[i][j]=z;h[j][i]=bar(z);}
  if(ac>4)for(int i=0;i<dim;i++)for(int j=0;j<dim;j++){if(i*dim+j<(dim-1-i)*dim+dim-1-j)swap(h[i][j],h[dim-1-i][dim-1-j]);}
  int expected[5]{};for(int j=1;j<=4;j++)cin>>expected[j];
  if(mark<=4&&!expected[mark]){count[0]++;continue;} 
  Q mu[14][14],d[14];int G[14][14]{};
  for(int i=0;i<m;i++)for(int j=0;j<m;j++){auto w=bar(base[i%2])*h[i/2][j/2]*base[j%2];G[i][j]=2*w.a+w.b;}
  for(int i=0;i<m;i++){d[i]=ratio(G[i][i]);for(int j=0;j<i;j++){
    Q a=ratio(G[i][j]);for(int k=0;k<j;k++)a-=mu[i][k]*mu[j][k]*d[k];mu[i][j]=a/d[j];d[i]-=mu[i][j]*mu[i][j]*d[j];
  }assert(d[i]>ratio(0));}
  Q det=ratio(1);long long det0=1;for(int i=0;i<m;i++)det=det*d[i];for(int i=0;i<dim;i++)det0*=19;assert(det==ratio(det0));
  vector<array<int,14>> vs[20];array<int,14>x{};
  auto walk=[&](auto &self,int k,Q b)->void{
   if(k<0){
    int s=0;for(int i=0;i<m;i++)for(int j=0;j<m;j++)s+=x[i]*G[i][j]*x[j];
    assert(s%2==0&&s<=2*lim);if(s)vs[s/2].push_back(x);return;
   }
   if(b<ratio(0))return;
   Q a;for(int j=k+1;j<m;j++)a+=mu[j][k]*ratio(x[j]);
   Q q=b/d[k];I u=isqrt(ck_mul(ck_mul(q.numerator(),a.d),a.d)/q.d);
   int lo=-fl(u+a.n,a.d),hi=fl(u-a.n,a.d);
   for(int j=lo;j<=hi;j++){x[k]=j;Q t=ratio(j)+a;self(self,k-1,b-d[k]*t*t);}
  };
  walk(walk,m-1,ratio(2*lim));
  for(int s=1;s<=4;s++)assert(vs[s].size()==expected[s]);
  auto inner=[&](const auto& u,const auto& v){
   E a{};for(int i=0;i<dim;i++)for(int j=0;j<dim;j++)a=a+bar(E{u[2*i],u[2*i+1]})*h[i][j]*E{v[2*j],v[2*j+1]};return a;
  };
  for(auto& u:vs[mark]){
   if(u<array<int,14>{})continue;
   bool bad=0;for(int s=1;s<=2;s++)for(auto& v:vs[s])if(!norm(inner(u,v)))bad=1;
   if(bad){count[1]++;continue;}
   vector<pair<int,const array<int,14>*>> w;
   for(int s=3;s<=lim;s++)for(auto& v:vs[s])if(!(v<array<int,14>{})&&!norm(inner(u,v)))w.push_back({s,&v});
   bool pair=0;
   set<tuple<int,int,int,int,int>> shape;
   for(int i=0;i<(int)w.size();i++)for(int j=0;j<i;j++){
    auto [a,v]=w[i];auto [b,z]=w[j];
    auto val=inner(*v,*z);int d=a*b-norm(val);
    if(d<=0||d>17)continue;
    bool divides=false;
    for(int e=2; e<a&&e<b; e++)
      if(a%e==0&&b%e==0&&val.a%e==0&&val.b%e==0)divides=true;
    if(divides)continue;
    if(d<=5){pair=true;break;}
    if(a<b){swap(a,b);val=bar(val);}
    for(auto c:{val,bar(val)}){if(c.a>0||(c.a==0&&c.b>0)){c.a=-c.a;c.b=-c.b;}shape.insert({d,b,a,c.a,c.b});}
   }
   if(pair){count[2]++;continue;}
   count[3]++;ostringstream out;
   out<<(w.empty()?0:w[0].first);
   for(auto [d,a,b,x,y]:shape)out<<" "<<d<<":"<<a<<","<<b<<","<<x<<","<<y;
   cout<<out.str()<<"\n";
  }
 }
 cout<<"classes without norm3, complement short, pair, survivors "<<count[0]<<" "<<count[1]<<" "<<count[2]<<" "<<count[3]<<endl;
}


