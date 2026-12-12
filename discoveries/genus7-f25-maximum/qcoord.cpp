#define VERIFY_AS_LIB
#include "../genus7-f25-87-exclusion/verify.cpp"
#undef main
struct E{int a,b;};
E operator+(E x,E y){return {x.a+y.a,x.b+y.b};}
E operator*(E x,E y){return {x.a*y.a-5*x.b*y.b,x.b*y.a+x.a*y.b+x.b*y.b};}
E bar(E x){return {x.a+x.b,-x.b};}
int norm(E x){return x.a*x.a+x.a*x.b+5*x.b*x.b;}
E h[7][7],base[2]={{1,0},{0,1}};
int main(int ac,char**av){
 int dim=atoi(av[1]),m=2*dim,C;cin>>C;long long count[8]{}; int lim=atoi(av[2]); const int mark=atoi(av[3]); assert(dim<=7&&lim>=4&&lim<20);
 for(int id=1;id<=C;id++){
  for(int i=0;i<dim;i++)for(int j=0;j<=i;j++){E z;cin>>z.a>>z.b;h[i][j]=z;h[j][i]=bar(z);}
  if(ac>4)for(int i=0;i<dim;i++)for(int j=0;j<dim;j++){if(i*dim+j<(dim-1-i)*dim+dim-1-j)swap(h[i][j],h[dim-1-i][dim-1-j]);}
  int expected[5]{};for(int j=1;j<=4;j++)cin>>expected[j];
  if(id!=atoi(getenv("CLASS")))continue; if(mark<=4&&!expected[mark]){count[0]++;continue;} 
  Q mu[14][14],d[14];int G[14][14]{};
  for(int i=0;i<m;i++)for(int j=0;j<m;j++){auto w=bar(base[i%2])*h[i/2][j/2]*base[j%2];G[i][j]=2*w.a+w.b;}
  for(int i=0;i<m;i++){d[i]=ratio(G[i][i]);for(int j=0;j<i;j++){
    Q a=ratio(G[i][j]);for(int k=0;k<j;k++)a-=mu[i][k]*mu[j][k]*d[k];mu[i][j]=a/d[j];d[i]-=mu[i][j]*mu[i][j]*d[j];
  }assert(d[i]>ratio(0));}
  Q det=ratio(1);long long det0=1;for(int i=0;i<m;i++)det=det*d[i];for(int i=0;i<dim;i++)det0*=19;assert(det==ratio(det0));
  vector<array<int,14>> vs[20];array<int,14>x{};
  // Clear all ratios in the exact quadratic enumeration once per lattice.
  auto lcm=[](I a,I b){return ck_mul(a/igcd(a,b),b);};
  I den[14]{},A[14][14]{},mult[14]{},offset[14]{},scale=1;
  Q weight[14];
  for(int k=0;k<m;k++){
   den[k]=1;for(int j=k+1;j<m;j++)den[k]=lcm(den[k],mu[j][k].d);
   for(int j=k+1;j<m;j++)A[j][k]=ck_mul(mu[j][k].n,den[k]/mu[j][k].d);
   weight[k]=d[k]/ratio(den[k])/ratio(den[k]);scale=lcm(scale,weight[k].d);
  }
  for(int k=0;k<m;k++)mult[k]=ck_mul(weight[k].n,scale/weight[k].d);
  I total=ck_mul(scale,2*lim);
  auto walk=[&](auto &self,int k,I b)->void{
   if(k<0){
    assert((total-b)%(2*scale)==0);
    int s=int((total-b)/(2*scale));assert(s>=0&&s<=lim);if(s)vs[s].push_back(x);return;
   }
   I cap=isqrt(b/mult[k]);
   I low=-fl(cap+offset[k],den[k]), high=fl(cap-offset[k],den[k]);
   if(low>high)return;
   assert(low>=-2147483647&&high<=2147483646);
   for(int t=0;t<k;t++) offset[t]+=low*A[k][t];
   for(int j=int(low);j<=int(high);j++){
    x[k]=j;I u=j*den[k]+offset[k];
    self(self,k-1,b-mult[k]*u*u);
    for(int t=0;t<k;t++)offset[t]+=A[k][t];
   }
   for(int t=0;t<k;t++)offset[t]-=(high+1)*A[k][t];
  };
  walk(walk,m-1,total);
  for(int s=1;s<=4;s++)assert(vs[s].size()==expected[s]);
  for(int d=1;d<=10;d++)for(auto &v:vs[d]){cout<<"vec "<<d;for(int i=0;i<2*dim;i++)cout<<" "<<v[i];cout<<"\n";}
  auto apply=[&](const auto& v){
   array<E,7> z{}; for(int i=0;i<dim;i++)for(int j=0;j<dim;j++)
      z[i]=z[i]+h[i][j]*E{v[2*j],v[2*j+1]};
   return z;
  };
  auto dot=[&](const auto& u,const auto& z){
   E a{};for(int i=0;i<dim;i++)a=a+bar(E{u[2*i],u[2*i+1]})*z[i];return a;
  };
  vector<array<E,7>> hv[20];
  for(int s=1;s<=lim;s++)for(auto& v:vs[s])hv[s].push_back(apply(v));
  int al[4]{};
  for(auto& u:vs[mark]){
   if(u<array<int,14>{})continue;
   bool bad=0;for(int s=1;s<=2;s++)for(auto& v:hv[s])if(!norm(dot(u,v)))bad=1;
   if(bad){count[1]++;continue;}
   struct Vec{int s;const array<int,14>* v;const array<E,7>* h;};
   vector<Vec> w;
   for(int s=3;s<=lim;s++)for(size_t k=0;k<vs[s].size();k++){
      auto& v=vs[s][k];auto& z=hv[s][k];if(!(v<array<int,14>{})&&!norm(dot(u,z)))w.push_back({s,&v,&z});
   }
   bool ex=0;int ar=0,br=0;E cr{}; int best=20;
   for(int i=0;i<(int)w.size()&&!ex;i++)for(int j=0;j<i;j++){
    auto [a,v,hv]=w[i];auto [b,z,hz]=w[j];
    if(a*b<4)continue;
    auto val=dot(*v,*hz);int d=a*b-norm(val);
    if(d<=0||d>19)continue;
    
    bool divides=false;
    for(int e=2; e<a&&e<b; e++)
      if(a%e==0&&b%e==0&&val.a%e==0&&val.b%e==0)divides=true;
    if(divides)continue;
    if(d<6){ex=1;break;}
    if(d<best){best=d;ar=a;br=b;cr=val;}
   }
   if(ex){count[2]++;continue;}
   if(ar){if(best>=9){cout<<"marked";for(int i=0;i<2*dim;i++)cout<<" "<<u[i];cout<<"\n";}count[3]++;al[0]++;cout<<"surface "<<id<<" "<<best<<" "<<ar<<" "<<br<<" "<<cr.a<<" "<<cr.b<<" min "<<(w.empty()?0:w[0].s)<<" shell "<<w.size()<<"\n";}
   else {count[4]++;al[1]++;cout<<"open "<<id<<" "<<(w.empty()?0:w[0].s)<<" "<<w.size()<<" degrees ";
    for(auto [s,v,z]:w)cout<<s;
    cout<<"\n";}
  }
  if (al[0]||al[1])count[5]++;
 }
 cout<<"classes without norm3, complement short, excluded pair, surface pair, no pair, remaining classes "<<count[0]<<" "<<count[1]<<" "<<count[2]<<" "<<count[3]<<" "<<count[4]<<" "<<count[5]<<endl;
}


