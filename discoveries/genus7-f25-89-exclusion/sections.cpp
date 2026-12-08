#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>
using namespace std;
struct Pt{int x=-1,y=-1;bool operator==(const Pt &p)const{return x==p.x&&y==p.y;}};
int md(int a){int x=a%5;return x<0?x+5:x;}
using A=array<int,4>;using Vec=vector<int>;using Mat=vector<Vec>;
struct FF{
 int d,q; static constexpr int p[5]={1,5,25,125,625};A poly;
 vector<A> digs;vector<vector<int>> plus,mul;vector<int> neg,iv,frob;vector<Pt> pts;
 FF(int d,A poly):d(d),q(p[d]),poly(poly),digs(q),plus(q,vector<int>(q)),mul(plus),neg(q),iv(q),frob(q){
  for(int i=0;i<q;i++)for(int k=0;k<d;k++)digs[i][k]=(i/p[k])%5;
  for(int i=0;i<q;i++){
   for(int k=0;k<d;k++)neg[i]+=p[k]*md(-digs[i][k]);
   for(int j=0;j<q;j++){
    int z[7]={};int a=0,b=0;
    for(int k=0;k<d;k++){a+=p[k]*md(digs[i][k]+digs[j][k]);for(int h=0;h<d;h++)z[k+h]+=digs[i][k]*digs[j][h];}
    for(int k=2*d-2;k>=d;k--)for(int h=0;h<d;h++)z[k-d+h]-=poly[h]*z[k];
    for(int k=0;k<d;k++)b+=p[k]*md(z[k]);
    plus[i][j]=a;mul[i][j]=b;
    if(b==1){assert(!iv[i]);iv[i]=j;}
   }
  }
  pts.push_back({});
  for(int x=0;x<q;x++){
   frob[x]=pow(x,5);
   int v=add(add(pow(x,3),mul[x][2]),1);
   for(int y=0;y<q;y++)if(mul[y][y]==v)pts.push_back({x,y});
  }
  for(int i=1;i<q;i++)assert(iv[i]);
 }
 int add(int a,int b)const{return plus[a][b];}
 int sub(int a,int b)const{return plus[a][neg[b]];}
 int pow(int a,int n)const{int y=1;while(n-->0)y=mul[y][a];return y;}
 Pt minus(Pt a)const{return a.x<0?a:Pt{a.x,neg[a.y]};}
 Pt sum(Pt a,Pt b)const{
  if(a.x<0)return b;if(b.x<0)return a;
  int s=0;
  if(a.x==b.x){
   if(add(a.y,b.y)==0)return {};
   s=mul[add(mul[3][pow(a.x,2)],2)][iv[mul[2][a.y]]];
  }else s=mul[sub(a.y,b.y)][iv[sub(a.x,b.x)]];
  int x=sub(sub(pow(s,2),a.x),b.x);
  return {x,sub(mul[s][sub(a.x,x)],a.y)};
 }
 Pt times(int m,Pt a)const{if(m<0)return times(-m,minus(a));Pt r;while(m-->0)r=sum(r,a);return r;}
 Pt graph(Pt a,int u,int v)const{
  if(a.x<0)return a;return sum(times(u,a),times(v,{frob[a.x],frob[a.y]}));
 }
 // Use pole basis sorted by lexicographic (power of x,power of y), deliberately unlike the Python weight order.
 Vec jet(int n,Pt a,bool deriv=false)const{
  Vec v;
  for(int i=0;i<=n/2;i++)for(int j=0;j<2;j++)if(2*i+3*j<=n){
   if(a.x<0){v.push_back(2*i+3*j==n-(int)deriv?(j?4:1):0);continue;}
   int x=a.x,y=a.y,t=mul[pow(x,i)][j?y:1];
   if(deriv){
    int r=i?mul[mul[(2*i)%5][pow(x,i-1)]][j?pow(y,2):y]:0;
    int s=j?mul[pow(x,i)][add(mul[3][pow(x,2)],2)]:0;
    t=add(r,s);
   }
   v.push_back(t);
  }
  assert((int)v.size()==n);return v;
 }
 Vec tensor(int A,int B,Pt P,Pt Q,bool deriv)const{
  Vec a=jet(A,P),b=jet(B,Q,deriv),r;for(int x:a)for(int y:b)r.push_back(mul[x][y]);return r;
 }
};
Mat kernel(Mat mat,int D){
 int n=mat[0].size(),r=0;Vec piv;
 // Forward elimination; back substitution is done separately on each free variable.
 for(int j=0;j<n;j++){
  int k=r;while(k<(int)mat.size()&&!mat[k][j])k++;
  if(k==(int)mat.size())continue;swap(mat[k],mat[r]);int iv=Vec{0,1,3,2,4}[mat[r][j]];
  for(int l=j;l<n;l++)mat[r][l]=md(mat[r][l]*iv);
  for(int h=r+1;h<(int)mat.size();h++){
   int t=mat[h][j];if(!t)continue;
   for(int l=j;l<n;l++)mat[h][l]=md(mat[h][l]-t*mat[r][l]);
  }
  piv.push_back(j);r++;
 }
 Mat out;
 for(int j=0;j<n;j++)if(find(piv.begin(),piv.end(),j)==piv.end()){
  Vec v(n);v[j]=1;
  for(int h=r-1;h>=0;h--){int z=0;for(int k=piv[h]+1;k<n;k++)z+=mat[h][k]*v[k];v[piv[h]]=md(-z);}
  out.push_back(v);
 }
 assert((int)out.size()==D);return out;
}
using Row=array<array<int,7>,4>;
vector<Row> rows(const FF&F,const Mat&ker,int A,int B,int u,int v,Pt shift,bool rational){
 vector<Row> rr;
 for(Pt P:F.pts)for(Pt Q:F.pts){
  if(rational&&(P.x>=5||P.y>=5||Q.x>=5||Q.y>=5))continue;
  Vec val=F.tensor(A,B,P,F.sum(Q,shift),F.graph(P,u,v)==Q);
  Row R={};for(int i=0;i<(int)ker.size();i++)for(int j=0;j<(int)val.size();j++)
   if(ker[i][j])for(int k=0;k<F.d;k++)R[k][i]+=F.digs[val[j]][k]*ker[i][j];
  for(auto &w:R)for(int &z:w)z%=5;rr.push_back(R);
 }
 return rr;
}
int count(const vector<Row>&R,const Vec&x,int e){
 int n=0;for(auto &v:R){
  bool z=true;
  for(int i=0;i<e&&z;i++){int s=0;for(int j=0;j<(int)x.size();j++)s+=x[j]*v[i][j];if(s%5)z=false;}
  n+=z;
 }return n;
}
vector<Vec> projective(int D){
 vector<Vec> out;int lim=1;for(int i=0;i<D;i++)lim*=5;
 for(int i=1;i<lim;i++){auto n=i;Vec a(D);for(int &j:a){j=n%5;n/=5;}if(*find_if(a.begin(),a.end(),[](int a){return a!=0;})==1)out.push_back(a);}
 return out;
}
void section(int a,int d,int u,int v,int N,int D,const FF&J,const FF&F,const FF&H){
 int A=a+N,B=d+1; assert((int)J.pts.size()>A+B*N);
 for(auto S:F.pts){
  if(S.x>=5||S.y>=5||(D==6&&S.x>=0))continue;
  Mat M;
  for(Pt p:J.pts){Vec w=J.tensor(A,B,p,J.sum(J.graph(p,u,v),S),false);
   for(int i=0;i<J.d;i++){Vec r;for(int k:w)r.push_back(J.digs[k][i]);M.push_back(r);}
  }
  Mat K=kernel(M,D);auto f5=rows(F,K,A,B,u,v,S,true),f25=rows(F,K,A,B,u,v,S,false);
  vector<Row> f125;if(D==7)f125=rows(H,K,A,B,u,v,S,false);
  int short_list=0,left=0;
  for(auto &x:projective(D)){
    auto p=count(f5,x,F.d);
    if((D==6&&p!=13)||(D==7&&(p<12||p>14)))continue;
    auto q=count(f25,x,F.d);
    if(D==6){left+=q==89;continue;}
    if(q<88||q>90)continue;short_list++;
    auto r=count(f125,x,H.d);
    // delta=1; retain an intentionally weak necessary condition.
    if(r+13-p==28&&q<=89)left++;
  }
  cout<<"type "<<D<<" graph "<<u<<","<<v<<" shift "<<S.x<<","<<S.y<<" shortlist "<<short_list<<" left "<<left<<"\n";
  assert(left==0);
 }
}
int main(){
 FF f(2,{3,0,0,0}),h(3,{1,2,0,0}),j(4,{3,0,0,0});assert(f.pts.size()==35&&h.pts.size()==112&&j.pts.size()==595);
 section(5,5,1,2,19,6,j,f,h);section(3,4,0,1,5,7,h,f,h);section(3,4,-1,-1,5,7,h,f,h);
 // independent genus-three quotient scan
 int count53=0;
 for(int a=0;a<5;a++)for(int b=0;b<5;b++)for(int c=0;c<5;c++)for(int d=0;d<5;d++)if(a||b){
  int s=!a?1:0;
  if(a)for(int z=0;z<f.q;z++)s+=f.pow(z,2)==a;
  for(auto [x,y]:f.pts)if(x>=0){int w=f.add(f.add(f.mul[a][f.pow(x,2)],f.mul[b][y]),f.add(f.mul[c][x],d));for(int z=0;z<f.q;z++)s+=f.pow(z,2)==w;}
  count53+=s==53;
 }
 cout<<"genus3 sections with 53: "<<count53<<"\n";assert(!count53);
}
