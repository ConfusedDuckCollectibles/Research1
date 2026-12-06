#include <vector>
#include <array>
#include <map>
#include <iostream>
#include <cassert>
using namespace std; using P=vector<int>;
int r(int x){return (x%19+19)%19;}
int pw(int a,int n){int z=1;while(n){if(n&1)z=r(z*a);a=r(a*a);n/=2;}return z;}
P cl(P a){while(a.size()&&!a.back())a.pop_back();return a;}
P sub(P a,P b,int c,int k=0){if(a.size()<b.size()+k)a.resize(b.size()+k);for(int i=0;i<(int)b.size();++i)a[i+k]=r(a[i+k]-c*b[i]);return cl(a);}
P quo(P a,P b,bool exact){a=cl(a);b=cl(b);assert(!b.empty());P z(a.size()>=b.size()?a.size()-b.size()+1:0);while(a.size()>=b.size()){int k=a.size()-b.size();int c=r(a.back()*pw(b.back(),17));z[k]=c;a=sub(a,b,c,k);}if(!exact)return a;assert(a.empty());return cl(z);}
P gcd(P a,P b){a=cl(a);b=cl(b);while(!b.empty()){P c=quo(a,b,false);a=b;b=c;}if(a.size()){int t=pw(a.back(),17);for(auto& x:a)x=r(x*t);}return a;}
P der(P a){if(a.empty())return a;for(int i=1;i<(int)a.size();++i)a[i-1]=r(a[i]*i);a.pop_back();return cl(a);}
P odd(P f){f=cl(f);if(f.size()<2)return {1};P G=gcd(f,der(f)),W=quo(f,G,true),out{1};for(int i=1;W.size()>1;++i){P Y=gcd(W,G),F=quo(W,Y,true);if(i%2){P z(out.size()+F.size()-1);for(int j=0;j<(int)out.size();++j)for(int k=0;k<(int)F.size();++k)z[j+k]=r(z[j+k]+out[j]*F[k]);out=cl(z);}W=Y;G=quo(G,Y,true);}return out;}
int ch(int x){x=r(x);return x?(pw(x,9)==1?1:-1):0;}
int bin[7][7];int taylor(P f,int x,int k){int z=0;for(int j=k;j<(int)f.size();j++)z+=f[j]*bin[j][k]*pw(x,j-k);return r(z);}
int main(){
 for(int j=0;j<7;j++){bin[j][0]=bin[j][j]=1;for(int k=1;k<j;k++)bin[j][k]=bin[j-1][k]+bin[j-1][k-1];}
 const P H{1,0,1,3,0,1}; vector<array<int,2>> points;
 for(int x=0;x<19;x++)for(int y=0;y<19;y++)if(r(y*y)==taylor(H,x,0)){assert(y);points.push_back({x,y});}
 assert(points.size()==34);
 map<pair<int,int>,int> hist;int scanned=0;
 for(int n=1;n<2476099;n++){int t=n;P A(4);int l=0;for(int i=0;i<4;i++){A[i]=t%19;t/=19;if(!l&&A[i])l=A[i];}int b=t; if(!l)l=b;if(l!=1&&l!=2)continue;
   P Q(7);for(int i=0;i<4;i++)for(int j=0;j<4;j++)Q[i+j]=r(Q[i+j]+A[i]*A[j]);Q=sub(Q,H,b*b);
   ++scanned;int np=1;
   if(A[3])np+=ch(A[3]);else if(!b){int j=2;while(j&&!A[j])--j;np+=ch(A[j]);}
   for(auto [x,y]:points){int d=r(taylor(A,x,0)+b*y);np+=1;
    if(d){np+=ch(d);continue;}
    if(b){for(int k=1;k<=6;k++)if(int z=taylor(Q,x,k)){if(k%2==0)np+=ch(z*-2*b*y);break;}}
    else{for(int k=1;k<=3;k++)if(int z=taylor(A,x,k)){if(k%2==0)np+=ch(z);break;}}
   }
   if(np>=49){P o=odd(b?Q:A);int ram=b?o.size()-1+(!A[3]):2*(o.size()-gcd(o,H).size());++hist[{np,ram}];}
 }
 cout<<scanned<<"\n";for(auto [k,v]:hist)cout<<k.first<<" "<<k.second<<" "<<v<<"\n";
}
