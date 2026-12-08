#include <algorithm>
#include <array>
#include <bit>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <vector>
using namespace std;
int R[4],I[4];
int pair4(int a,const int h[4],int b){
 int n=0;for(int i=0;i<4;i++)if(a>>i&1)n^=h[i]&b;
 return popcount(unsigned(n))&1;
}
int EP(int a,int b){
 return pair4(a&15,I,b&15)^pair4(a&15,R,b>>4)^pair4(a>>4,R,b&15);
}
vector<int> short1,short2;
bool in(int x,const vector<int>& u){return find(u.begin(),u.end(),x)!=u.end();}
int total=0,tmp=0,cl[5][4]; vector<int> S;
const int maps[5][32]={
 {2,1,0,0,1,2,0,0,0,0,2,1,0,0,1,2,0,0,0,0,0,0,-1,-1,0,1,0,0,0,1,0,0},
 {2,-1,0,0,-1,2,0,0,0,0,2,-1,0,0,-1,2,0,1,0,0,-1,0,0,0,0,0,0,1,0,0,-1,0},
 {2,0,0,1,0,2,-1,1,0,-1,2,-1,1,1,-1,3,0,-1,1,-1,1,0,0,0,-1,0,0,0,1,0,0,0},
 {1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
 {1,0,0,0,0,1,0,0,0,0,2,1,0,0,1,2,0,0,0,0,0,0,0,0,0,0,0,1,0,0,-1,0}
};
void check(const vector<int>& core){
 total++;
 vector<int> W,U;
 for(int a:core){if((a&15)==0)W.push_back(a>>4); if(!in(a&15,U))U.push_back(a&15);}
 if(any_of(W.begin(),W.end(),[&](int w){return w&&in(w,U);}))return;
 for(int w:W)for(int u:U)if(pair4(w,R,u))return;
 for(int a:core)for(int b:core)if(EP(a,b))return;
 const int k=countr_zero(unsigned(U.size()));
 int kind=3;
 for(int v:short1)if(in(v,core)||in(v&15,W))kind=1;
 if(kind==3)for(int v:short2)if(in(v,core)||in(v&15,W))kind=2;
 cl[k][kind]++;
}
void rec(const vector<vector<int>>& rows,int k,vector<int>& b){
 if(k==4){
  vector<int> c={0};for(int u:b){int sz=c.size();for(int i=0;i<sz;i++)c.push_back(c[i]^u);}
  check(c);return;
 }
 for(int x:rows[k]){b.push_back(x);rec(rows,k+1,b);b.pop_back();}
}
int main(){
 for(int gn=0;gn<5;gn++){
   const int* M=maps[gn];fill(R,R+4,0);fill(I,I+4,0);
   for(int i=0;i<4;i++)for(int j=0;j<4;j++){R[i]|=(M[4*i+j]&1)<<j;I[i]|=(M[16+4*i+j]&1)<<j;}
   short1.clear();short2.clear();
   for(int t=0;t<5764801;t++){
    // Independently verified coordinate bounds for norm <=2 never exceed 3 in the five bases.
    int u=t,a[8],b=0;for(int i=0;i<8;i++){a[i]=u%7-3;u/=7;b|=(a[i]&1)<<i;}
    int Q=0;
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)
      Q+=M[4*i+j]*(a[i]*a[j]+2*a[i+4]*a[j+4])+2*M[16+4*i+j]*(a[i+4]*a[j]-a[i]*a[j+4]);
    if(Q==1)short1.push_back(b);
    if(Q==2)short2.push_back(b);
   }
   total=0; for(auto& row:cl)fill(row,row+4,0);
   for(int p=0;p<256;p++)if(popcount(unsigned(p))==4){
    vector<vector<int>> rr;
    for(int i=0;i<8;i++)if(p>>i&1){
     vector<int> r;
     for(int x=0;x<256;x++)if((x&p)==(1<<i) && !(x&((1<<i)-1)))r.push_back(x);
     rr.push_back(r);
    }
    vector<int> z;rec(rr,0,z);
   }
   cout<<gn<<" "<<total<<" short "<<short1.size()<<" "<<short2.size()<<"\n";
   for(int k=0;k<5;k++)cout<<k<<" "<<cl[k][1]<<" "<<cl[k][2]<<" "<<cl[k][3]<<"\n";
 }
}
