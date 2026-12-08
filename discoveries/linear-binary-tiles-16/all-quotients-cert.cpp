#include <bits/stdc++.h>
using namespace std;
vector<int> S,Z;
int targ,N,trials;
bool rec(int d,int last){
    if(d==targ)return true;
    if(++trials>100000)return false;
    for(int x=last+1;x<N;x++){
        bool yes=true;
        for(int j=0;j<d;j++)if((S[j]^x)<x||!Z[S[j]^x]){yes=false;break;}
        if(!yes)continue;
        for(int j=0;j<d;j++)S[d+j]=S[j]^x;
        if(rec(2*d,x))return true;
    }
    return false;
}
vector<int> cert(vector<int> A){
    targ=A.size();S.assign(targ,0);Z.assign(N,0);
    for(int x=0;x<N;x++){
        int w=0;for(int a:A)w+=__builtin_parity(a&x)?-1:1;Z[x]=w==0;
    }
    trials=0;assert(rec(1,0));return S;
}
int main(){
    ifstream f("all-quotients-input.txt");int id,d,h=0;
    while(f>>id>>d){
      N=1<<(15-d);vector<int>A(1<<(11-d)),B(16);
      for(int&v:A){if(!(f>>v))return 2;}for(int&v:B){if(!(f>>v))return 2;}
      assert(set<int>(A.begin(),A.end()).size()==A.size());
      assert(set<int>(B.begin(),B.end()).size()==B.size());
      auto X=cert(A),Y=cert(B);cout<<id<<" "<<d;
      for(int x:X)cout<<" "<<x;for(int x:Y)cout<<" "<<x;cout<<"\n";++h;
    }
    assert(h==1596);
}
