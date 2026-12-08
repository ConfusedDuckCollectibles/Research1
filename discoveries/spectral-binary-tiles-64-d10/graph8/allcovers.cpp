#include <bits/stdc++.h>
using namespace std;using M=bitset<256>;
M Bm[256];vector<int> through[256];int B[]={0,27,39,57,77,84,107,119,139,152,172,186,206,223,232,252};
unordered_set<string> seen;
uint64_t nodes=0,sol=0;
vector<int> C{0};
void dfs(M covered){
    if(++nodes>30000000) return;
    if(covered.all()){
        sol++;
        int W[256]{};for(int x:C)W[x]=1;
        for(int h=1;h<256;h*=2)for(int i=0;i<256;i+=2*h)for(int j=i;j<i+h;j++){int a=W[j],b=W[j+h];W[j]=a+b;W[j+h]=a-b;}
        string s;for(int w:W)s+=char(w==0);
        if(seen.insert(s).second){for(int x:C)cout<<x<<" ";cout<<"\n";}
        return;
    }
    vector<int> best;
    for(int x=0;x<256;x++)if(!covered[x]){
        vector<int> can;
        for(int y:through[x])if((Bm[y]&covered).none())can.push_back(y);
        if(can.empty())return;
        if(best.empty()||can.size()<best.size())best=move(can);
        if(best.size()==1)break;
    }
    for(int y:best){C.push_back(y);dfs(covered|Bm[y]);C.pop_back();}
}
int main(){for(int y=0;y<256;y++)for(int x:B){Bm[y].set(x^y);through[x^y].push_back(y);}
dfs(Bm[0]);cerr<<"nodes "<<nodes<<" covers through zero "<<sol<<" unique Walsh zero masks "<<seen.size()<<"\n";
}
