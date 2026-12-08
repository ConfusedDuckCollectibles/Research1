#include <bits/stdc++.h>
using namespace std;
using A = array<uint64_t,4>;
bool sub(const A& x,const A& y){
    for(int j=0;j<4;j++) if(x[j]&~y[j])return false;
    return true;
}
int weight(const A& x){
    int n=0;
    for(auto y:x)n+=__builtin_popcountll(y);
    return n;
}
vector<A> minimal(const set<A>& points){
    array<vector<A>,257> bins;
    for(const auto& x:points)bins[weight(x)].push_back(x);
    vector<A> keep;
    for(const auto& bin:bins) for(const auto& x:bin){
        bool add=true;
        for(const auto& y:keep) if(sub(y,x)){add=false;break;}
        if(add)keep.push_back(x);
    }
    return keep;
}
void write(const vector<A>& masks,const char *path){
    ofstream f(path);
    for(const auto& a:masks){
        for(int j=3;j>=0;j--)f<<hex<<setfill('0')<<setw(16)<<a[j];
        f<<'\n';
    }
}
int main(){
    ifstream in("allcovers.txt");
    set<A> full,pairs;
    int total=0;
    for(string l;getline(in,l);){
        istringstream r(l);
        int P[256]{},n=0;
        for(int x;r>>x;){assert(x>=0&&x<256&&!P[x]);P[x]=1;n++;}
        assert(n==16);
        for(int h=128;h;h/=2)
            for(int i=0;i<256;i+=2*h)
                for(int j=i;j<i+h;j++){
                    int x=P[j],y=P[j+h];P[j]=x+y;P[j+h]=x-y;
                }
        A a{};
        for(int j=0;j<256;j++)if(!P[j])a[j>>6]|=uint64_t(1)<<(j&63);
        full.insert(a);
        total++;
    }
    assert(total==1788&&full.size()==1788);
    auto single=minimal(full);
    assert(single.size()==606);
    for(size_t i=0;i<single.size();i++) for(size_t j=0;j<=i;j++){
        A z;
        for(int k=0;k<4;k++)z[k]=single[i][k]&single[j][k];
        pairs.insert(z);
    }
    auto paired=minimal(pairs);
    assert(paired.size()==24916);
    write(single,"masks-1.txt");
    write(paired,"masks-2.txt");
    cout<<total<<" cover representatives, "<<full.size()<<" distinct masks, "<<single.size()
        <<" minimal masks, "<<paired.size()<<" minimal pair masks\n";
}
