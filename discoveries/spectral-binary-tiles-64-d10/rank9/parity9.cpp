#define main oldmain
#include "pair-clique.cpp"
#undef main
int kernelrows[6],orth[512],par[512],orig[512];
int init(){
    int row[6];copy(kernelrows,kernelrows+6,row);
    int d=0,piv=0;
    for(int i=0;i<15;i++){
        int j=d;while(j<6&&!(row[j]>>i&1))++j;
        if(j==6)continue;
        swap(row[j],row[d]);for(int k=0;k<6;k++)if(k!=d&&(row[k]>>i&1))row[k]^=row[d];
        piv|=1<<i;++d;
    }
    assert(d==6);
    int m=1;orth[0]=0;
    for(int i=0;i<15;i++)if(!(piv>>i&1)){
        int w=1<<i;for(int a:row)if(a>>i&1)w^=a&-a;
        for(int j=0;j<m;j++)orth[m+j]=orth[j]^w;m*=2;
    }
    assert(m==512);return m;
}
int main(int argc,char**argv){
    ifstream f("class-candidates.txt");int ID,known,lim=stoi(argv[1]);
    while(f>>ID>>known){
        for(int&i:kernelrows)f>>i;
        if(known)continue;
        init();
        int odd=0;
        for(int x:orth)if(__builtin_parity(x))odd=x;
        vector<int> basis;
        int r=1;par[0]=0;
        for(int i=1;i<512;i*=2){
            int x=orth[i];if(__builtin_parity(x))x^=odd;
            if(find(par,par+r,x)==par+r){
                for(int j=0;j<r;j++)par[r+j]=x^par[j];r*=2;
            }
        }
        assert(r==(odd?256:512));
        vector<int>Z;
        for(int x=1;x<r;x++)if(__builtin_popcount(par[x])!=8)Z.push_back(x);
        int a=solve(Z,r,lim,r/16);
        cout<<ID<<" "<<a<<" "<<r<<" "<<nodes;
        if(a==1) {
            vector<int>K;for(int x:sol){K.push_back(par[x]);if(odd)K.push_back(par[x]^odd);}
            assert(set<int>(K.begin(),K.end()).size()==32);
            for(int x:K)for(int y:K)if(x!=y)assert(__builtin_popcount(x^y)!=8);
            for(int x:K)cout<<" "<<x;
        }
        cout<<endl;
    }
}
