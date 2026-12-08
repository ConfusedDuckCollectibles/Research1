#define main base_original
#include "support9.cpp"
#undef main
vector<array<int,512>> G;
unordered_set<U> vis;
int bb[6],mapto[512],unmap[32768];
int cumulative;
U reduce_basis(array<int,6> a){
    int r=0;
    for(int i=0;i<gfN;i++){
        int j=r;while(j<6&&!(a[j]>>i&1))++j;
        if(j==6)continue;
        swap(a[j],a[r]);for(int k=0;k<6;k++)if(k!=r&&(a[k]>>i&1))a[k]^=a[r];
        ++r;
    }
    assert(r==6);U u=0;for(int j=0;j<6;j++)u|=U(a[j])<<(9*j);return u;
}
void step(U z){
    if(!vis.insert(z).second)return;
    vector<U> Q{z};
    for(size_t i=0;i<Q.size();i++){
        for(auto const&g:G){
            array<int,6> a{};
            for(int j=0;j<6;j++)a[j]=g[(Q[i]>>(9*j))&511];
            U v=reduce_basis(a);
            if(vis.insert(v).second)Q.push_back(v);
        }
    }
    for(int j=0;j<6;j++)kernelrows[j]=mapto[(z>>(9*j))&511];
    check();
    cumulative+=Q.size();
}
long long raw=0;
void generation(int k,int n,int m){
    if(k<6){for(int j=n;j<=gfN-6+k;j++){bb[k]=1<<j;generation(k+1,j+1,m|(1<<j));}return;}
    vector<pair<int,int>> ff;
    for(int j=0;j<6;j++)for(int i=__builtin_ctz(bb[j])+1;i<gfN;i++)if(!(m>>i&1))ff.push_back({j,i});
    int prev=0;
    array<int,6> a;copy(bb,bb+6,a.begin());
    for(int k=0;k<(1<<ff.size());k++){
        int g=k^(k>>1),diff=g^prev;
        if(diff){auto[j,i]=ff[__builtin_ctz(diff)];a[j]^=1<<i;}
        U u=0;for(int j=0;j<6;j++)u|=U(a[j])<<(9*j);
        step(u);raw++;prev=g;
    }
}
int main(int argc,char**argv){
    int r=stoi(argv[1]);cutoff=stoi(argv[2]);writepositive=0;
    ifstream f("kernel-symmetries-"+to_string(r)+".txt");
    cout<<"# case line kernel_dimension result K_basis [spectrum]\n";
    int s,m;
    while(f>>currid>>gfN>>s>>m){
        vector<int>B(gfN);for(int&i:B)f>>i;
        fill(unmap,unmap+32768,-1);
        for(int i=0;i<(1<<gfN);i++){
            int v=0;for(int k=0;k<gfN;k++)if(i>>k&1)v^=B[k];
            mapto[i]=v;assert(unmap[v]<0);unmap[v]=i;
        }
        G.clear();
        for(int j=0;j<m;j++){vector<int> p(15);for(int&i:p)f>>i;
          array<int,512> a{};
          for(int i=0;i<(1<<gfN);i++){int v=0;for(int k=0;k<15;k++)if(mapto[i]>>k&1)v^=1<<p[k];
            a[i]=unmap[v];assert(a[i]>=0);}
          G.push_back(a);
        }
        vis.clear();vis.reserve(gfN==9?900000:15000);raw=0;cumulative=0;long long prev=seen;
        generation(0,0,0);assert(raw==cumulative&&raw==(long long)vis.size());
        cerr<<currid<<" raw "<<raw<<" orbits "<<seen-prev<<" cumulative "<<seen<<" yes "<<yes<<" no "<<no<<" unresolved "<<uncertain<<endl;
    }
}
