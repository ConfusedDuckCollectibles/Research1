#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using U=uint16_t;
constexpr U O=0xffff;
U m[1024][1024], conjg[1024], inv[1024];
U small(U x,U y) {
   unsigned p=0;
   for(unsigned j=0;j<5;++j) if((y>>j)&1) p^=x<<j;
   for(int j=8;j>=5;--j) if((p>>j)&1) p^=41u<<(j-5);
   return p;
}
U prod(U x,U y) {
   U a=x%32,b=x/32,c=y%32,d=y/32;
   return (small(a,c)^small(b,d)) + 32*(small(a,d)^small(b,c)^small(b,d));
}
struct Point {
   U x,y;
   bool operator==(const Point& z)const {return x==z.x && y==z.y;}
};
Point step(Point a) {
   if(a.x==O) return {0,1};
   if(a.x==0) return {O,O};
   U v=m[a.y^1][inv[a.x]];
   U x=m[v][v]^v^a.x;
   return {x,U(m[v][a.x^x]^a.y^x)};
}
U eval(U c,U x,U y,U z) {
    return m[c&31][x]^m[(c>>5)&31][y]^m[c>>10][z];
}
U first(U c,Point p) {
    if(p.x==O) return (c>>5)&31;
    if(p.x==0) return c>>10;
    U x2=m[p.x][p.x];
    return eval(c,x2,m[x2][p.x],m[p.x][p.y^1]);
}
U second(U c,Point p) {
    return p.x==O ? c>>10 : eval(c,1,p.x,p.y);
}
int leading(U t){ return (t>>10)?t>>10:((t>>5)&31)?((t>>5)&31):(t&31); }
unsigned pack(U a,U b,U c,U d){return (a<<15)|(b<<10)|(c<<5)|d;}
bool is_point(int x,int y){return (m[y][y]^m[x][y]^m[m[x][x]][x])==1;}
int main(){
    for(int i=0;i<1024;i++)for(int j=0;j<1024;j++){m[i][j]=prod(i,j);if(m[i][j]==1)inv[i]=j;}
    for(int i=0;i<1024;i++){
        U t=i;for(int j=0;j<5;j++)t=m[t][t];conjg[i]=t;
        assert((i==t)==(i<32));
    }
    vector<Point> S={{O,O}}, T, R={{O,O}};
    // Classify points by the unique AS solution pair, not by visiting all y-coordinate pairs.
    array<int,1024> as;as.fill(-1);
    for(int t=0;t<1024;t++)as[m[t][t]^t]=t;
    R.push_back({0,1});
    for(U x=1;x<1024;x++){
        const int t=as[m[m[m[x][x]][x]^1][m[inv[x]][inv[x]]]];
        if(t<0)continue;
        for(U e=0;e<2;e++){
            const Point p={x,m[x][t^e]}, q=step(p);
            assert(is_point(p.x,p.y)&&step(q)==p);
            const bool take=p.x>q.x||(p.x==q.x&&p.y>q.y);
            if(p.x<32&&p.y<32){R.push_back(p);if(take)S.push_back(p);}
            else if(take&&q==Point{conjg[p.x],conjg[p.y]})T.push_back(p);
        }
    }
    assert(R.size()==44&&S.size()==22&&T.size()==22);
    vector<U> torus;
    for(U u=1;u<1024;u++)if(m[u][conjg[u]]==1)torus.push_back(u);
    assert(torus.size()==33);
    vector<uint8_t> s_count(1<<20),t_count(1<<20);
    for(unsigned h=1;h<(1u<<20);h++){
        U a=h>>15,b=(h>>10)&31,c=(h>>5)&31,d=h&31;
        unsigned cs=(a==0),ct=0;
        for(U u=0;u<32;u++)cs+=((m[m[m[a][u]^b][u]^c][u]^d)==0);
        a=h>>10;b=h&1023;c=conjg[b];d=conjg[a];
        for(U u:torus)ct+=((m[m[m[a][u]^b][u]^c][u]^d)==0);
        s_count[h]=cs;t_count[h]=ct;
    }
    s_count[0]=t_count[0]=255;
    using Row=array<unsigned,44>;
    vector<Row> fs(32768),gs(32768);
    for(unsigned i=0;i<32768;i++) for(int j=0;j<22;j++){
        auto a=S[21-j],b=step(a),c=T[21-j];
        fs[i][2*j]=pack(first(i,a),0,0,first(i,b));
        gs[i][2*j]=pack(0,second(i,a),second(i,b),0);
        fs[i][2*j+1]=first(i,c)<<10;
        gs[i][2*j+1]=second(i,c);
    }
    uint64_t invalid=0,cand=0;array<uint64_t,133> hist{};
    for(U g=0;g<32768;g++) for(U f=0;f<32768;f++){
        // Last nonzero coefficient (ordering f, then g) normalized to 1.
        if((g?leading(g):leading(f))!=1)continue;
        ++cand;int n=0;bool valid=true;
        for(unsigned j=0;j<44;j++){
            U z=(j%2?t_count:s_count)[fs[f][j]|gs[g][j]];
            if(z==255){valid=false;break;}
            n+=z;
        }
        if(valid)++hist[n];else ++invalid;
    }
    cout<<"stable candidates "<<cand<<" invalid "<<invalid<<" hits "<<hist[72]<<"\n";
    for(int i=0;i<133;i++) { if(hist[i]) cout<<i<<":"<<hist[i]<<" "; } cout<<"\n";
    cand=0;hist.fill(0);
    unsigned char u_count[1024]={};
    for(U b=0;b<32;b++)for(U a=0;a<32;a++)for(U u=0;u<32;u++)
        u_count[32*b+a]+=((m[m[m[u][u]^b][u]][1]^a)==0);
    vector<array<U,44>> arow(32768),brow(1024);
    for(unsigned j=0;j<44;j++){
        Point p=R[43-j];
        for(U a=0;a<32768;a++)arow[a][j]=second(a,p);
        for(U b=0;b<1024;b++)brow[b][j]=(p.x==O?b>>5:m[b>>5][p.x]^(b&31))<<5;
    }
    for(U a=0;a<32768;a++)for(U b=0;b<1024;b++){
        unsigned n=0;++cand;
        for(int j=0;j<44;j++)n+=u_count[arow[a][j]|brow[b][j]];
        ++hist[n];
    }
    cout<<"unstable candidates "<<cand<<" invalid 0 hits "<<hist[72]<<"\n";
    for(int i=0;i<133;i++) { if(hist[i]) cout<<i<<":"<<hist[i]<<" "; } cout<<"\n";
}
