#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using U=uint8_t;
using Row=std::array<U,3>;
using W=uint32_t;
constexpr int L=25*25*25, H=1<<18;
U suma[25][25], prod[25][25];
struct Fiber{
    std::vector<W> low,high;
    std::vector<U> tab;
    Fiber():low(L),high(L),tab(H,255){}
};
Row unpack(int i){return {U(i/625),U(i/25%25),U(i%25)};}
bool norm(const Row& v){for(auto x:v)if(x)return x==1;return false;}
int dot(const Row& a,const U* b){
    return suma[prod[a[2]][b[2]]][suma[prod[a[1]][b[1]]][prod[a[0]][b[0]]]];
}
W word(const Row& v){
    W w=0;for(int i=2;i>=0;i--){w=(w<<8)|((v[i]%5)<<4)|(v[i]/5);}
    return w;
}
W compact(W u){
    return (u&7)|((u>>1)&56)|((u>>2)&448)|((u>>3)&3584)|((u>>4)&28672)|((u>>5)&229376);
}
W combine(W a,W b){
    W s=a+b;
    W over=((s+0x333333)&0x888888)>>3;
    return compact(s-over-(over<<2));
}
int main(int argc,char**argv){
    assert(argc==2);
    for(int a=0;a<25;a++)for(int b=0;b<25;b++){
        const int x=a/5,y=a%5,z=b/5,t=b%5;
        suma[a][b]=(y+t)%5+5*((x+z)%5);
        prod[a][b]=(y*t+2*x*z)%5+5*((x*t+y*z)%5);
    }
    for(int a=0;a<25;a++)for(int b=0;b<25;b++)assert(combine(word({U(a),U(b),U(a)}),word({U(b),U(a),U(b)}))==compact(word({suma[a][b],suma[a][b],suma[a][b]})));
    std::ifstream in(argv[1],std::ios::binary);assert(in);
    std::vector<Fiber> fibers(36);
    for(Fiber& f:fibers){
        std::array<U,126> b;
        in.read(reinterpret_cast<char*>(b.data()),b.size());assert(in.gcount()==126);
        for(int i=0;i<L;i++){
            const auto v=unpack(i);
            f.low[i]=word({U(dot(v,b.data())),U(dot(v,b.data()+6)),U(dot(v,b.data()+12))});
            f.high[i]=word({U(dot(v,b.data()+3)),U(dot(v,b.data()+9)),U(dot(v,b.data()+15))});
            int bad=0;for(int j=18;j<126;j+=3)bad+=!dot(v,b.data()+j);
            assert(i?bad<=3:bad==36);
            f.tab[compact(word(v))]=i?bad:128;
        }
    }
    assert(in.peek()==EOF);
    std::array<uint8_t,L> ones{};
    std::array<bool,L> overflow{};
    unsigned total=0,n86=0;
    for(int h=0;h<L;h++)if(h==0||norm(unpack(h))){
        ones.fill(0);overflow.fill(false);
        for(const Fiber& f:fibers){
            W a=f.low[h];
            for(int j=0;j<L;j++){
                U k=f.tab[combine(a,f.high[j])];
                ones[j]+=k&127u;
                overflow[j]|=k>>7;
            }
        }
        const Row p=unpack(h);
        for(int t=0;t<L;t++)if(h||norm(unpack(t))){
            ++total;
            if(!overflow[t]&&ones[t]==86){
                const Row q=unpack(t);
                ++n86;
                std::cout<<int(p[0])+25*int(q[0])+625*int(p[1])<<' '<<int(q[1])+25*int(p[2])+625*int(q[2])<<'\n';
            }
        }
    }
    assert(total==10172526);
    std::cerr<<"checked "<<total<<" horizontal 86 "<<n86<<'\n';
}
