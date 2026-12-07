// Build exact nesting-compatibility bitmaps for an ordered list of cut profiles.
// Only ordinary integer subset checks; no numerical solver.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using Limb=std::uint64_t;
struct Mask { std::uint32_t size; std::array<Limb,8> limb; };
using Sequence=std::vector<Mask>;
struct Profile { Sequence full, base; };
template<class T> T get() {
    T v{};
    if (!std::cin.read(reinterpret_cast<char*>(&v),sizeof(T))) throw std::runtime_error("short input");
    return v;
}
Sequence read_sequence() {
    Sequence x(get<std::uint32_t>());
    for(auto& a:x) {
        a.size=get<std::uint32_t>();
        for(auto& k:a.limb) k=get<Limb>();
    }
    return x;
}
bool subset(const Mask& a,const Mask& b) {
    for(int w=0;w<8;++w) if (a.limb[w]&~b.limb[w]) return false;
    return true;
}
// Each input forms a chain already. The merged order is a chain iff every
// adjacent pair crossing the inputs is nested. Equal ranks force equality.
bool merge_ok(const Sequence& a,const Sequence& b) {
    std::size_t i=0,j=0;
    const Mask* last=nullptr;
    bool last_source=false;
    while(i<a.size() && j<b.size()) {
        bool source=a[i].size<=b[j].size;
        const Mask& next=source?a[i++]:b[j++];
        if(last && source!=last_source && !subset(*last,next)) return false;
        last=&next; last_source=source;
    }
    if(i<a.size() && !last_source && !subset(*last,a[i])) return false;
    if(j<b.size() && last_source && !subset(*last,b[j])) return false;
    return true;
}
int main() {
    std::ios::sync_with_stdio(false);
    std::vector<std::vector<Profile>> D(get<std::uint32_t>());
    for(auto& level:D) {
        level.resize(get<std::uint32_t>());
        for(auto& p:level) {p.full=read_sequence();p.base=read_sequence();}
    }
    for(std::size_t a=0;a<D.size();++a)
      for(std::size_t b=a+1;b<D.size();++b) {
        auto& X=D[a]; auto& Y=D[b];
        const std::size_t nx=(X.size()+63)/64,ny=(Y.size()+63)/64;
        std::vector<Limb> AB(X.size()*ny),BA(Y.size()*nx);
        for(std::size_t i=0;i<X.size();++i)
          for(std::size_t j=0;j<Y.size();++j)
            if(merge_ok(X[i].full,Y[j].full)&&merge_ok(X[i].base,Y[j].base)) {
               AB[i*ny+j/64]|=Limb(1)<<(j%64);
               BA[j*nx+i/64]|=Limb(1)<<(i%64);
            }
        std::cout.write(reinterpret_cast<const char*>(AB.data()),AB.size()*sizeof(Limb));
        std::cout.write(reinterpret_cast<const char*>(BA.data()),BA.size()*sizeof(Limb));
      }
}
