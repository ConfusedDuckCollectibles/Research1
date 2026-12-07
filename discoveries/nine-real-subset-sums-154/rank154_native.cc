// Exact integer acceleration for cap-154 rank intervals and rank inequalities.
#include <algorithm>
#include <cstdint>
using W=uint64_t;
using S=int16_t;
constexpr int V=512, L=8, T=513, BITS=9;
static int pop(W w){return __builtin_popcountll(w);}
static int card(const W* a){
    int n=0;for(int j=0;j<L;++j)n+=pop(a[j]);return n;
}
extern "C" int bounds154(int n,const W* words,const W* down,const W* up,
                      const S* transfers_hi,const S* transfers_lo,
                      int m,const W* prefixes,const S* cuts,S* lo,S* hi){
  for(int i=0;i<n-1;++i){
    const W* a=words+i*L;
    const W* b=a+L;
    W w[L];
    for(int k=0;k<L;++k)w[k]=a[k]^b[k];
    const int offset=card(a), right=card(b)+1;
    for(int k=0;k<L;++k){
      W set=w[k];
      while(set){
        int f=__builtin_ctzll(set);
        const int j=k*64+f;
        set&=set-1;
        int low=offset, high=right;
        for(int q=0;q<L;++q){
          low+=pop(down[j*L+q]&w[q]);
          high-=pop(up[j*L+q]&w[q]);
        }
        lo[j]=S(low);hi[j]=S(high);
      }
    }
  }
  for(;;){
    bool changed=false;
    for(int i=0;i<V;++i)if(lo[i]>hi[i]||lo[i]<0||hi[i]>V)return 0;
    auto lower=[&](int vertex,int value){
      if(lo[vertex]<value){lo[vertex]=S(value);changed=true;}
    };
    auto upper=[&](int vertex,int value){
      if(hi[vertex]>value){hi[vertex]=S(value);changed=true;}
    };
    for(int d=0;d<BITS;++d){
      int bit=1<<d;
      const S* u=transfers_hi+d*T;
      const S* l=transfers_lo+d*T;
      for(int x=0;x<V;++x) if(!(x&bit)){
        int y=x|bit;
        upper(y,u[hi[x]]);
        lower(x,l[lo[y]]);
      }
    }
    for(int j=0;j<m;++j){
      const W* set=prefixes+j*L;
      const int k=cuts[j];
      for(int d=0;d<BITS;++d){
        const int bit=1<<d, g=d+144;
        for(int r=0;r<L;++r){
          W q=set[r];
          while(q){
            int u=64*r+__builtin_ctzll(q);
            q&=q-1;
            if(u&bit)continue;
            const int w=u|bit;
            upper(w,std::max(k+147,hi[u]+g));
            if(lo[w]>=k+148)lower(u,lo[w]-g);
          }
        }
      }
    }
    if(!changed)return 1;
  }
}
extern "C" void rankrows154(const S* lo,const S* hi,const int32_t* codes,S* rhs){
  for(int i=0;i<V;++i){
    const int h=hi[i];
    const int32_t* code=codes+i*V;
    for(int j=0;j<V;++j){
      const int r=lo[j]-h;
      if(r>0 && rhs[code[j]]<r)rhs[code[j]]=S(r);
    }
  }
}
