import sys,json
from pathlib import Path
from collections import Counter
from operator import xor
from functools import reduce
sys.path.insert(0,str(Path(__file__).parent/'vendor'))
import pynauty as na
def coded(K):
    M={0}
    for r in K:
        r|=(r.bit_count()%2)<<15
        M|={r^s for s in M}
    assert len(M)==64
    return M

def basis_dim(V):
    p={}
    for x in V:
        while x:
            k=x.bit_length()-1
            if k not in p:p[k]=x;break
            x^=p[k]
    return len(p)

def cg(C):
    by={}
    neighbors={i:[] for i in range(16)}
    called=[]
    for w in range(4,17,2):
        S=[x for x in sorted(C) if x.bit_count()==w]
        if not S:continue
        cols=set()
        for x in S:
            i=len(neighbors)
            Q=[j for j in range(16) if x>>j&1]
            neighbors[i]=Q
            for j in Q:neighbors[j].append(i)
            cols.add(i)
        by[w]=cols
        called+=S
        if basis_dim(called)==6:break
    assert basis_dim(called)==6
    G=na.Graph(len(neighbors),directed=False,adjacency_dict=neighbors,vertex_coloring=[set(range(16)),*by.values()])
    return na.certificate(G),na.canon_label(G),list(by)
def transport(M,p):
    return {sum(1<<p[j] for j in range(16) if x>>j&1) for x in M}
D={}
byrank=Counter()
for p in sys.argv[1:]:
 for ln in open(p):
    if ln.startswith('#') or not ln.strip():continue
    id,d,yes,*K=map(int,ln.split())
    if yes==1:continue
    C=coded(K)
    code,lab,lens=cg(C)
    real=[i for i in lab if i<16]
    key=(code,tuple(lens))
    if key in D:
        e=D[key]; q=[0]*16
        for x,y in zip(real,e['lab']):q[x]=y
        assert transport(C,q)==set(e['M'])
    else:D[key]={'K':K,'M':sorted(C),'lab':real,'src':id,'counts':{}}
    e=D[key];s=f'{d}:{yes}'
    e['counts'][s]=e['counts'].get(s,0)+1
    byrank[d,yes]+=1
print('Input sizes:',sorted(byrank.items()))
print('Union of inequivalent bases:',len(D))
print('Support-negative classes:',sum(any(k.endswith(':0') for k in z['counts']) for z in D.values()))
print('Number of classes by dimension of the generating kernel:',{i:sum(any(k.startswith(f'{i}:') for k in z['counts']) for z in D.values()) for i in range(6,10)})
json.dump(list(D.values()),open('rank9-classes.json','w'),indent=1)
