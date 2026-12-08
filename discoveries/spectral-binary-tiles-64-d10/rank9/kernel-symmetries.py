import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent/'vendor'))
import pynauty as na
def basis(V):
    p={}
    for x in V:
        while x:
            k=x.bit_length()-1
            if k not in p:p[k]=x;break
            x^=p[k]
    return list(p.values())
def graph(K,d):
    by={}
    neighbors={i:[] for i in range(15)}
    called=[]
    for w in range(1,16):
        S=[x for x in K if x.bit_count()==w]
        if not S:continue
        cols=set()
        for x in S:
            i=len(neighbors)
            Q=[j for j in range(15) if x>>j&1]
            neighbors[i]=Q
            for j in Q:neighbors[j].append(i)
            cols.add(i)
        by[w]=cols
        called+=S
        if len(basis(called))==d:break
    return na.Graph(len(neighbors),directed=False,adjacency_dict=neighbors,vertex_coloring=[set(range(15)),*by.values()])
for l in open('kernels-direct.txt'):
    id,d,r,*K=map(int,l.split())
    if d!=int(sys.argv[1]):continue
    S=set(K);G=graph(K,d);gs,grpsize,*_=na.autgrp(G);B=basis(K)
    P=[]
    for g in gs:
        p=g[:15];assert sorted(p)==list(range(15))
        assert {sum(1<<p[i] for i in range(15) if x>>i&1) for x in K}==S
        if p!=list(range(15)):P.append(p)
    print(id,d,r,len(P),*(B),*sum(P,[]))
    print(id,'order',grpsize,'generators',len(P),file=sys.stderr)
