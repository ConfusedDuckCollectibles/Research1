"""Independent annual fit via scalar orthogonal projection; shares input decoder."""
from math import fsum, sqrt
from replay import SOURCES, MODES, series, windows, fit
def bases(x,k,mode):
    a=[1.,x-2010.]
    if mode=='quadratic': a.append((x-2010.)**2)
    if mode in ('fixed-2012','fitted-break'): a.append(max(0.,x-k))
    return a
def evaluate(t,y,u,k,m):
    T=[bases(x,k,m) for x in t]; U=[bases(x,k,m) for x in u]
    Z=[]; W=[]
    dot=lambda x,y:fsum(a*b for a,b in zip(x,y))
    for v,w in zip(zip(*T),zip(*U)):
        v,w=list(v),list(w)
        for z,h in zip(Z,W):
            p=dot(v,z)
            v=[a-p*b for a,b in zip(v,z)]
            w=[a-p*b for a,b in zip(w,h)]
        n=sqrt(dot(v,v))
        if n<1e-10: return float('inf'),[]
        Z.append([a/n for a in v]);W.append([a/n for a in w])
    c=[dot(z,y) for z in Z]
    pred=lambda V: [dot(v,c) for v in zip(*V)]
    return fsum((a-b)**2 for a,b in zip(y,pred(Z))),pred(W)

for s in SOURCES:
    t,y=series(s,1); r=windows(t,y,2)
    for start,mode in r:
        a=t<start; b=(t>=start)&(t<start+2)
        knots=[2002+j/12 for j in range(193)] if mode=='fitted-break' else [2012.]
        rss,z=min((evaluate(t[a],y[a],t[b],k,mode) for k in knots),key=lambda z:z[0])
        assert abs(sqrt(fsum((x-p)**2 for x,p in zip(y[b],z))/sum(b))-r[start,mode])<1e-8
    for mode in MODES:
        knots=[2002+j/12 for j in range(193)] if mode=='fitted-break' else [2012.]
        rss=min(evaluate(t,y,t[:1],k,mode)[0] for k in knots)
        assert abs(rss-fit(t,y,t[:1],mode)[0])<1e-8
    print(s,'32 annual fold/model scores and four full-record fits agree')
