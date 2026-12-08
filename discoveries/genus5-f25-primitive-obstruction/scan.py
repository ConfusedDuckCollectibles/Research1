from collections import Counter
from itertools import product,combinations_with_replacement
import math, sys, os
import numpy as np

K=range(25)
AF=np.array([[(a%5+b%5)%5+5*((a//5+b//5)%5) for b in K] for a in K],dtype=np.int16)
alt=os.environ.get("ALT_FIELD")=="1"
F0,F1=(4,4) if alt else (2,0)
MF=np.array([[(a%5*(b%5)+F0*(a//5)*(b//5))%5+5*((a%5*(b//5)+a//5*(b%5)+F1*(a//5)*(b//5))%5) for b in K] for a in K],dtype=np.int16)
N=MF[4]
inv=np.array([0]+[list(MF[a]).index(1) for a in range(1,25)])
squares={int(MF[a,a]) for a in range(1,25)}
chi=np.array([0]+[1 if a in squares else -1 for a in range(1,25)],dtype=np.int16)
nonsquare=next(a for a in range(1,25) if chi[a]<0)
lo=np.arange(625)%25;hi=np.arange(625)//25
EF=AF[lo[:,None],lo[None,:]]+25*AF[hi[:,None],hi[None,:]]
PF=AF[MF[lo[:,None],lo[None,:]],MF[nonsquare,MF[hi[:,None],hi[None,:]]]]+25*AF[MF[lo[:,None],hi[None,:]],MF[hi[:,None],lo[None,:]]]
EN=PF[4]
EI=np.array([0]+[list(PF[a]).index(1) for a in range(1,625)],dtype=np.int16)
FR=lo+25*N[hi]
def add(a,b):return int(EF[a,b])
def mul(a,b):return int(PF[a,b])
def neg(a):return int(EN[a])
def power(a,k):
    z=1
    for _ in range(k):z=mul(z,a)
    return z
roots=[[] for _ in range(625)]
for y in range(625):roots[mul(y,y)].append(y)
def val(h,x):
    v=0
    for c in h[::-1]:v=add(mul(v,x),c)
    return v
def coeff_at(h,x,i):
    v=0
    for j in range(i,len(h)):
        v=add(v,mul(h[j],mul(math.comb(j,i)%5,power(x,j-i))))
    return v
def pmul(a,b,n=9):
    v=[0]*n
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b[:n-i]):
                if y:v[i+j]=add(v[i+j],mul(x,y))
    return v
def t_sqroot(a,s):
    b=[s]+[0]*8
    den=int(EI[mul(2,s)])
    assert den
    for i in range(1,9):
        v=a[i] if i<len(a) else 0
        for j in range(1,i):v=add(v,neg(mul(b[j],b[i-j])))
        b[i]=mul(v,den)
    return b
def x_at_branch(h,x):
    H=[coeff_at(h,x,i) for i in range(5)]
    inv1=int(EI[H[1]])
    assert H[0]==0 and inv1
    w=[0]*5
    for k in range(1,5):
        v=0
        term=[1]
        for m in range(1,5):
            term=pmul(term,w,5)
            v=add(v,mul(H[m],term[k]))
        w[k]=mul(add(int(k==1),neg(v)),inv1)
    return [x,0,w[1],0,w[2],0,w[3],0,w[4]]
def jets(h,p):
    x,y=p
    if x<0:
        s=t_sqroot(h[::-1],y)
        J=np.zeros((9,7),dtype=np.int16)
        for i in range(5):J[4-i,i]=1
        J[1:,5]=s[:8]
        J[:,6]=s
        return J
    if y:
        xs=[x,1]+[0]*7
        ys=t_sqroot([coeff_at(h,x,i) for i in range(9)],y)
    else:
        xs=x_at_branch(h,x)
        ys=[0,1]+[0]*7
    J=[[1]+[0]*8]
    for i in range(4):J.append(pmul(J[-1],xs))
    J += [ys,pmul(ys,xs)]
    return np.asarray(J,dtype=np.int16).T

def nullspace(A):
    A=np.array(A,dtype=np.int16).reshape(-1,7)
    D=0;ps=[]
    for c in range(7):
        I=np.flatnonzero(A[D:,c])
        if not len(I):continue
        j=D+int(I[0])
        A[[j,D]]=A[[D,j]]
        A[D]=MF[A[D],inv[A[D,c]]]
        fs=A[:,c].copy();fs[D]=0
        A=AF[A,N[MF[fs[:,None],A[D][None,:]]]]
        ps.append(c);D+=1
    free=[i for i in range(7) if i not in ps]
    assert len(free)==3,(D,A,ps)
    V=np.zeros((3,7),dtype=np.int16)
    for j,f in enumerate(free):
        V[j,f]=1
        for k,c in enumerate(ps):V[j,c]=N[A[k,f]]
    return V
coef=np.array([(1,a,b) for a,b in product(K,repeat=2)]+[(0,1,a) for a in K]+[(0,0,1)],dtype=np.int16)
def eval_counts(v,J):
    V=MF[v[:,None,None,:],J[None,:,:,:]]
    W=V[:,:,:,0]
    for i in range(1,7):W=AF[W,V[:,:,:,i]]
    args=np.argmax(W!=0,axis=2)
    u=np.take_along_axis(W,args[:,:,None],axis=2)[:,:,0]
    assert np.all(u!=0)
    jj=coef[:,None,:];k=np.arange(W.shape[1])[None,:]
    # Compute orders of each projective section; divide by a square, so
    # parity and quadratic character are unchanged by the denominator.
    z=np.zeros((651,W.shape[1]),dtype=np.int16)
    todo=np.ones(z.shape,dtype=bool)
    for i in range(9):
        a,b=np.nonzero(todo)
        if not len(a):break
        t=MF[coef[a],W[:,b,i].T]
        c=AF[AF[t[:,0],t[:,1]],t[:,2]]
        nz=c!=0
        if i%2==0:z[a[nz],b[nz]]=chi[c[nz]]
        todo[a[nz],b[nz]]=False
    assert not todo.any()
    return z.sum(axis=1)

def enumerate_covers(h):
    P=[(x,y) for x in range(625) for y in roots[val(h,x)]]
    P += [(-1,y) for y in roots[h[-1]]]
    R=[(x,y) for x,y in P if x<25 and y<25]
    assert len(R)==42
    assert len(P)==590
    inf=[p for p in P if p[0]==-1]
    ratjets=np.array([jets(h,p) for p in R])
    jets_all={p:jets(h,p) for p in P}
    buckets={x:roots[val(h,x)] for x in range(625)}
    def frob(p):return (p[0] if p[0]<0 else int(FR[p[0]]),int(FR[p[1]]))
    curves=[tuple(d) for d in combinations_with_replacement(R,2) if not (d[0][0]==d[1][0] and (d[0]!=d[1] or d[0][1]==0))]
    curves += [(p,frob(p)) for p in P if p<frob(p) and p[0]!=frob(p)[0]]
    curves += [tuple(inf)] # canonical class, any hyperelliptic fiber
    assert len(curves)==1152,len(curves)
    ans=Counter()
    for D in curves:
        rows=[];m=sum(p[0]>=0 for p in D)
        mm=Counter(D); mx=Counter(p[0] for p in D)
        for x,k in mx.items():
            if x<0:continue
            for y in buckets[x]:
                pt=(x,y);required=2*k*(2 if y==0 else 1)-2*mm[pt]
                J=jets_all[pt][:required]
                for r in J:
                    rows.extend([r%25,r//25])
        for pt in inf:
            req=4-2*m-2*mm[pt]
            for r in jets_all[pt][:req]:
                rows.extend([r%25,r//25])
        m=eval_counts(nullspace(rows),ratjets)
        for i,c in zip(*np.unique(m,return_counts=True)):
            ans[42+int(i)]+=int(c)
            ans[42-int(i)]+=int(c)
    assert sum(ans.values())==1152*651*2
    assert not any(76<k<84 for k in ans)
    return ans

def E_models():
    seen=set(); ds=set()
    for A,B in product(K,repeat=2):
        if (A,B) in seen:continue
        for u in range(1,25):seen.add((mul(power(u,4),A),mul(power(u,6),B)))
        if not add(mul(4,power(A,3)),mul(2,power(B,2))):continue
        Ey=[add(add(power(x,3),mul(A,x)),B) for x in K]
        if 26+sum(chi[y] for y in Ey)!=32:continue
        for a in K:
            if Ey[a]==0:continue
            delta=1+sum((1+int(chi[y]))*int(chi[add(x,neg(a))]) for x,y in enumerate(Ey))
            if abs(delta)!=10:continue
            c=1 if delta>0 else nonsquare
            s=int(inv[c])
            h=[Ey[a],0,mul(add(mul(3,power(a,2)),A),s),0,mul(mul(3,a),power(s,2)),0,power(s,3)]
            ds.add(tuple(h))
    return sorted(ds)
if __name__=="__main__":
    d=E_models(); print("Models",len(d),d,flush=True)
    totals=Counter()
    for h in d:
        a=enumerate_covers(h); totals+=a
        print(h,max([v for v in a if v<84]),a[84],sum(c for k,c in a.items() if 72<=k<84),flush=True)
    print("RESULT",len(d),sum(totals.values()),totals[84],max(v for v in totals if v<84),sum(c for k,c in totals.items() if 72<=k<84),flush=True)
