import importlib.util,json
from collections import Counter
from itertools import product
spec=importlib.util.spec_from_file_location('c6','class6-endomorphism.py')
g=importlib.util.module_from_spec(spec);spec.loader.exec_module(g)
m=g.m
add,neg,mul,sub,div,sq=m.add,m.neg,m.mul,m.sub,m.div,m.sq
E,EE=m.E,m.EE
def image(P,Q):
    return (m.plus(m.scale(3,P),m.plus(Q,m.nu(g.s(Q)))),m.plus(m.scale(3,Q),m.plus(P,g.s(P))))
im={image(P,Q) for P,Q in EE}
assert len(im)==36
reps=[];seen=set()
for PQ in EE:
    if PQ not in seen:
        reps.append(PQ);seen.update(m.pa(PQ,h) for h in im)
assert len(reps)==36 and seen==set(EE)
def qeval(Q,b):
    if b is None:
        return [0,0,0,0,0,1] if Q is None else [x[0] for x in m.J[Q]]+[mul(sq(Q[0]),Q[0])]
    xb,yb=b
    if Q is None:return [0,0,0,0,4,0]
    x,y=Q
    if Q==b:
        return [0,0,0,0,0,mul(2,yb) if yb else mul(3,sq(xb))]
    gq=div(mul(3,sq(x)),mul(2,y)) if x==xb else div(add(y,yb),sub(x,xb))
    return [x[0] for x in m.J[Q]]+[gq]
def jmul(a,b):
    return [m.sumf(mul(a[i],b[k-i]) for i in range(k+1)) for k in range(4)]
def qjets(Q,b):
    if b is None:
        if Q is None:
            return [[0,0,0,0],[0,0,0,0],[0,0,0,4],[0,0,1,0],[0,4,0,0],[1,0,0,0]]
        J=m.J[Q]
        return J+[jmul(J[1],J[3])]
    if Q is None:return m.J[Q]+[[0,0,0,0]]
    xb,yb=b;x,y=Q;J=m.J[Q]
    if Q==b:
        if yb:q=[add(y,yb),*J[2][1:]]
        else:q=[mul(3,sq(xb)),0,mul(mul(3,xb),J[1][2]),0]
        return [[0,*u[:3]] for u in J]+[q]
    if x==xb:
        assert y==neg(yb) and y
        y1,y2,y3=J[2][1:]
        y4=div(neg(add(mul(2,mul(y1,y3)),sq(y2))),mul(2,y))
        return J+[[y1,y2,y3,y4]]
    v=[sub(x,xb),*J[1][1:]]
    u=[add(y,yb),*J[2][1:]]
    q=[]
    for k in range(4):
        q.append(div(sub(u[k],m.sumf(mul(v[i],q[k-i]) for i in range(1,k+1))),v[0]))
    return J+[q]
def row(P,Q,ax,b,order=0,qorder=0):
    P=m.plus(P,m.nu(ax))
    if qorder:
        return [mul(x[order],y[qorder]) for x,y in product(m.J[P],qjets(Q,b))]
    return [mul(x[order],y) for x,y in product(m.J[P],qeval(Q,b))]
def compile_rep(a,b,derivs=False):
    ax=m.scale(5,a)
    constraint=[row(P,Q,ax,b) for Q in E for P in (Q,m.nu(g.s(Q)))]
    basis=m.kernel(constraint)
    assert len(basis)==6
    out=[]
    for P,Q in EE:
        order=(P==Q)+(P==m.nu(g.s(Q)))
        ev=row(P,Q,ax,b,order)
        val=[m.dot(ev,v) for v in basis]
        assert any(val)
        if derivs:
            assert qeval(Q,b)==[r[0] for r in qjets(Q,b)]
            other=[m.dot(row(P,Q,ax,b,0,order),v) for v in basis]
            j=next(i for i in range(6) if val[i])
            assert other[j]
            assert [mul(t,div(other[j],val[j])) for t in val]==other
            dx=[m.dot(row(P,Q,ax,b,order+1,0),v) for v in basis]
            dy=[m.dot(row(P,Q,ax,b,0,order+1),v) for v in basis]
            out.extend(val+dx+dy)
        else:out.append(val)
    return out
def check_reference():
    # Expand (xP-xQ)((xQ-r)*xP-(xQ*(xQ-r)+B)/d²).
    # Terms indexed by powers using basis (1,x,y,x²,xy,x³).
    idx=[0,1,3,5]; V=[0]*30
    R=g.r;B=mul(3,sq(R));id2=div(1,sq(g.d))
    for i,j,c in [(2,1,1),(2,0,neg(R)),(1,2,neg(add(1,id2))),
                  (1,1,mul(R,add(1,id2))),(1,0,neg(mul(B,id2))),
                  (0,3,id2),(0,2,neg(mul(R,id2))),(0,1,mul(B,id2))]:
        V[idx[i]*6+idx[j]]=c
    n=0
    for P,Q in EE:
        result=not m.dot(row(P,Q,None,None,(P==Q)+(P==m.nu(g.s(Q)))),V)
        expected=P is None or P==m.nu(Q) or P==g.s(Q)
        assert result==expected,(P,Q,result,expected)
        n+=result
    return n
if __name__=='__main__':
    print('class6 reference zero count',check_reference())
    out=[compile_rep(*ab) for ab in reps]
    with open('class6-vectors.json','w') as f:json.dump(out,f,separators=(',',':'))
    specb=importlib.util.spec_from_file_location('cb','class7-bundle.py')
    cb=importlib.util.module_from_spec(specb);specb.loader.exec_module(cb)
    for i,v in enumerate(out):open(f'd6-{i:02}.bin','wb').write(cb.encode(v))
    print('class6: 36 twist orbits, dimension 6, and rank 3 on every vertical fiber')
