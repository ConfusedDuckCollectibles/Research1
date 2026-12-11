import importlib.util,sys
spec=importlib.util.spec_from_file_location('class7','class7-eval.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
m.eval_count=0
def combine(cs, rows):
    return [m.sumf(m.mul(c,row[i]) for c,row in zip(cs,rows)) for i in range(6)]
def rel(rows, pivot, targets):
    work={}; lifts={}
    for j,r in enumerate(rows):
        r=r[:];a=[0,0,0];a[j]=1
        for i in range(6):
            if not r[i]:continue
            c=r[i]
            if i not in work:
                work[i]=[m.div(v,c) for v in r]
                lifts[i]=[m.div(v,c) for v in a]
                break
            r=[m.sub(v,m.mul(c,w)) for v,w in zip(r,work[i])]
            a=[m.sub(v,m.mul(c,w)) for v,w in zip(a,lifts[i])]
    if len(work)!=len(rows):return None
    out=[]
    for z in targets:
        r=z[:];a=[0]*3
        for i in sorted(work):
            c=r[i]
            if not c:continue
            r=[m.sub(v,m.mul(c,w)) for v,w in zip(r,work[i])]
            a=[m.add(v,m.mul(c,w)) for v,w in zip(a,lifts[i])]
        if any(r):out.append(None);continue
        assert combine(a,rows)==z
        out.append(a)
    return out
def encode(v):
    blob=bytearray()
    for p in range(36):
        rows=v[p*36:(p+1)*36]
        basis=[]
        for row in rows:
            rr=rel(basis+[row],None,[])
            if rr is not None:basis.append(row)
            if len(basis)==3:break
        assert len(basis)==3
        coeff=rel(basis,None,rows)
        assert len(coeff)==36 and all(r is not None and any(r) for r in coeff)
        blob.extend(c for r in basis+coeff for c in r)
    return blob
if __name__=='__main__':
    import json
    with open('class7-vectors.json') as f:data=json.load(f)
    for i,v in enumerate(data):open(f'c7-{i:02}.bin','wb').write(encode(v))
    print('all 1296 fiber evaluation matrices have rank three')
