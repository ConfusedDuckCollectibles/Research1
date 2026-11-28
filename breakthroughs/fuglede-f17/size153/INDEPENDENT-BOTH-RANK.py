#!/usr/bin/env python3
"""Source-independent graph6 decoder and F17 incremental column-span check."""
import collections, hashlib, itertools, json, subprocess, sys
BIN = sys.argv[1] if len(sys.argv) > 1 else "/tmp/nauty2_9_3/genbg"
def decode(line, r):
    assert line[0] == 63 + 2*r and len(line) == 1 + (r*(2*r-1)+5)//6
    g = [0]*(2*r)
    at = 0
    for v in range(1,2*r):
        for u in range(v):
            bit = (line[1+(at//6)]-63) >> (5-(at%6)) & 1
            at += 1
            if bit:
                assert u < r <= v, "color partition"
                g[u] |= 1<<v
                g[v] |= 1<<u
    assert set(x.bit_count() for x in g) == {3}
    assert all((x&y).bit_count() <= 1 for part in (g[:r],g[r:]) for x,y in itertools.combinations(part,2))
    seen, old = 1, 0
    while seen != old:
        old = seen
        for i, b in enumerate(g):
            if (old>>i) & 1:
                seen |= b
    assert seen == (1<<(2*r))-1
    return g[r:]

def deficiency(cols, r):
    echelon = {}
    for bits in cols:
        w = [(bits>>i)&1 for i in range(r)]
        for j in range(r):
            c = w[j] % 17
            if not c:
                continue
            if j in echelon:
                v = echelon[j]
                for k in range(j,r):
                    w[k] = (w[k] - c*v[k]) % 17
            else:
                f = pow(c,-1,17)
                echelon[j] = [f*x%17 for x in w]
                break
    return r-len(echelon)

expected = [
 (1,{0:1}), (1,{0:1}), (3,{0:1,1:1,2:1}), (10,{0:8,1:2}),
 (31,{0:22,1:8,2:1}), (229,{0:135,1:84,2:10}), (2036,{0:1662,1:362,2:12}),
]
for r,(size,H) in enumerate(expected,7):
    output=subprocess.run([BIN,'-c','-Z1','-d3','-D3',str(r),str(r)],capture_output=True,check=True).stdout
    records=output.splitlines()
    assert len(set(records)) == len(records) == size
    h=collections.Counter(deficiency(decode(line,r),r) for line in records)
    assert dict(h) == H
    print(json.dumps({"r":r,"count":len(records),"nullity":h,"sha256":hashlib.sha256(output).hexdigest()},sort_keys=True))
