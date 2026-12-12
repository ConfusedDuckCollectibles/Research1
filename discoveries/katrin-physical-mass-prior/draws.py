"""Read the mass column from the two pinned public files as numeric bytes.

The pickle is never deserialized. Only indexes, SHA-256 and public labels
specific to these two archives are used; pickle opcodes are never executed.
"""
from hashlib import sha256
from math import exp, fsum
import pickletools
from pathlib import Path
from struct import unpack_from
import sys

HASHES = {
    "ac3f9f88685b8e8ae54ef50cda804432dd47eef157bbd092af9c0889d79ec378": (2, 146),
    "8779034c7774cc80da620ec444b12f3d0fec753ee6e45f2561061d60562fb5df": (3, 143),
}

def read(path):
    raw = Path(path).read_bytes()
    model, ncols = HASHES[sha256(raw).hexdigest()]
    ops = list(pickletools.genops(raw))
    labels = [a for o,a,_ in ops if o.name == 'SHORT_BINUNICODE']
    start = labels.index('chain__')
    assert labels[start+1:start+3] == ['iter__', 'draw__']
    assert labels[start+10:start+12] == ['m_nu', 'E0_offset']
    buffers = [a for o,a,_ in ops if o.name == 'BYTEARRAY8']
    n = 12000
    assert len(buffers[0]) == 8*n*ncols
    assert all(len(b) < len(buffers[0]) for b in buffers[1:])
    def column(k):
        return unpack_from(f'<{n}d', buffers[0], 8*n*k)
    values, chain = column(10), column(0)
    assert all(0 < x < 1. for x in values)
    assert sorted(set(chain)) == [1.,2.,3.,4.] and all(chain.count(i)==3000 for i in set(chain))
    return model, values, chain

def stats(values, kind):
    f = {'flat': lambda x:1., 'half-normal': lambda x:exp(-x*x/2.), 'flat-m2': lambda x:2*x}[kind]
    pairs = sorted((x,f(x)) for x in values)
    total = fsum(w for _,w in pairs)
    running=0.
    for q,w in pairs:
        running+=w
        if running>=0.9*total: break
    return (q, fsum(w for x,w in pairs if x<.1)/total,
            fsum(w for x,w in pairs if x>.45)/total, total**2/fsum(w*w for _,w in pairs))

if __name__ == '__main__':
    for path in sys.argv[1:]:
        m, x, c = read(path)
        for prior in ('flat','half-normal','flat-m2'):
            q,small,large,ess=stats(x,prior)
            by_chain=[stats([z for z,i in zip(x,c) if i==j],prior)[0] for j in sorted(set(c))]
            print(f'Model {m} {prior}: Q90={q:.6f}, P(m<0.1)={small:.6f}, P(m>0.45)={large:.6f}, '
                  f'weight-only ESS={ess:.0f}, chain Q90 range={min(by_chain):.6f}–{max(by_chain):.6f}')
