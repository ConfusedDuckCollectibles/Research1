"""Fixed-profile LRG aperture and shape replay; not the original posterior."""
import hashlib
from pathlib import Path
import numpy as np
import fitz
import sys

PANELS = {'S19': (567, 568, 668, (571, 572)), 'S25': (1588, 1592, 1687, (1595, 1596))}
HASH = '78f41ccad2636c0b36621c7ce35b46db7f48c5f1bd84602d9be74d3aa48fc271'
MD5 = '276100fedf19ef83ce56c376e7aa8692'

def vectors(pdf, y):
    assert hashlib.sha256(Path(pdf).read_bytes()).hexdigest() == HASH
    with fitz.open(pdf) as doc:
        paths = {e['seqno']: e for e in doc[9].get_drawings()}
    for name, (i, line, mark, frames) in PANELS.items():
        path = paths[i]['items']
        assert len(path) == 8 and all(t[0]=='l' for t in path)
        xy=np.array([t[1] for t in path]+[path[-1][2]])
        rect = [paths[q]['rect'] for q in range(mark,mark+18,2)]
        d = np.array([((r.x0+r.x1)/2, (r.y0+r.y1)/2) for r in rect])
        assert np.max(np.abs(xy[:,0]-d[:,0])) < .001
        scale = abs(paths[frames[1]]['rect'].y0-paths[frames[0]]['rect'].y0)/4
        yzero = paths[line]['rect'].y0 + scale
        yield name, y*(yzero-xy[:,1])/(yzero-d[:,1])

def fitting(x, y, c, sel):
    v = x[sel]; z = y[sel]
    S = c[np.ix_(sel,sel)]
    w = np.linalg.solve(S,v); w /= w@v
    a = w@z
    L = np.linalg.cholesky(S)
    A = np.linalg.solve(L,v); B = np.linalg.solve(L,z)
    assert abs(a - A@B/(A@A)) < 5e-10
    chi = np.linalg.norm(B-a*A)**2
    return a, chi, w

def analyze(name,x,y,r,c):
    print(name, 'data/model ratios',y/x)
    vals={}
    for n,sel in [('first3',range(3)), ('first5',range(5)), ('first5-without-inner',range(1,5)),
                  ('last5',range(4,9)), ('all9-without-inner',range(1,9)), ('all9',range(9))]:
        a,chi,w=fitting(x,y,c,sel)
        vals[n]=a,chi,w
        print(n, f'A={a:.7f}',f'chi2shape={chi:.6f}')
    # Slope in measured/predicted amplitude per unit natural log aperture.
    B=np.column_stack((x,x*np.log(r/2.25)))
    l=np.linalg.cholesky(c)
    u=np.linalg.solve(l,B); z=np.linalg.solve(l,y)
    A=np.linalg.lstsq(u,z,rcond=None)[0]
    CI=np.linalg.inv(u.T@u)
    w = np.linalg.solve(c,B)
    assert np.allclose(A,np.linalg.solve(B.T@w,w.T@y),atol=1e-9,rtol=0)
    D=np.linalg.norm(z-A@u.T)**2
    assert abs(vals['all9'][1]-D-A[1]**2/CI[1,1])<1e-8
    print('tilt',A[1],CI[1,1]**.5,'delta chi2',vals['all9'][1]-D)
    w = np.r_[vals['first3'][2],0,-vals['last5'][2]]
    print('inner3-minus-outer5',w@y,(w@c@w)**.5)
    arr=[]
    for lam in (0.,1e-4,1e-3,.01,.1,1.):
        q=(1-lam)*c+lam*np.diag(np.diag(c))
        a,chi,_=fitting(x,y,q,range(9))
        arr.append(a)
        print('correlation shrinkage',lam,a,chi)
    assert .5<min(arr)<max(arr)<.75
    print()

def main(pdf,npz):
    assert hashlib.md5(Path(npz).read_bytes()).hexdigest() == MD5
    with np.load(npz,allow_pickle=False) as data:
        y,c,r = (data[k] for k in ['combined_T','combined_cov','combined_R'])
    assert np.allclose(r,np.linspace(1,6,9))
    Q=c/np.outer(np.diag(c)**.5,np.diag(c)**.5)
    print('Correlation condition:',np.linalg.cond(Q[:5,:5]),np.linalg.cond(Q))
    for n,x in vectors(pdf,y):
        analyze(n,x,y,r,c)

if __name__=='__main__':
    main(*sys.argv[1:])
