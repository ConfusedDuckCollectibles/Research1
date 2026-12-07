"""Recover the input and output of the published GP from two vector PDFs."""
import hashlib
import pathlib
import tarfile
import urllib.request
import fitz
import numpy as np
from scipy.optimize import least_squares
from replay import ROWS

SOURCE="https://arxiv.org/src/2612.07462v1"
FIGS={
 'figures/app_lit_bf.pdf':'96f6a26b45bf5829a4a5cb3c78bd2207e6f48f0afa6dd689ff9d3bd35845a608',
 'figures/sel_bf_all.pdf':'fe33ef1864c2739644747814b15bfe2fc903ed787e2a98afcb879e74e28e2171',
}

def extract(archive):
    with tarfile.open(archive) as z:
        for f,h in FIGS.items():
            b=z.extractfile(f).read()
            assert hashlib.sha256(b).hexdigest()==h
            yield fitz.open(stream=b,filetype='pdf')

def read(y0,scale,x0,xscale,g):
    r=g['rect']
    return ((r.x0-x0)/xscale,(y0-(r.y0+r.y1)/2)/scale,(r.y1-r.y0)/(2*scale))

def replay(archive):
    doc6,doc1=extract(archive)
    lines=doc6[0].get_drawings()
    # Figure 6 lower-left y tick is 0 at 232.75688 PDF points;
    # y increments of 100 km/s take 27.72 points, x increments
    # of 50 Mpc/h take 69.75 points from its left edge.
    p=lambda g:read(232.75688171,.2772,47.27812576,1.395,g)
    obs=np.array([p(g) for g in lines[2:11]])
    obs[:,0]=np.rint(obs[:,0])
    assert np.array_equal(obs[:,0],np.arange(40,201,20))
    assert all(g['type']=='s' and g['color'][1]>.5 and g['rect'].width<1e-4 for g in lines[2:11])
    raw=np.array(sorted((p(g) for g in lines[158:174]),key=lambda a:(round(a[0]),-a[1])))
    assert all(g['type']=='s' and g['color']==(0.,0.,0.) and g['rect'].width<1e-4 for g in lines[158:174])
    assert np.max(abs(raw-np.array(ROWS)))<.5  # Table 1 rounds these.
    # The same nine error bars, in the center panel of Figure 1.
    q=lambda g:read(222.62400818,.3168,289.07812576,.93,g)
    fig1=np.array([q(g) for g in doc1[0].get_drawings()[2185:2194]])
    assert np.max(abs(fig1-obs))<.001
    x=obs[:,0]
    def calc(params,correct=False,chol=False):
        amp,mu,ell=params
        r,y,s=raw.T.copy()
        if correct: s[[4,14]]=s[[14,4]]
        K=lambda a,b:amp**2*np.exp(-.5*((a[:,None]-b[None,:])/ell)**2)
        q=K(x,r); G=K(r,r)+np.diag(s*s)
        if chol:
            L=np.linalg.cholesky(G)
            T=np.linalg.solve(L,q.T)
            m=mu+T.T@np.linalg.solve(L,y-mu)
            cov=K(x,x)-T.T@T
        else:
            gain=np.linalg.solve(G,q.T).T
            m=mu+gain@(y-mu)
            cov=K(x,x)-gain@q.T
        return m,cov
    def chart(p,correct=False):
        m,c=calc(p,correct)
        return np.column_stack([m,np.diag(c)**.5])
    fit=least_squares(lambda p:(chart(p)-obs[:,1:]).ravel(),[204,371,20])
    print('Raw mean and largest SD from Figure 6:',raw[:,1].mean(),raw[:,2].max())
    print('Recovered amplitude, mean, length:',fit.x)
    # Test that the published output used the swapped Whitford uncertainties,
    # not just that the two rows were transcribed incorrectly.
    assert np.max(abs(fit.fun))<.001
    assert np.max(abs(chart(fit.x,True)-obs[:,1:]))>20.
    print('Figure1/Figure6 match max absolute difference:',np.max(abs(fig1-obs)))
    print('Figure6 GP replay max absolute residual:',np.max(abs(fit.fun)))
    for flag in (False,True):
        a,b=calc(fit.x,flag); c,d=calc(fit.x,flag,True)
        assert np.allclose(a,c,rtol=0,atol=1e-9) and np.allclose(b,d,rtol=0,atol=1e-9)
    fixed=chart(fit.x,True)
    print('Depth | plotted mean and SD | fixed mean and SD')
    print(np.round(np.column_stack([obs,fixed]),4))
    v=np.zeros(9);v[-1]=1;v[5]=-1  # 200 minus 140
    for flag in (False,True):
        m,c=calc(fit.x,flag)
        print('Corrected?',flag,'200 minus 140',v@m,'contrast SD',(v@c@v)**.5)

if __name__=='__main__':
    import sys
    p=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else '2612.07462v1.tar.gz')
    if not p.exists(): p.write_bytes(urllib.request.urlopen(SOURCE,timeout=30).read())
    replay(p)
