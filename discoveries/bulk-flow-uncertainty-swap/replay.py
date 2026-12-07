"""Replay the literature-only Gaussian process in 2612.07462v1, Appendix A."""
import numpy as np

ROWS = [
    (33,340,130), (35,376,184), (40,292,128), (40,288,128),
    (49,408,108), (50,407,141), (50,292,130), (58,290,112),
    (70,243,116), (100,416,78), (100,257,44), (139,381,90),
    (150,387,70), (150,282,64), (173,428,165), (200,419,63),
]
DEPTHS = np.arange(20., 201., 20.)
# These include CF4 subsamples and CF3, not independent catalogues.
FAMILY = [1,4,11,12,13,14,15]

def gp(x=DEPTHS, corrected=False, rho=0., prior_mean=370.):
    r,y,s = np.array(ROWS,float).T
    if corrected: s[[4,14]]=s[[14,4]]
    k=lambda a,b: 200**2*np.exp(-.5*((a[:,None]-b[None,:])/20.)**2)
    noise=np.diag(s*s)
    for i in FAMILY:
        for j in FAMILY:
            if i != j: noise[i,j]=rho*s[i]*s[j]
    M=k(r,r)+noise
    q=k(x,r)
    gain=np.linalg.solve(M,q.T).T
    return prior_mean+gain@(y-prior_mean), k(x,x)-gain@q.T, gain

if __name__=="__main__":
    m0,c0,w0=gp()
    m1,c1,w1=gp(corrected=True)
    print('depth  printed mean   SD    corrected mean   SD   delta mean')
    for x,a,b,c,d in zip(DEPTHS,m0,np.diag(c0)**.5,m1,np.diag(c1)**.5):
        print(f'{x:5.0f}  {a:10.3f} {b:7.3f}    {c:10.3f} {d:7.3f} {c-a:+8.3f}')
    print('at 180 corrected/printed variance',c1[-2,-2]/c0[-2,-2])
    print('posterior response to prior mean at 20, 180, and 300',
          1-gp(np.array([20.,180.,300.]))[2].sum(axis=1))
    print('corrected 200 minus 140 km/s (SD of contrast)')
    for rho in (0.,.3,.6,.9):
        m,c,w=gp(corrected=True,rho=rho)
        v=np.zeros(len(DEPTHS));v[6]=-1;v[9]=1
        print(f'rho={rho:.1f}: {v@m:+.3f} ({(v@c@v)**.5:.3f})')
    assert c1[-2,-2] < c0[-2,-2]
