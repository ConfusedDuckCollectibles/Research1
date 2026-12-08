import numpy as np
from scipy.integrate import cumulative_trapezoid
MPC_CM=3.08567758149e24

def load_all(file):
    rows=[]
    with open(file) as f:
        for line in f:
            w=line.split('\t')
            if len(w)>9 and w[0].strip().isdigit():
                rows.append([float(x) for x in w[4:9]]+[int(w[9])])
    a=np.array(rows)
    assert a.shape==(2421,6)
    return a

def load_catalog(file):
    a=load_all(file)
    a=a[a[:,0]<=1.965]
    assert len(a)==1892
    return a

def dist(z,H0,om):
    x=np.linspace(0,max(z)+.01,80000)
    m=cumulative_trapezoid(1/(H0*np.sqrt(om*(1+x)**3+1-om)),x,initial=0)
    return (1+z)*299792.458*np.interp(z,x,m)*MPC_CM

def residual(a,p,d):
    z,u,du,f,df,group=a.T
    g,b,al,_=p
    L=np.log10(4*np.pi)+2*np.log10(d)
    return f-g*u-b-al*np.log10(1+z)-(g-1)*L

def fit_at(a,d,p):
    z,u,du,f,df,group=a.T
    g,b,alpha,s=p
    w=1/(df*df+(g*du)**2+s*s)
    r=residual(a,p,d)
    best=b+np.average(r,weights=w)
    improvement=(b-best)**2*w.sum()
    return [best,np.average(r,weights=w),np.sqrt(np.average(r*r,weights=w)),improvement]
def run(a):
    ref=[
       ('standard, uncorrelated',(.647,6.83,0.,.235)),
       ('standard, correlated',(.637,7.15,0.,.235)),
       ('alpha-evo, uncorrelated',(.592,8.36,.472,.233)),
       ('alpha-evo, correlated',(.585,7.98,.443,.232)),
       ('alpha-evo, independently modelled logistic table',(.593,8.33,.478,.231)),
    ]
    for H0,om in [(67.4,.315),(70,.30),(73,.30),(70,.25),(70,.40)]:
        d=dist(a[:,0],H0,om)
        print(f"Anchor {H0} {om}")
        for n,p in ref:
            val=fit_at(a,d,p)
            print(n,*(f'{v:.5f}' for v in val))
        # Synthetic coherent distance uncertainty: full common zero-point
        # covariance equivalent to a fully correlated 5/10/20% log-distance uncertainty.
        i,j=ref[2][1],ref[3][1]
        ri=residual(a,i,d); rj=residual(a,j,d)
        delta=np.log10(10**(rj/(2*(j[0]-1)))/10**(ri/(2*(i[0]-1))))
        print('flux offset DEX', np.quantile(ri-rj,[0,.5,1]),'distance factor',10**np.quantile(delta,[0,.5,1]))
        b,off,rr,_=fit_at(a,d,j)
        w=1/(a[:,4]**2+(j[0]*a[:,2])**2+j[3]**2)
        for common in (.05,.1,.2):
            mag=abs(2*(j[0]-1))*np.log10(1+common)
            print('coherent calibration',common,'intercept chi-square penalty',off**2/(1/w.sum()+mag**2))

if __name__=='__main__':
 import sys
 run(load_catalog(sys.argv[1]))
