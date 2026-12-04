"""Direct integer arithmetic checks of lower bounds at one valid RR=1.35 null."""
from fractions import Fraction
from math import comb
import numpy as np

def witness(n,m,xobs,yobs):
    X,Y=np.meshgrid(np.arange(n+1),np.arange(m+1),indexing='ij')
    # At RR=27/20, score uses the restricted joint binomial MLE.
    N=n+m; R=np.longdouble(27)/20
    s=X+Y; B=R*Y+X+R*n+m
    p=2*s/(B+np.sqrt(B*B-4*R*N*s))
    k=R*p*(1-R*p)/n+R*R*p*(1-p)/m
    z=np.divide(X.astype(np.longdouble)/n-R*Y/m,np.sqrt(k),out=np.zeros_like(k),where=k>0)
    cut=z[xobs,yobs]
    # Strictly lower tables alone already suffice, so no tie convention is needed.
    allowed=z<cut-1e-10
    # p_control=1/90, p_treatment=3/200, exactly.
    px=[comb(n,i)*3**i*197**(n-i) for i in range(n+1)]
    py=[comb(m,j)*89**(m-j) for j in range(m+1)]
    num=sum(px[i]*py[j] for i,j in zip(*np.nonzero(allowed)))
    prob=Fraction(num, 200**n*90**m)
    assert prob>Fraction(1,40)
    return float(prob)

if __name__=='__main__':
    for n,m,x,y in [(174,180,13,19),(180,180,13,19)]:
        print((n,m,x,y),witness(n,m,x,y))
