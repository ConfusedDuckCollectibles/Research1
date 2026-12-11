"""Exploratory grouped incidence-rate interactions, not the original survival model."""
from audit import data,calc
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import expit
from scipy.stats import chi2, fisher_exact

def group(y,e):
    return np.array(y),np.array(e)
def lnlike(d,n,off,b):
    x=off+b
    return float(np.sum(d*x-n*np.logaddexp(0,x)))
def fit(d,n,o):
    sol=minimize_scalar(lambda b:-lnlike(d,n,o,b),bounds=(-10,10),method='bounded')
    return -sol.fun, sol.x
Y=np.array([a[-1] for a in calc]); E=np.array([(np.array(n[1:])+np.array(n[:-1]))/2 for n,c in data])
for label,first,second in [('Sex',2,3),('Tumor location',0,1)]:
    groups=[first,second]
    A=np.array([Y[2*j] for j in groups]);B=np.array([Y[2*j+1] for j in groups])
    points=A+B;Off=np.log(np.array([E[2*j]/E[2*j+1] for j in groups]))
    l0=fit(A,points,Off)[0]
    l1=sum(fit(A[j],points[j],Off[j])[0] for j in (0,1))
    pconst=chi2.sf(2*(l1-l0),1)
    # Allow the common response and then each group's response to vary by year.
    ly0=sum(fit(A[:,j],points[:,j],Off[:,j])[0] for j in range(13))
    ly1=sum(fit(A[i,j],points[i,j],Off[i,j])[0] for j in range(13) for i in range(2))
    pyear=chi2.sf(2*(ly1-ly0),13)
    print(label, 'constant 1df p',pconst,'year-specific 13df p',pyear,'Fisher case-table diagnostic p',fisher_exact(np.c_[A.sum(1),B.sum(1)]).pvalue)
