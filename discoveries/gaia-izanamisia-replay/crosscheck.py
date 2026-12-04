"""Check the fit with a separate all-parameter optimization (no nuisance profiling)."""
import numpy as np
from scipy.optimize import least_squares
from audit import year,w,ew,gyear,g,eg,scan,pa,pg,A

def residual(x):
    te,u0,t0,eastangle,px,theta,g0,ae,an,mue,mun,parallax=x
    ve,vn=np.cos(eastangle),np.sin(eastangle)
    ra1=(year-t0)*365.25/te*ve-u0*vn-px*pa[:,0]
    de1=(year-t0)*365.25/te*vn+u0*ve-px*pa[:,1]
    ra2=(gyear-t0)*365.25/te*ve-u0*vn-px*pg[:,0]
    de2=(gyear-t0)*365.25/te*vn+u0*ve-px*pg[:,1]
    uf=ra1**2+de1**2
    uu=ra2**2+de2**2
    ast = (ae+mue*(year-2017.5)+parallax*pa[:,0]+theta*ra1/(2+uf))*scan[:,0]
    ast+= (an+mun*(year-2017.5)+parallax*pa[:,1]+theta*de1/(2+uf))*scan[:,1]
    photo = g0-2.5*np.log10((uu+2)/np.sqrt(uu*(uu+4)))
    return np.r_[(ast-w)/ew,(photo-g)/eg]

modes={}
for sign in (+1,-1):
    uclip=[0.005,2.] if sign==1 else [-2.,-.005]
    trials=[]
    for phi in np.linspace(-2.5,2.5,9):
        x=[100,sign*.65,2016.65,phi,.11,4.,18.5,0.,0.,-2.,-8.,.2]
        r=least_squares(residual,x,bounds=([25,uclip[0],2015.8,-10,.000001,0,17,-10,-10,-15,-15,-2],
                                          [350,uclip[1],2017.5,10,.8,30,20,10,10,15,15,2]),max_nfev=250)
        trials.append(r)
    out=min(trials,key=lambda r:r.cost)
    modes[sign]=[float(2*out.cost),float(out.x[5]/(8.144*out.x[4]))]
    print(sign, modes[sign])
assert np.allclose(modes[1],[198.57,5.411],atol=.05)
assert np.allclose(modes[-1],[296.03,2.398],atol=.05)
