"""Independent Gauss-Legendre density-to-window and shell baseline check."""
from compare import *
from window import zz,Y,S,Radii
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
nodes,weights=leggauss(96)
t=(nodes+1)/2
g=weights/2
rz=R(zz)
back=CubicSpline(Zr,Z)
# Compare analytic single-integral spherical and original double-integral turnover.
for i in (0,1):
    h,v,d,p=curves(i)
    nod=rz[:,None]*t[None,:]
    z=back(nod)
    contrast=d(z)/Gr(z)
    normalization=-H*ez(zz)*fz(zz)*Gr(zz)/(1+zz)
    vel=normalization*rz*(contrast@(g*t**2))
    sphere=3*normalization*rz*(contrast@(g*t**2*(1-t)))
    assert np.max(abs(vel-v(zz))) < 2.0
    def equal_time(z,s):
        coeff=lambda u:ez(u)*fz(u)*Gr(u)/(1+u)
        return v(s)*coeff(z)/coeff(s)
    def measure(z0,z1):
        r0,r1=R(z0),R(z1)
        return 3/(r1**3-r0**3)*quad(lambda s:equal_time(z1,s)*R(s)**2*C/(H*ez(s)),z0,z1,epsabs=30,limit=300)[0]
    nested=np.array([measure(0,q) for q in zz])
    # Finite interpolation of two separately drawn curves gives small integration residuals.
    assert np.max(abs(nested-sphere))<2.0
    mid_shell=[measure(float(back(r0-20/(H/100))),z1) for r0,z1 in zip(rz,zz)]
    a=np.array(mid_shell)
    print('fit',i+1,'max point reconstruction discrepancy',np.max(abs(vel-v(zz))), 'max sphere discrepancy',np.max(abs(nested-sphere)))
    print('point, shell, sphere weighted sq residual:',*[round(float(np.sum(((Y-q)/S)**2)),2) for q in (v(zz),a,sphere)])
    j=6
    print('160 source, plot uncertainty, point, shell, sphere',*(round(float(a0),2) for a0 in [Y[j],S[j],v(zz)[j],a[j],sphere[j]]))
