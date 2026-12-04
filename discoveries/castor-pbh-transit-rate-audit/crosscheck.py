"""Independent high-precision checks. Run with Python 3 and mpmath."""
import mpmath as mp
mp.mp.dps = 38
def d(x):
    return mp.mpf(str(x))
mx=d(.43478346882)
global_bound=d(7.09)
for k in [mx/256,mx/8,mx/2,mx]:
    a=mp.j*k
    for y in map(d,[0.01,0.15,1,3,4,13,40,120]):
        z=mp.j*k*y*y
        main=mp.exp(mp.j*mp.pi*a)*mp.hyperu(a,1,z)/mp.gamma(1-a)
        sec=mp.exp(-mp.j*mp.pi*(1-a)+z)*mp.hyperu(1-a,1,-z)/mp.gamma(a)
        exact=mp.hyp1f1(a,1,z)
        assert abs((main+sec)/exact-1)<d(1e-28)
        c=(1+k)/abs(mp.gamma(1-a))
        pref=mp.sqrt(2*mp.pi*k/(-mp.expm1(-2*mp.pi*k)))
        assert abs(pref*exact)**2<global_bound
        assert abs(pref*exact) <= 1+c/(y*y)
M=d(3.5e-12); D=d(1000); v0=d(240); km_pc=d('3.085677581491367e13')
cross_len=mp.sqrt(d('5.90667876')*M*D*km_pc)
xstar=1/(1+(13/(d(0.25)*cross_len))**2)
def rho(r):
    return d('6.2e10')/(4*mp.pi*3860**3)*mp.exp(-(r/3860)**d(.91))
def velocity_cut(v):
    # Integral from zero to v of the normalized transit-weighted speed law.
    return mp.erf(v)-(2/mp.sqrt(mp.pi))*v*mp.exp(-v*v)
pref=mp.sqrt(mp.pi)*v0*d('31557600')/km_pc*(D/M)*(cross_len/km_pc)
def accum_interval(a,b,u):
    return mp.quad(lambda x: rho(8330-D*x)*mp.sqrt(x*(1-x))*u,[a,b])
rate=pref*(accum_interval(0,xstar,4)+accum_interval(xstar,1,13))
assert d(.06480)<rate<d(.06482)
# Conservative duration check under Eq. 11: use the central chord 2*u*R_E
# for every qualifying impact, which can only overcount transits after 10 s.
def durterm(x,u):
    vmax=2*u*cross_len*mp.sqrt(x*(1-x))/(10*v0)
    return rho(8330-D*x)*mp.sqrt(x*(1-x))*u*velocity_cut(vmax)
dur_upper=pref*(mp.quad(lambda x:durterm(x,4),[0,xstar])+mp.quad(lambda x:durterm(x,13),[xstar,1]))
assert dur_upper<rate
print('32 high-precision evaluations verify the Tricomi connection phases and envelopes.')
print('Optimistic Galactic-centre integrated ceiling:',mp.nstr(rate,12))
print('Additional conservative 10-second duration-window ceiling:',mp.nstr(dur_upper,12))
