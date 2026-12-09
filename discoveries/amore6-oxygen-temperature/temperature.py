from math import log10

# Morishita+ v3 Table 1. Flux units of 10^-20 erg/s/cm^2;
# the paper's temperature-prior justification uses twice the auroral
# sigma, stated explicitly as two-thirds of the tabulated 3-sigma limit.
N1,N2,H,ul = 18.6,55.3,226.,3.1
sigma=ul/3

def nks(q):
    # Nicholls, Kewley & Sutherland (2020) low-density fit for
    # log10 T using x=log10 I4363/(I4959+I5007).
    x=log10(q)
    return 10**((7.2939*x+3.5363)/(-.0074*x**3-.1221*x*x+1.6298*x+1))
def iz_ratio(T,ne=100):
    # Izotov+ (2006), equations 1, 2.
    t=T/1.e4
    x=1.e-4*ne/t**.5
    C=(8.44-1.09*t+.5*t*t-.08*t**3)*(1+.0004*x)/(1+.044*x)
    return 10**(-1.432/t)/C
def bisection(f,tgt,a,b):
    assert f(a)<tgt<f(b)
    for _ in range(70):
        m=(a+b)/2
        if f(m)<tgt:a=m
        else:b=m
    return (a+b)/2
def o3(T, r=(N1+N2)/H):
    t=T/1.e4
    return log10(r)+6.200+1.251/t-.55*log10(t)-.014*t
def flux_nks(T):
    return bisection(nks,T,.001,.07)*(N1+N2)

for s in (1,2,3):
    f=s*sigma;q=f/(N1+N2)
    T1=nks(q); T2=bisection(iz_ratio,q,8000,45000)
    print(f'{s} sigma: F={f:.3f}, R={q:.6f}, NKS={T1:.0f} K, Izotov={T2:.0f} K')
for T in (10000,12000,15000,20000,25000,30000,32500):
    f1=flux_nks(T);f2=(N1+N2)*iz_ratio(T)
    print(f'{T:5} K: auroral F={f1:.3f}/{f2:.3f}, significance={f1/sigma:.2f}/{f2/sigma:.2f}, 12+log(O++/H+)={o3(T):.3f}, O/H % solar if +0.075 ICF={100*10**(o3(T)+.075-8.69):.3f}')
for neb in (73.9,73.9*(1-.18),73.9*(1+.18),55.3):
    print('denominator sensitivity',neb,nks(2*sigma/neb),bisection(iz_ratio,2*sigma/neb,8000,45000))
print('NKS implied nebular flux needed for 2sigma to correspond to 32500 K:',2*sigma/(flux_nks(32500)/(N1+N2)))

# Independent arithmetic check by interpolating the published atomic
# grid, Table 9 of Nicholls+ (2020), at n_e=100, *not* the fit above.
# Table 9 gives 4363/5007, so this time use the measured 5008 alone.
def lerp(x,a,b,u,v): return u+(x-a)*(v-u)/(b-a)
tab_two = lerp(2*sigma/N2, .03313, .03849, 20000., 22000.)
tab_three = lerp(3*sigma/N2, .05300, .05729, 28000., 30000.)
tab_f32 = N2*lerp(32500.,32000.,34000.,.06132,.06510)
print(f'Table 9 independent: 2sigma {tab_two:.0f} K, 3sigma {tab_three:.0f} K, 32500 K flux {tab_f32:.3f}')
assert 21000<tab_two<22000 and tab_f32>ul
