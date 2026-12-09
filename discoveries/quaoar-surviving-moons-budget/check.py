"""Quaoar prograde coplanar orbital angular-momentum bounds (SI units)."""
from math import cos, pi, sqrt

G = 6.67430e-11
M = 4*pi/3 * 547_200**3 * 1750  # same nominal oblate model as section 5.1
R = 549_000                     # J2 reference radius
A_WEYWOT = 13_329_000
M_WEYWOT = 1.485e18
SIGMA_WEYWOT = .360e18
L_REQUIRED = 3.61e27             # lowest of differentiated fossil models
J_LIMIT = .042                   # entire robust J2 allowance (body set to zero)
P_MIN = 7.508 * 3600

def initial_corotation():
    return (G*M*(P_MIN / (2*pi))**2)**(1/3)

def inner_budget(j_allowance, r_min):
    return 2*M*R**2 * sqrt(G*M) * j_allowance * (27/256) / r_min**1.5

def weywot_budget(moon_mass, r_min=0):
    return moon_mass * sqrt(G*M) * (sqrt(A_WEYWOT)-sqrt(r_min))

def zonal_ratio(a, e, r_min):
    # Final h minus minimum initial h divided by the a-dependent part of J2.
    return (sqrt(a*(1-e*e))-sqrt(r_min))/(a*a*(1+1.5*e*e))

def main():
    # Independent orbit-average quadrature of r^2 using eccentric anomaly
    # and mean-anomaly measure dM=(1-e cos E)dE.
    for e in [0, .1, .3, .6, .9]:
        n = 4000
        avg = sum((1-e*cos(2*pi*(j+.5)/n))**3 for j in range(n))/n
        assert abs(avg-(1+1.5*e*e)) < 3e-14
    grid = max((zonal_ratio(1+i/10000,e,1),1+i/10000,e)
               for i in range(1,40001) for e in [0,.02,.1,.3,.6,.9])
    assert abs(grid[0]-27/256) < 1e-9 and abs(grid[1]-16/9)<1e-4 and grid[2]==0

    hi = M_WEYWOT + 2*SIGMA_WEYWOT
    rco = initial_corotation()
    print(f'M={M:.8e} kg, minimum nominal initial corotation={rco/1e3:.3f} km')
    print('start restriction for *inner* moons | inner bound | sum with nominal Weywot | sum with high Weywot')
    print('(Weywot is allowed zero initial orbital angular momentum in every row; budgets in 1e27 SI)')
    for tag,r_min in [('equatorial surface',566100),('1000 km',1e6),('corotation',rco)]:
        inner=inner_budget(J_LIMIT,r_min)
        print(f'{tag:20s} {inner/1e27:.4f} {(inner+weywot_budget(M_WEYWOT))/1e27:.4f} {(inner+weywot_budget(hi))/1e27:.4f}')
    assert inner_budget(J_LIMIT,1e6)+weywot_budget(hi) < L_REQUIRED
    gap = L_REQUIRED-weywot_budget(hi)
    r_star = (inner_budget(J_LIMIT,1)/gap)**(2/3)
    print(f'crossover minimum initial pericenter (high Weywot, J2<=0.042): {r_star/1e3:.3f} km')
    m_feature = 2e-5*M
    l_feature = m_feature*sqrt(G*M*5_676_500)
    print(f'putative feature at quoted mass: even with zero initial L, {l_feature/1e27:.5f} / 3.61')
    print(f'required lower-bound transfer: {L_REQUIRED/1e27:.2f}')
    print(f'high Weywot and corotation, Weywot also starts at corotation: {(inner_budget(J_LIMIT,rco)+weywot_budget(hi,rco))/1e27:.4f}')

if __name__ == '__main__':
    main()
