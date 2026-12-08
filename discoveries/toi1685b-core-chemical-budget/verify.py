from math import isclose

Fe, Mg, Si, O = 55.845, 24.305, 28.085, 15.999
target, x_cap = .22, .20

def cmf(f,g,ox):
    # one mole of Mg, Fe/Mg=f, Mg/Si=g; ox moles of Fe are in mantle FeO
    core = (f-ox)*Fe
    mantle = Mg+O+(Si+2*O)/g+ox*(Fe+O)
    return core/(core+mantle)

def solve(f,g):
    b = f*Fe+Mg+O+(Si+2*O)/g
    ox=(f*Fe-target*b)/(Fe+target*O)
    a,z=0.,f
    for _ in range(85):
        med=(a+z)/2
        if cmf(f,g,med)>target: a=med
        else: z=med
    assert isclose(ox,(a+z)/2,abs_tol=1e-12)
    assert isclose(cmf(f,g,ox),target,abs_tol=1e-12)
    cap=x_cap/(1-x_cap)
    f_boundary=(cap*(Fe+target*O)+target*(Mg+O+(Si+2*O)/g))/((1-target)*Fe)
    assert isclose(cmf(f_boundary,g,cap),target,abs_tol=1e-12)
    return (cmf(f,g,0),ox/f,ox/(1+ox),cmf(f,g,min(f,cap)),f_boundary)

for label,f,g in [('Gromek',.68,1.19),
                  ('Melo',.79*10**.05,1.23*10**.06),
                  ('Solar',.79,1.23)]:
    print(label, 'Fe/Mg, Mg/Si, CMF(no FeO), fraction of Fe oxidized, xFe, CMF(xFe=.20), Fe/Mg boundary:')
    print(*(f'{v:.5f}' for v in (f,g,*solve(f,g))))

m,r,re,rhoe=3.03,1.427,1.35,5.514
rho=m/r**3
catalog=m**.75/r**3
eos=(re/r)**3
quoted=5.74/6.80
assert isclose(catalog,rho/m**.25)
assert isclose(eos,rho/(m/re**3))
print('Earth-relative observed, catalog mass scaling, EOS relative, quoted density ratio:')
print(*(f'{v:.5f}' for v in (rho,catalog,eos,quoted)))
print('g/cm^3 for observed, catalog scaling, EOS relative times Earth density:')
print(*(f'{v*rhoe:.5f}' for v in (rho,catalog,eos)))
