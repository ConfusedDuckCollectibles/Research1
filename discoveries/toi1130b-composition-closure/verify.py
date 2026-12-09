from fractions import Fraction as F
from itertools import product

H2, HE, WATER, LIGHT = map(F, ("2.01588", "4.002602", "18.01528", "2.33"))
f, w, mu, low = map(F, (".72", ".20", "5.5", "4.7"))
def limit(fraction, water, mass):
    return 1 / (fraction / mass + water / WATER)

all_he = limit(f, w, HE)
rounded = limit(f-F(".005"), w-F(".005"), HE)
solar = limit(f, w, LIGHT)
he_needed = (f/H2+w/WATER-1/low)/(f*(1/H2-1/HE))
light_allowed = LIGHT*(1/mu-w/WATER)
assert rounded < F("5.45")
assert solar < low and all_he < mu
assert F(".877") < he_needed < F(".878")
assert F(".397") < light_allowed < F(".398")

# Independent count on a 1000-unit gas sample; count each species unit.
# The extra 80 units are retained in the total mass but assigning no
# particles to them is conservative for an upper bound.
def count_mass_to_moles(helium_g, hydrogen_g, water_g):
    return helium_g/HE+hydrogen_g/H2+water_g/WATER

assert 1000/count_mass_to_moles(F(720), F(0), F(200)) == all_he
assert 1000/(720/LIGHT+200/WATER) == solar
for a,b in product((715,725),(195,205)):
    assert 1000/count_mass_to_moles(F(a), F(0), F(b)) <= rounded
# Independent helium-inventory bisection at 4.7 amu.
lo, hi = F(0), F(720)
for _ in range(100):
    m = (lo+hi)/2
    if count_mass_to_moles(m, 720-m, F(200)) > 1000/low:
        lo=m
    else:
        hi=m
assert abs((lo+hi)/1440-he_needed) < F("1e-20")

for name,value in [("all helium cap",all_he),("rounded cap",rounded),
                   ("solar-like cap",solar),("helium fraction needed at 4.7",he_needed),
                   ("light mass fraction allowed at 5.5",light_allowed),
                   ("light mass fraction if 72% by number",f*LIGHT/mu),
                   ("water mass fraction if 20% by number",w*WATER/mu)]:
    print(f"{name}: {float(value):.8f}")
