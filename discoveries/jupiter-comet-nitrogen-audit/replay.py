"""Exact reconstruction of the two-reservoir HCN nitrogen balance."""
from fractions import Fraction as Q
from itertools import product
import json

def F(v):return Q(str(v))
J = F("434.8")
C = F("140")
O = F("245")
dJ, dC, dO = F("56.7"), F("4"), F("29")

def heavy(R):return 1/(1+R)
def mix_fraction(O,J,C):return (heavy(O)-heavy(J))/(heavy(C)-heavy(J))
def by_direct_light_atom_count(O,J,C):
    # Set the mixture 14N count to 1.  First solve for the comet/total
    # fraction of 14N, then restore the associated 15N explicitly.
    light_c = (1/O-1/J)/(1/C-1/J)
    return light_c*(1+1/C)/(1+1/O)
def isotopic_ratio(f,J=J,C=C):return 1/(f*heavy(C)+(1-f)*heavy(J))-1

f=mix_fraction(O,J,C)
assert f==by_direct_light_atom_count(O,J,C)
corners=[]
for o,j,c in product((O-dO,O+dO),(J-dJ,J+dJ),(C-dC,C+dC)):
    assert c < o < j
    estimate=mix_fraction(o,j,c)
    assert estimate==by_direct_light_atom_count(o,j,c)
    assert isotopic_ratio(estimate,j,c)==o
    corners.append(estimate)
lo,hi=min(corners),max(corners)
assert lo==mix_fraction(O+dO,J-dJ,C-dC)
assert hi==mix_fraction(O-dO,J+dJ,C+dC)

def total_factor(n):
    implied=n*f
    prediction=[n*lo,n*hi]
    physical=[max(0,prediction[0]),min(1,prediction[1])]
    threshold=isotopic_ratio(1/n)
    return {
      "n_total": float(n),
      "central_initial_fraction_if_equal_retention": float(implied),
      "one_error_input_box_implied_fractions": list(map(float,prediction)),
      "one_error_input_box_has_physical_solution": physical[0]<=physical[1],
      "physical_initial_interval_in_box": list(map(float,physical)) if physical[0]<=physical[1] else None,
      "minimum_2017_ratio_for_physical_central_endmembers":float(threshold),
      "minimum_comet_to_jovian_survival_ratio_given_central_post_fraction": float((n-1)*f/(1-f)),
      "minimum_comet_fraction_of_new_HCN_given_equal_later_survival": float(max(0,(implied-1)/(n-1))),
      "original_jovian_pool_growth_if_n_applies_to_it": {
        "implied_initial_fraction":float(n*f/(1-f+n*f)),
        "one_error_input_box_fractions":[float(n*a/(1-a+n*a)) for a in (lo,hi)],
        "equivalent_total_growth_for_central_f":float(n/(1+(n-1)*f))
      }
    }
def witness(n,initial,remain):
    # Normalize the initial HCN nitrogen inventory to one. Only Jovian
    # nitrogen is added early. Later retentions can differ by reservoir
    # but are non-fractionating within each reservoir.
    c0=initial; j0=1-initial
    cp=c0; jp=j0+n-1; ct=f*n*remain; jt=(1-f)*n*remain
    sc=ct/cp; sj=jt/jp
    assert 0<=sc<=1 and 0<=sj<=1
    assert ct/(ct+jt)==f and (ct+jt)/(cp+jp)==remain
    assert isotopic_ratio(ct/(ct+jt))==O
    return {"n":float(n),"initial_comet_fraction":float(initial),
            "2017_total_fraction_of_early_peak":float(remain),
            "comet_retention":float(sc),"jovian_retention":float(sj)}

out={
 "2017_comet_nitrogen_fraction": float(f),
 "2017_exact_fraction": str(f),
 "2017_corner_range_not_a_confidence_interval": list(map(float,(lo,hi))),
 "largest_early_total_growth_at_central_inputs":float(1/f),
 "largest_early_total_growth_in_reported_input_box":float(1/lo),
 "early_total_growth_cases":[total_factor(F(k)) for k in (3,5)],
 "illustrative_differential_retention_same_2017_ratio":[witness(F(3),x,F("0.2")) for x in (F("0.4"),F("0.8"))]
}
assert not out["early_total_growth_cases"][1]["one_error_input_box_has_physical_solution"]
print(json.dumps(out,indent=2))
