"""Aggregate-data audit: Circulation: Arrhythmia and Electrophysiology e014692.

Rates are the displayed values from supplementary Tables S5–S6.
Counts and nominal exposure are from the same tables; they are not person-level data.
"""
from math import exp, log, sqrt
from statistics import NormalDist

Z = NormalDist().inv_cdf(0.975)
# (label, already annualized study rates, published rate/CI, counts, nominal PY)
ROWS = [
    ("OAC: stroke", [.42, 0, .35, .31], [.27, .04, 1.78], 18, 5259),
    ("OAC: TIA", [.46, 0, 0, .05], [.13, .01, 1.98], 12, 5259),
    ("OAC: major bleeding", [1.59, 0, .59, .77], [.74, .24, 2.31], 53, 5259),
    ("OAC: relevant nonmajor bleeding", [4.60, 2.02, .83, 3.75], [2.80, 1.56, 5.03], 154, 5259),
    ("Mixed comparator: stroke", [0, .12, .58], [.23, .02, 2.43], 8, 2864),
    ("Mixed comparator: TIA", [0, .24, .26], [.17, .01, 2.66], 7, 2864),
    ("Mixed comparator: major bleeding", [0, 0, .28], [.09, .00, 3.77], 4, 2864),
    ("Mixed comparator: relevant nonmajor bleeding", [.99, .60, .57], [.72, .19, 2.73], 16, 2864),
    ("High-risk mixed comparator: stroke", [0, 0, .65], [.22, .02, 2.46], 4, 912),
]

def poisson_cdf(k, mean):
    p = exp(-mean)
    s = p
    for i in range(1, k+1):
        p *= mean / i
        s += p
    return s

def invert(k, probability):
    a, b = 0., max(1., k)
    while poisson_cdf(k, b) > probability:
        b *= 2
    for _ in range(100):
        m = (a+b)/2
        if poisson_cdf(k, m) > probability:
            a = m
        else:
            b = m
    return (a+b)/2

def count_reference(x, years):
    factor = 100/years
    lower = invert(x-1, .975) if x else 0.
    upper = invert(x, .025)
    return [x*factor, lower*factor, upper*factor]

def fractional_rate_fingerprint(rates):
    pseudo_events = sum(rates)
    mean = pseudo_events/len(rates)
    w = Z/sqrt(pseudo_events)
    return [mean, mean*exp(-w), mean*exp(w)]

def risk_time(at_risk):
    return sum(at_risk[1:])/2, sum(at_risk[:-1])/2

if __name__ == "__main__":
    for name, input_rates, published, events, years in ROWS:
        fit = fractional_rate_fingerprint(input_rates)
        assert max(abs(x-y) for x, y in zip(fit, published)) <= .021
        print(name, "published", published, "fingerprint",
              [round(x, 4) for x in fit], "count/nominal-PY reference",
              [round(x, 4) for x in count_reference(events, years)])
    assert 643+417+101 == 1161
    assert 204+125+50 == 379
    assert 1929+834+101 == 2864
    assert 612+250+50 == 912
    print("Aspirin mandate shares (participants, nominal PY, events):",
          [643/1161, 1929/2864, 7/8], "high risk:", [204/379, 612/912, 4/4])
    print("High-risk no-mandated-antithrombotic conditional 0/300 one-sided upper", -log(.05)/3)
    print("High-risk no-mandated-antithrombotic conditional 0/300 two-sided upper", count_reference(0, 300)[2])
    aspirin = [643, 629, 615, 605, 592, 580, 346]
    doac = [641, 622, 610, 596, 588, 571, 334]
    for name, n, rates, year_bounds in [
        ("aspirin", 7, [.58], risk_time(aspirin)),
        ("rivaroxaban", 5, [.31, .29], risk_time(doac)),
    ]:
        lo, hi = year_bounds
        print(name, "figure PY range", (lo, hi), "count-based rate range", (100*n/hi, 100*n/lo),
              "rate-implied PY intervals allowing display rounding",
              [(100*n/(r+.005), 100*n/(r-.005)) for r in rates])
