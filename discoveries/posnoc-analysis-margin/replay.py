"""Reproduce aggregate POSNOC risk-difference comparisons using two independent fits."""
from math import sqrt, log, log1p
from statistics import NormalDist

Z = NormalDist().inv_cdf(.975)


def bisect(f, lo, hi, increasing):
    assert (f(lo) < 0 < f(hi)) if increasing else (f(hi) < 0 < f(lo))
    for _ in range(66):
        mid = (lo + hi) / 2
        if (f(mid) > 0) == increasing:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def fitted_control(row, delta, by_likelihood):
    x, nx, y, ny = row
    lo, hi = max(0., -delta) + 1e-12, min(1., 1.-delta) - 1e-12
    if by_likelihood:
        def ll(p):
            return x*log(p+delta)+(nx-x)*log1p(-p-delta)+y*log(p)+(ny-y)*log1p(-p)
        for _ in range(100):
            left, right = (2*lo+hi)/3, (lo+2*hi)/3
            if ll(left) < ll(right):
                lo = left
            else:
                hi = right
        return (lo+hi)/2
    def derivative(p):
        return x/(p+delta)-(nx-x)/(1-p-delta)+y/p-(ny-y)/(1-p)
    return bisect(derivative, lo, hi, False)


def risk_difference(row, by_likelihood=False):
    x, nx, y, ny = row
    estimate = x/nx-y/ny
    def stat(d):
        b = fitted_control(row, d, by_likelihood)
        a = b+d
        return (estimate-d)/sqrt((nx+ny)/(nx+ny-1)*(a*(1-a)/nx+b*(1-b)/ny))
    lower = bisect(lambda d: stat(d)-Z, -.20, estimate, False)
    upper = bisect(lambda d: stat(d)+Z, estimate, .20, False)
    return estimate, lower, upper


if __name__ == "__main__":
    cases = {
        "Primary per protocol": (14, 831, 5, 820),
        "Assignment, available cases": (14, 876, 7, 860),
        "Larger denominator only": (14, 876, 5, 860),
        "Control event count only": (14, 831, 7, 820),
        "Assignment plus one omitted-arm event": (15, 877, 7, 860),
        "Assignment minus one control event, same denominator": (14, 876, 6, 860),
        "All known adherers, no additional events": (14, 902, 5, 882),
        "All known adherers, one additional control event": (14, 902, 6, 882),
    }
    result = {}
    for name, row in cases.items():
        a, b = risk_difference(row), risk_difference(row, True)
        assert max(abs(x-y) for x,y in zip(a,b)) < 2e-8
        result[name] = a
        print(f"{name}: {a[0]*100:.3f} ({a[1]*100:.3f}, {a[2]*100:.3f}) pp")
    assert round(result["Primary per protocol"][2]*100, 2)==2.27
    assert round(result["Assignment, available cases"][2]*100, 2)==1.94
    assert result["Larger denominator only"][2]>.02
    assert result["Control event count only"][2]>.02
    assert result["Assignment plus one omitted-arm event"][2]>.02
    assert result["Assignment minus one control event, same denominator"][2]>.02
    fs = 902/954 + 882/932 - 1
    ceiling = result["Assignment, available cases"][2]/.02
    print(f"Illustrative uptake contrast: {fs:.5f}; fixed-dilution upper bound: "
          f"{100*result['Assignment, available cases'][2]/fs:.3f} pp; threshold {ceiling:.5f}")
