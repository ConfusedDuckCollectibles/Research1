from math import erfc, exp, gamma, isclose, sqrt


def tail5(x):
    t = x / 2
    return erfc(sqrt(t)) + exp(-t) * (sqrt(t) / gamma(1.5) + t**1.5 / gamma(2.5))


def tail5_quadrature(x):
    # Simpson integration of the normalized chi-square density.
    n, stop = 20_000, 160.0
    dx = (stop - x) / n

    def density(u):
        return u**1.5 * exp(-u / 2) / (2**2.5 * gamma(2.5))

    def f(i):
        return density(x + dx * i)

    return (f(0) + f(n) + sum((4 if i % 2 else 2) * f(i)
                              for i in range(1, n))) * dx / 3


# CMS, ATLAS, LHCb, D0, LEP, in Table 2 order. Masses centered to
# keep the weight-rounding bound meaningful: true weight errors sum to zero.
w = [.583, .212, .066, .085, .054]
table_inputs = [361.8, 366.5, 347.3, 372.0, 376.0]
figure_inputs = [361.8, 362.0, 347.3, 372.1, 376.0]


def mass_bound(x, mass_rounding):
    # Exact bilinear extrema here: true weights are positive, so round input
    # masses in the direction of the desired extremum. Then put the largest
    # allowed weight adjustments on the two most extreme values in each
    # direction. The fifth adjustment is zero (normalization).
    assert isclose(sum(w), 1.0) and min(w) > 0.0005
    def bound(sign):
        y = [xi + sign * di for xi, di in zip(x, mass_rounding)]
        q = sorted(y)
        return 80000 + sum(wi * yi for wi, yi in zip(w, y)) + sign * .0005 * (
            q[-1] + q[-2] - q[0] - q[1])
    return 80000 + sum(wi * xi for wi, xi in zip(w, x)), bound(-1), bound(1)


if __name__ == "__main__":
    for x in [20.35, 20.4, 20.45]:
        p = tail5(x)
        assert isclose(p, tail5_quadrature(x), rel_tol=1e-9)
        print(f"chi-square {x:.2f} (df=5) -> {100 * p:.8f}%")
    assert 100 * tail5(20.45) > .065
    lo, hi = 20, 25
    for _ in range(48):
        mid = (lo + hi) / 2
        if tail5(mid) > .0006:
            lo = mid
        else:
            hi = mid
    print(f"chi-square producing 0.06%: {(lo + hi) / 2:.8f}")
    table = mass_bound(table_inputs, [.05, .05, .05, .05, .5])
    figure = mass_bound(figure_inputs, [.05] * 5)
    for label, (center, lower, upper) in [('Input list', table), ('Figure 1', figure)]:
        print(f"{label}: {center:.4f} MeV (rounding range {lower:.4f} to {upper:.4f})")
    assert table[1] > 80362.55
    assert 80362.45 < figure[0] < 80362.55
