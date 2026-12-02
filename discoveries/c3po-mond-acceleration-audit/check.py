"""Reproduce exact examples and implementation checks for C3PO Eq. (7)."""
import argparse
import ast
from fractions import Fraction
from hashlib import sha256
from math import cos, hypot, pi, sqrt
from pathlib import Path
from random import Random
from types import SimpleNamespace

PINNED = "e29194160db2f1efbd1b90142a92fac29c9443a48c9d2cca77378b2e52702db8"
CAP = {1: 1.0, 2: 4 * sqrt(2) / (3 * sqrt(3))}


def mu(x, b):
    return x / (1 + x) if b == 1 else x / hypot(1, x)


def printed(a, h, c, b):
    t = sqrt((a - h)**2 + 2 * a * h * (1 + c))
    m = mu(t, b)
    d = m - mu(h, b)
    return sqrt(m*m*a*a + d*d*h*h + 2*m*d*a*h*c)


def vector(a, h, c, b):
    vx, vy = h + a*c, a*sqrt((1-c)*(1+c))
    m = mu(hypot(vx, vy), b)
    return hypot(vx*m - h*mu(h, b), vy*m)


def load_pinned(path):
    source = path.read_bytes()
    if sha256(source).hexdigest() != PINNED:
        raise ValueError("not the pinned upstream file")
    tree = ast.parse(source)
    model = next(n for n in tree.body if isinstance(n, ast.FunctionDef)
                 and n.name == "build_mond_model")
    funcs = [n for n in ast.walk(model) if isinstance(n, ast.FunctionDef)
             and n.name in {"mu_interp", "mond_a_eff"}]
    assert len(funcs) == 2
    env = {"pt": SimpleNamespace(sqrt=sqrt, cos=cos)}
    exec(compile(ast.Module(body=funcs, type_ignores=[]),
                 "pinned_math_only", "exec"), env)
    return env["mond_a_eff"]


def check(upstream):
    # At zero external field, a_N=a0 yields 1/2 for the printed simple law.
    assert Fraction(1, 2) == printed(1, 0, 0, 1) == vector(1, 0, 0, 1)
    # Parallel example with a finite nonzero external field, evaluated in Q.
    f = lambda x: x*x/(1+x)
    h = Fraction(7, 4)
    ratio = f(h+1)-f(h)
    assert ratio == Fraction(149, 165)
    assert abs(float(ratio)-vector(1,float(h),1,1))<1e-14
    # An isolated spherical MOND example solves g*mu(g)=a_N.
    phi = (1 + sqrt(5))/2
    assert abs(phi * mu(phi, 1) - 1.0) < 1e-14
    # The bound for b=2 is approached by a constant-direction secant.
    a = 1e-4
    estimate = vector(a, sqrt(2)-a/2, 1, 2)/a
    assert 0 < CAP[2] - estimate < 1e-8
    print(f"simple parallel example: {ratio}; standard sharpness: {estimate:.9f}")
    print(f"standard speed supremum factor: {sqrt(CAP[2]):.9f}")
    rng = Random(4771)
    maxima = {1: 0, 2: 0}
    n = 200_000
    for _ in range(n):
        a, h, t = 10**rng.uniform(-4,4), 10**rng.uniform(-3,3), pi*rng.random()
        c = cos(t)
        for b in (1, 2):
            v = vector(a,h,c,b)
            p = printed(a,h,c,b)
            tol = 2e-11*max(a,h)
            assert abs(v-p) <= tol
            assert v <= CAP[b]*a + tol
            if upstream is not None:
                q = upstream(a,t,1.0,h,b)
                assert abs(q-v) <= tol
            maxima[b] = max(maxima[b],v/a)
    print(f"{n:,} cases per law. Max ratios: {maxima[1]:.9f}, {maxima[2]:.9f}.")
    print("Pinned upstream check passed." if upstream else "Standalone check passed.")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--upstream", type=Path)
    args = p.parse_args()
    check(load_pinned(args.upstream) if args.upstream else None)
