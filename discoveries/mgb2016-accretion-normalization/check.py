"""Reproduce the mass normalization and cross-band comparison for MG B2016+112."""
from decimal import Decimal, localcontext

D = Decimal
P = D("0.53")
UV_BC = D("3.81")
X_BC = D("30")
EDD_PER_MSUN = D("1.26e38")
ROWS = {
    "A": (D(605), D("4.3e44"), D(2), D("5.5e6")),
    "B": (D(611), D("5.3e44"), D(2), D("6.3e6")),
    "C": (D(599), D("3.5e44"), D(350), D("4.8e6")),
}
LX = {"B": D("4.3e43"), "C": D("1.0e43")}  # B labels the single A/B source

def virial(sigma, luminosity):
    width_units = D("2.35") * sigma / 1000
    return D(10) ** D("6.66") * width_units**2 * (luminosity / D("1e44"))**P

with localcontext() as ctx:
    ctx.prec = 42
    nominal = {}
    uv_lum = {}
    uv_ratio = {}
    x_ratio = {}
    for image, (width, observed, mu, table) in ROWS.items():
        lensed_mass = virial(width, observed)
        reported_scale = lensed_mass / D(10) ** D("0.56")
        assert abs(reported_scale / table - 1) < D(".01")
        intrinsic = observed / mu
        nominal[image] = virial(width, intrinsic)
        assert abs(nominal[image] - lensed_mass / mu**P) < D("1e-24")
        uv_lum[image] = UV_BC * intrinsic
        uv_ratio[image] = uv_lum[image] / (EDD_PER_MSUN * nominal[image])
        alternative_uv = uv_lum[image] / (EDD_PER_MSUN * table)
        print(image, "mass observed / table reconstruction / de-lensed",
              *[f"{v:.8g}" for v in (lensed_mass, reported_scale, nominal[image])],
              f"UV using table={alternative_uv:.6g} using de-lensed={uv_ratio[image]:.6g}")
        if image in LX:
            x_ratio[image] = X_BC * LX[image] / (EDD_PER_MSUN * nominal[image])
            print("  X-ray using table",
                  f"{X_BC * LX[image] / (EDD_PER_MSUN * table):.6g}",
                  f"using de-lensed={x_ratio[image]:.6g}")
    actual = nominal["C"] / nominal["B"]
    uv_threshold = uv_lum["C"] / uv_lum["B"]
    x_threshold = LX["C"] / LX["B"]
    assert uv_threshold < actual < x_threshold
    assert abs(uv_ratio["C"]/uv_ratio["B"] - uv_threshold/actual) < D("1e-39")
    assert abs(x_ratio["C"]/x_ratio["B"] - x_threshold/actual) < D("1e-39")
    print(f"C/B mass {actual:.8g}; UV threshold {uv_threshold:.8g}; X-ray threshold {x_threshold:.8g}")
    print(f"C/B Eddington fraction: UV {uv_threshold/actual:.8g}, X-ray {x_threshold/actual:.8g}")
    print(f"C/B X-ray bolometric-correction maximum for C to be lower: {actual/x_threshold:.8g}")
