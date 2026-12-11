# Can the cylindrical ND-GR model predict outer galaxy rotation?

We tested one version of a recent proposal to explain galaxy rotation without dark matter. Its cylindrical equation imposes a shape constraint that no parameter adjustment can remove. Six galaxies violate that constraint in the public SPARC data under the error box specified below. In a separate test, fitting only the inner part of a galaxy generally left the cylindrical model with larger errors in the outer part than two comparison models. Neither test addresses every realization of the proposal or establishes the nature of dark matter.

## An exact check that does not depend on fitting

In Eq. (2.36) of [Kumar, Enzi & Bacon (2026)](https://arxiv.org/abs/2612.15602), write the excess squared circular speed as `U(R) = V_c²(R) − B(R)`, with `B = V_bar²`. On the interior of the cylindrical model, for `R > 0`, `L_ax > 0`, and a real circular speed, that equation gives

```text
U''(R) = (U(R) + B(R)) / (L_ax R) = V_c(R)^2 / (L_ax R) >= 0.
```

So for three consecutive observed radii, the middle `U` must lie at or below the straight line between the two outside values. Every nonnegative weighted sum of these inequalities must also hold. We use rational arithmetic to lower-bound such a sum over all independent observed-speed intervals `[max(0,V−5σ), V+5σ]` and all constant disk and bulge mass-to-light ratios in `[0,10]`. A strictly positive bound contradicts the constraint. This occurs for DDO154, NGC2403, NGC3198, UGC02953, UGC03580, and UGC09133, among the 143 galaxies in the paper's Table 9. Each has a certificate for both ordinary squaring and the signed SPARC component convention. For NGC2403, one triple at rows 24, 42, and 63 (1-based) suffices and is checked by summing consecutive inequalities. The box width “five quoted errors” is not a population significance statement. Adding 1 km/s to every quoted error leaves only NGC2403 in a numerical sensitivity check; adding 2 km/s leaves none at that width.

## Do inner-radius fits predict outer speeds?

For the 88 Table 9 galaxies with at least 12 observations, we fit the innermost floor(70% × row count) and then score the unused outer speeds. All models may see the radii and baryonic profiles, but none sees the outer observed velocities during fitting or normalization. Scores are medians across galaxies of the within-galaxy mean squared residual in units of the quoted speed error.

| Model | Inner | Outer |
|---|---:|---:|
| Cylindrical ND-GR | 0.603 | 5.673 |
| NFW halo | 0.788 | 3.070 |
| Fixed-scale isolated RAR (MOND comparison) | 1.962 | 2.217 |

The cylinder has lower outer error than NFW on 24/88 galaxies and the fixed-scale RAR on 28/88. Its median galaxy-level outer bias is +10.5 km/s versus +1.5 and +1.4 km/s, respectively. Both comparison models retain lower median outer error at 60% and 80% training fractions, with a 5 km/s quadrature error floor at 70%, and with signed instead of ordinary component squaring. The fitted cylindrical prediction was also compared with a direct numerical integration of the differential equation.

These are least-squares comparisons at catalog distances and inclinations, not a re-estimation of the paper's posteriors. They do not account for all systematic or correlated errors and are not a test of the paper's spherical or tidal-field variants. The authors already note that some outer curves fit poorly; the additional results here are the parameter-independent certificates and a held-out prediction comparison.

## Replay

Download [Rotmod_LTG.zip from SPARC](https://astroweb.case.edu/SPARC/), then run from this directory:

```sh
python verify.py Rotmod_LTG.zip
mkdir -p sparc
unzip Rotmod_LTG.zip -d sparc
python -m pip install numpy scipy
OPENBLAS_NUM_THREADS=1 python holdout.py 0.70 0
```

The verifier uses the standard library only and pins the archive checksum. The holdout script uses the included sample names and writes per-galaxy scores. Its optional third argument `signed` selects signed component squaring. Data source: [Lelli, McGaugh & Schombert (2016)](https://doi.org/10.3847/0004-6256/152/6/157). AI-assisted; not externally peer reviewed.
