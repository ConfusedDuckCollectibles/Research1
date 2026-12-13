# A five-point test of a no-dark-matter rotation model in NGC 2403

The published cylindrical non-Dirichlet gravity equation makes a simple prediction: after subtracting the contribution of visible matter from the squared orbital speed, the curve must bend upward. Three published measurements of NGC 2403 cannot obey that rule under the stated uncertainty ranges. Putting an earlier end on the model's cylindrical region and switching immediately to an ordinary Kepler decline does not fix it: two farther-out measurements rule out that particular repair.

This is a test of one proposed galactic model and two simple exterior choices. It does not settle whether dark matter exists or rule out other versions of non-Dirichlet gravity.

## The interior test

Equations 39 and 43 of [Kumar, Enzi and Bacon (2026), arXiv:2612.15602v1](https://arxiv.org/html/2612.15602v1) give `U'' = (U + B)/(L R) = V_c²/(L R)`, where `U = V_c² - B`, `B` is the squared-speed contribution of baryons, and `L, R > 0`. Thus any physical solution of the equation has a convex `U` over its interior domain. This holds for any amplitude, scale, initial values or Bessel mixture, not just the fitted priors. For three radii `a < b < c`, it requires
`U(b) - [(c-b) U(a) + (b-a) U(c)]/(c-a) <= 0`.

We use the [published SPARC rotation curves](https://astroweb.case.edu/SPARC/) and their quoted pointwise velocity errors. The model velocities may vary independently within the listed number of error widths at each point; a common velocity multiplier may additionally range from 0.9 to 1.1, and a common multiplier on the gas contribution to squared speed may range from 0.8 to 1.2. Both stellar mass-to-light ratios are nonnegative constants and have no upper bound. In these specific triplets, both stellar contrasts are nonpositive, so the smallest possible residual contrast is reached at zero stellar coefficients. There is no optimization of the gravity parameters.

| SPARC target | Radii (kpc) | Allowed pointwise error widths | Minimum middle-minus-chord gap ((km/s)²) |
| --- | --- | ---: | ---: |
| NGC 2403 | 2.37, 6.46, 10.93 | 10 | +451.300008 |
| NGC 3198 | 5.78, 12.05, 36.12 | 3 | +1,219.592096 |
| DDO 154 | 0.99, 2.96, 5.92 | 5 | +10.143996 |

Positive gaps contradict the interior equation even with the stated freedoms. These are deterministic checks against published error widths, **not** Gaussian significance estimates. The three systems and radii are examples selected from the archive, not a random sample. The preprint already reports large residuals for NGC 2403 and NGC 3198. What this test adds is a parameter-independent certificate and a bound on how far an unchanged cylindrical interior can reach.

## Why a simple earlier transition does not fix NGC 2403

The first triplet requires a transition no later than the nominal radius 10.93 kpc if the cylindrical equation describes the interior. The two radii 11.43 and 15.90 kpc would therefore both be in the exterior. If the *total* speed becomes Keplerian there, the quantity `R V_c²` must be constant. If instead a Kepler term is added to the same extended SPARC baryons, `R (V_c² - B)` must be constant. In the same ten-width velocity boxes and uniform nuisance ranges, the outer point's quantity exceeds the inner point's by at least 20,593.467783 or 11,088.493537 kpc (km/s)², respectively. Therefore neither sharp, single-transition construction works. This is a conditional test of two attempted repairs, not a claim that the authors fitted either transition to NGC 2403. The paper's Appendix C.4 and [Milky Way companion](https://arxiv.org/html/2612.13955v1) use a Keplerian continuation in a more nearly spherical setting.

## Reproduce

Download the two original files from SPARC. They are inputs, not redistributed here. Python 3.9 or newer, standard library only:

```sh
curl -LO https://astroweb.case.edu/SPARC/MassModels_Lelli2016c.mrt
curl -LO https://astroweb.case.edu/SPARC/Rotmod_LTG.zip
python check.py MassModels_Lelli2016c.mrt Rotmod_LTG.zip
python crosscheck.py Rotmod_LTG.zip
```

The first replay checks identity for all 3,391 rows across the two SPARC formats and uses exact rational arithmetic. A separate integer checker starts from the ZIP and checks all systematic-factor corners for NGC 2403. The input MD5s are `fe6188538c3f5504f70f486ff6b4d29c` and `e4c8b92766026770ed35e5889064e12b`. Primary data citation: [Lelli, McGaugh and Schombert (2016), AJ 152, 157](https://doi.org/10.3847/0004-6256/152/6/157).

The tests preserve the SPARC baryonic radial shapes; they do not marginalize over radially varying inclination, noncircular motions, gas or stellar mass shape, or all possible errors in the data. A broad transition, non-Kepler exterior, or different interior field equation lies outside the certificate. This is an AI-assisted independent technical note, not externally peer reviewed.
