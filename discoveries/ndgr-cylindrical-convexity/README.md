# A rotation-curve check for cylindrical non-Dirichlet GR

Can the published cylindrical model attain the reported rotation-curve fit without a dark-matter halo? For the SPARC galaxy **ESO563-G021**, the inputs and equations given in the preprint imply normalized chi-square **at least 8.66929**, whereas its Table 9 reports a posterior average of **4.92**. A posterior average cannot be smaller than an absolute lower bound for individual fits. Smaller discrepancies also occur for F583-1 and NGC1090. This is a reproducibility result about the stated model and likelihood, not an exclusion of the broader theory or evidence that dark matter exists.

## What the bound checks

Write the model's squared speed as `S=B+U`, with `B` the baryonic squared-speed model and `U` the geometrical contribution. [Kumar, Enzi and Bacon, arXiv:2612.15602v1](https://arxiv.org/abs/2612.15602v1), equations (2.36) and (3.28), give `U''=S/(L R)` for positive `L` and `R`. The paper specifies linear interpolation of `B` between observed radii. Thus inside any such interval, `S''=S/(L R)`. If `S` is nonnegative at its ends, it cannot have a negative interior minimum: the differential equation would give negative curvature there. Consequently `U` is convex over the knots. At the first knot its derivative is positive, by equations (2.39), (2.41) and (2.42). These properties hold over the published priors, not merely at one best-fit parameter set.

The certificate allows **any** sampled nonnegative prediction with a nondecreasing convex `U`, and both mass-to-light ratios anywhere in [0,10]. It does not impose the finite range on `L`, constrain the amplitude to particular fitted values, or require any exact Bessel solution beyond these necessary inequalities. This relaxation makes the discrepancy harder, not easier, to detect. The objective is Eq. (4.2) with the archived velocities and uncertainties. A tangent to each convex square-root loss yields a global linear lower bound. Nonnegative rational multipliers combine the residual constraints, and variable boxes bound any remaining dual residual. `certificate.py` replays the proof using exact fractions and the decimal inputs in the archive; generating the multipliers is optional and uses SciPy. The box is justified for any prediction with normalized chi-square below 10,000; larger values already exceed the stated bounds.

| SPARC galaxy | Table 9, cylindrical | Certified floor (signed gas) | Certified floor (literal squared gas) |
|---|---:|---:|---:|
| ESO563-G021 | 4.92 | 8.66929 | 8.66929 |
| F583-1 | 0.58 | 0.66818 | 0.71118 |
| NGC1090 | 1.87 | 2.06891 | 2.06282 |

In the clearest example, a uniform error inflation of roughly 33% would be needed just to make 4.92 attainable under this necessary bound, if the archived radii and model predictions were otherwise unchanged. A different point mask, likelihood/error prescription, baryonic profile, radial equation, or implementation could explain the mismatch. The preprint says supporting research data are available on request; this replay does not know what pipeline was actually used.

## Separate outer-radius stress test

For the 143 Table 9 galaxies, the optional `predict.py` fits the **literal published equations** to the inner 67% of each radial list, then scores only the outer held-out points. We also checked the direct ODE against the independently evaluated Bessel-Green expression in 21 galaxy/scale cases. This is a point-estimate stress test, not the authors' nested sampling and not a reconstruction of their Bayesian evidences. The published maximum radius is used as a known observation-design coordinate; the held-out velocities are not used for fits or to scale the free amplitude. The denominator is the published pointwise error, with no fitted distance, inclination, covariance, or intrinsic scatter.

| Model | Median training mean square | Median outer mean square | Median final-point residual in published error units |
|---|---:|---:|---:|
| Cylindrical ND-GR | 0.380 | 4.439 | +2.041 |
| Free NFW | 0.543 | 2.613 | +0.560 |
| Algebraic MOND | 1.357 | 2.948 | +0.798 |

ND-GR overpredicts the last observed point in 119/143 cases, and beats free NFW at outer holdout in 45/143. Holding out just the final 20%, median outer mean squares are 2.114, 1.179, and 2.312 respectively, and the ND-GR final residual remains positive in 123/143. Thus the free NFW comparison and upward tendency are stable in these tests, but ordering vs MOND depends on the radial split. The article anticipates excessive outer rises in some galaxies; the holdout quantifies rather than discovers that concern. Optimizer/parameter degeneracy, known radius design, few points in short curves, model priors, and uncertain error covariances limit generalization.

## Replay

Use the [public data snapshot cited by the preprint](https://zenodo.org/records/16284118) and the pinned preprint PDF. The archive is not redistributed here.

```sh
curl -L 'https://zenodo.org/api/records/16284118/files/sparc_database.zip/content' -o used.zip
printf '%s  %s\n' 5e131528f5906e52f305f85d89ca7ea34b21d45fca0e7167d26ddc0c3e893227 used.zip | sha256sum -c
python certificate.py

# Optional prediction check: needs NumPy, SciPy, unzip, and pdftotext.
curl -L https://arxiv.org/pdf/2612.15602v1 -o nd.pdf
pdftotext -layout nd.pdf nd.txt
mkdir -p rot
unzip -j -o used.zip '*.dat' -d rot
OPENBLAS_NUM_THREADS=1 python validate.py
OPENBLAS_NUM_THREADS=1 python predict.py .67 1 > hold67.jsonl
OPENBLAS_NUM_THREADS=1 python predict.py .8 1 > hold80.jsonl
OPENBLAS_NUM_THREADS=1 python predict.py .67 0 > hold67raw.jsonl
OPENBLAS_NUM_THREADS=1 python summarize.py
```

Not externally peer reviewed. AI-assisted audit of publicly accessible paper and aggregate astronomical data. No author source code or private fit outputs assumed.
