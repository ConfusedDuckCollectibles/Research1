# Do the nearby-galaxy dark-matter profiles require a core?

**Most published profiles don't rule out a cusp on shape alone. A small subset makes a sharper test.** Of 136 nearby galaxies in [Lei et al.](https://doi.org/10.1038/s41550-026-03017-y), a standard cusped Navarro–Frenk–White (NFW) profile can satisfy the tabulated enclosed dark-matter masses and the 5–20 kpc slope interval for **128** when its mass and scale are free. The other **eight** have even their upper reported slope below the NFW limit. For **two** of them, subtracting all of the tabulated atomic hydrogen plus a generous helium allowance from the outer mass would still not remove that mismatch.

This is an audit of the published mass models, not a fit to the original kinematics. It does not dispute the paper's density shortfall relative to specific galaxy simulations or show that unmodified cold-dark-matter simulations fit the observations. The paper itself distinguishes a core-like shortfall from a less concentrated or lower-mass halo. The new check quantifies that distinction and identifies targets where an atomic-gas-only explanation is insufficient under a clearly defined correction.

## What was tested

The paper fit a generalized NFW halo with a variable inner slope. This check asks which summaries can instead be matched by the two-parameter classical profile, without imposing a cosmological mass–concentration relation. The public table supplies masses at 2, 5, 10 and 20 kpc and at each galaxy's effective radius, plus an interval for the paper's average slope between 5 and 20 kpc. That slope is a function of the **enclosed masses**, not a point measurement of the density gradient. Its own interval provides paired information that can be lost by treating the two masses' limits as independent.

- The four fixed-radius mass intervals alone accept a witness for 135 of 136 galaxies.
- Including the effective-radius mass and the separate slope interval leaves 128 compatible and eight incompatible. The same eight fail from the slope alone, so neither the 2 kpc mass nor the effective-radius mass is needed for their exclusions. Of the 128, 126 have witnesses at a scale radius no bigger than 100 kpc; that cutoff is illustrative, not a halo prior.
- A compatible witness is a profile meeting the separate published limits. It need not be supported by the full joint parameter distribution, which is not available in the table.

## Exact shape bound and gas budget

In the [classical NFW model](https://doi.org/10.1086/304888), the enclosed mass is a positive constant times `F(r/s) = log(1+r/s) − (r/s)/(1+r/s)`, with scale radius `s>0`. Writing the mass as an integral of `r/(1+r/s)^2` shows that `M(r)/r^2` decreases strictly. Consequently `M(20)/M(5) < 16` and the paper's slope `gamma = 3 − log(M(20)/M(5))/log(4)` is greater than one for every finite scale. Overall normalization cancels.

The same relation bounds an atomic-gas-only explanation within a fixed mass decomposition. If the original mass ratio is at least `q = 4^(3 − gamma_upper)` and `M(20) ≥ L20`, making the ratio compatible with NFW requires
`G20 − 16 G5 ≥ M(20) − 16 M(5) ≥ L20 × (1 − 16/q)`.
The separate upper bound on `M(5)` can strengthen the last lower bound. Here `G` is mass subtracted as gas. Setting `G5=0` and putting **all** reported H I with a 40% extra mass allowance at 5–20 kpc gives this explanation every advantage. Those allowances are assumptions, not new gas measurements.

| Galaxy | Reported upper slope | Minimum gas subtraction, billion solar masses | 1.4 × reported H I, billion solar masses |
|---|---:|---:|---:|
| 8244-12703 | 0.79 | 12.09 | 9.04 |
| 8453-12705 | 0.67 | 24.82 | 14.66 |

Both exclusions survive rounding of the printed slopes and log masses. Molecular or ionized gas, a different stellar mass decomposition, and a refit to the kinematics are not bounded by this calculation. The eight are **not** eight confirmed constant-density cores, and the count is not a population prevalence or a combined confidence test. The lower-density result can remain real even where a differently normalized NFW profile meets the reported bands.

## Replay

Run `python verify.py` (standard library; downloads only [Supplementary Data 1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41550-026-03017-y/MediaObjects/41550_2026_3017_MOESM3_ESM.txt)) or pass an existing copy as an argument. It finds explicit finite-scale witnesses, proves each negative from the slope bound, and prints the atomic-gas thresholds in [replay.txt](replay.txt). `python independent.py <table>` uses NumPy and SciPy and verifies each witness by quadrature of the density integrand. The slope definition is reproduced in the [paper supplement](https://static-content.springer.com/esm/art%3A10.1038%2Fs41550-026-03017-y/MediaObjects/41550_2026_3017_MOESM1_ESM.pdf), §2.1. No catalog is redistributed here.

AI-assisted; not independently peer reviewed.
