# Quasar distances: the published diagnostic uses flux scatter as distance scatter

We independently replayed diagnostics from [Favale et al., *Testing the quasar distance scale* (arXiv:2612.07714v1)](https://arxiv.org/abs/2612.07714). Their quasar brightness relation uses intrinsic scatter in **log X-ray flux**. Inverting the relation to estimate distance should rescale that scatter, just as it rescales flux measurement errors. The printed distance-variance equation does not do so, and the paper's L20 intrinsic-only goodness-of-fit diagnostic matches the unscaled value almost exactly.

**What changes:** using the same plotted L20 residuals and point-estimate measurement errors, the conditional reduced chi-square falls from **1.356 to 0.931** after the conversion. This does **not** reproduce the authors' full covariance matrix, redo their dark-energy fit, or show that their D24 redshift-bin discrepancies disappear.

## The unit conversion

Write the forward relation as (x=gamma u+eta+(gamma-1)log(4pi)+2(gamma-1)d+alphalog(1+z)+e), where (x=log F_X), (u=log F_{m UV}), (d=log D_L) and (e) is the intrinsic flux residual. Calibration Eqs. (11) and (14) use its variance (delta_{m int}^2) directly with the other X-ray-flux variance contributions. Under the linear inversion in Eq. (31), the distance residual from (e) is (e/[2(gamma-1)]), up to sign. The conditional distance variance should therefore be
[
V_i=rac{sigma_{x,i}^2+gamma^2sigma_{u,i}^2+delta_{m int}^2}{4(gamma-1)^2}
]
under the same independent variance assumptions. Equation (38) instead adds (delta_{m int}^2) outside the fraction. At (gamma=0.6), this uses a distance-scatter standard deviation **20% too small** for the intrinsic component, equivalently the conversion increases that component's standard deviation by 25% and variance by 56.25%. A separate unreported parameter already expressed in distance units could avoid the discrepancy, but using such a parameter requires a conversion or a redefinition not specified in Eq. (38).

## What the released numbers used

The author-supplied vector panels contain all 2,421 L20 and 1,253 D24 individual points for each calibration. We counted by marker style, read both residual and redshift coordinates, matched them to the [Lusso et al. VizieR parent catalog](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/642/A150), and independently calculated the reference flat ΛCDM distances at the paper's (H_0=70,Omega_m=0.3). No source measurements were changed.

For fixed input fluxes, Eq. (31) is linear in three combinations of the calibration parameters: the coefficient of (log F_X-log F_{m UV}), the coefficient of (log(1+z)), and the intercept. Recovering their effective values from the plotted residuals is thus possible without assuming the shape of the posterior. Unique-redshift matches initialize the calculation; pairs at the same redshift are assigned by closest predicted residual. The final catalog replay agrees with the respective vector residuals to **under 0.001 dex RMS**. The evolution-corrected plots yield ((gamma,eta,alpha)simeq(0.591624,8.365352,0.471637)) for L20 and ((0.601954,8.099949,0.301276)) for D24. These match the **uncorrelated calibration rows** in Table 4, up to printed rounding and nonlinear averaging. That comparison identifies the plotted central-distance recipe; it does not determine how the binned error-bar covariance was assembled.

| L20 evolution-corrected diagnostic | Reported Table 10 | Public replay |
|---|---:|---:|
| Measurement error only | 104.1 | 104.34 |
| Intrinsic scatter only | 1.51 | 1.51035 using (0.232^2) |
| Measurement plus intrinsic, printed Eq. (38) | 1.36 | 1.35570 |
| Measurement plus intrinsic, with conversion | Not reported | 0.93128 |

The plotted L20 residual RMS is 0.28512 dex. A reported intrinsic-only statistic of 1.51 therefore implies an intrinsic distance scatter of **0.23203 dex**, matching the flux-domain value of 0.232. This is evidence for actual use of the unscaled scatter in that diagnostic, not just a typesetting ambiguity. As a cross-check without reading any PDF marker, generating residuals from the catalog and the rounded uncorrelated Table 4 coefficients gives **1.51295** intrinsic-only and **0.92999** converted conditional.

There is also a posterior-independent check. With (Y=delta_{m int}), (X=2(1-gamma)), Cauchy–Schwarz implies (E[(Y/X)^2]ge(EY)^2/E[X^2]). Inserting the correlated L20 means and slope variance from Table 4, and allowing half a unit of its printed rounding, gives a converted effective distance scatter of at least **0.27841 dex**, even with arbitrary correlation. For the plotted residuals this would put the intrinsic-only statistic at **at most 1.049**, not 1.51.

## Limits for the claimed cosmological discrepancies

The two high-redshift D24 bars in Figure 5 replay as **−4.739** and **−4.724** local standard errors at (z=1.899) and (2.547). Their full recalculation requires the original bin weights, covariance, and calibration draws. If their construction used the same unscaled convention, then for a **fixed** linear bin average, holding other covariance terms unchanged and using (gamma=0.6), the error rises by between 0% and 25%; its standardized amplitude is multiplied by a factor between 0.8 and 1. The errors and point estimates for *recomputed* weights, the fit with shared calibration covariance, and the post-selection significance are not obtained by multiplying the published bars by 0.8. The sign or size of a dark-energy effect remains unresolved.

One separate source-label check: Section 2 interchanges the two largest survey counts. [VizieR's Group definitions](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/A%2BA/642/A150?format=html&tex=true) and the full table identify **1,644 SDSS–4XMM** and **608 SDSS–Chandra**, agreeing with the paper's later survey diagnostic. This establishes a prose inconsistency, not a proven error in survey selection.

## Reproduce

Download the [pinned arXiv source](https://arxiv.org/src/2612.07714v1) and the [VizieR TSV catalog](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2bA/642/A150/table3&-out.all&-out.max=unlimited). Then run:

```sh
python replay.py arxiv-source.tar.gz catalog.tsv
python independent.py catalog.tsv
```

Python 3; the vector replay uses PyMuPDF, NumPy, pandas and SciPy. The independent catalog-only replay uses only standard-library Python and scalar Simpson integration. See [aggregate output](results.txt). Only new analysis and code are included; no third-party catalog or figure is redistributed.

Independent AI-assisted reproducibility analysis, not externally peer reviewed.
