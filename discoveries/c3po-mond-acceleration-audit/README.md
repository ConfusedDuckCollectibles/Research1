# A wide-binary gravity test whose main formula slows the stars down

**The main force prescription in a published C3PO wide-binary gravity test cannot make an orbit faster than Newtonian gravity at the same orbital parameters.** This holds for its “simple” law at every angle and every external-field strength. Its second law can raise the computed orbital speed by at most 4.34%. These are exact bounds on the equation as printed and on the authors’ released implementation, not results from a new fit.

[Saad and Ting (2026)](https://doi.org/10.33232/001c.172194) report that the usual value of the MOND acceleration scale is in 2.5σ tension under the simple law and 1.5σ under the second. The bounds matter because the usual MOND prediction being discussed is a speed enhancement, while the paper’s stronger test uses a formula that can only reduce the orbital speed at fixed inputs. The paper acknowledges a limitation of its external-field approximation in [§5.2](https://arxiv.org/html/2512.19652v3#S5.SS2). The check here is different: it establishes the direction of the effect for the simple law in the specified formula and recovers the wrong isolated limit for both laws.

## Exact check

Measure accelerations in units of positive $a_0$. Write **u** for the external acceleration and **v** for the internal Newtonian acceleration. If $F(\mathbf x)=\mu(|\mathbf x|)\mathbf x$, [Eq. (7)](https://arxiv.org/html/2512.19652v3#S3.SS1) is the norm $|F(\mathbf u+\mathbf v)-F(\mathbf u)|$ after dividing out $a_0$. The cross term in that equation is precisely the cross term from squaring this difference. Both [§3.3](https://arxiv.org/html/2512.19652v3#S3.SS3) and the [pinned code](https://github.com/seratsaad/wb3d-mond/blob/677a87b522ea9ff2319b1ee195c74625bcc3dd90/mond_analysis.py#L293-L350) pass the Newtonian internal acceleration. Equation (12) scales orbital speed by the square root of the acceleration ratio.

For a radial map $F$, the Jacobian has tangential eigenvalue $\mu(x)$ and radial eigenvalue $\mu(x)+x\mu'(x)$, where $x=|\mathbf x|$. Both maps here extend differentiably through the origin with derivative zero. Integrating the derivative along the segment from **u** to **u** + **v** bounds the length of the output difference by the maximum operator norm on that segment times $|\mathbf v|$.

- **Simple, $b=1$:** the radial eigenvalue is $1-(1+x)^{-2}$ and the tangential eigenvalue is $x/(1+x)$. Both are nonnegative and strictly below 1 on any finite segment. Thus for nonzero internal acceleration, $a_\mathrm{eff}<a_N$, independent of angle, and the model orbital speed is strictly below its Newtonian counterpart at the same orbit and masses.
- **Standard, $b=2$:** the tangential eigenvalue is below 1 and the radial eigenvalue is $x(x^2+2)/(1+x^2)^{3/2}$. Its derivative is $(2-x^2)/(1+x^2)^{5/2}$, so the global maximum is $4\sqrt{2}/(3\sqrt{3})=1.0886621\ldots$ at $x=\sqrt{2}$. A small parallel displacement starting close to that radius approaches the bound. The largest possible orbital-speed factor is therefore the square root, 1.0433897….

At zero external acceleration the printed formula reduces to $a_\mathrm{eff}=a_N\mu(a_N/a_0)$, so both choices give $a_\mathrm{eff}\sim a_N^2/a_0$ in the deep limit. In isolated spherical MOND the Newtonian acceleration instead obeys $a_N=\mu(g/a_0)g$, giving $g\sim\sqrt{a_Na_0}$ in that limit. For example, at $a_N=a_0$ and zero external field, the simple published prescription yields $a_\mathrm{eff}=0.5a_N$, while the isolated spherical MOND relation gives $g/a_N=(1+\sqrt{5})/2$. See [Milgrom’s original QUMOND paper](https://arxiv.org/abs/0911.5464) for the Newtonian-field interpolation convention, and [Banik and Zhao](https://doi.org/10.1093/mnras/sty2007) for wide-binary predictions. The isolated relation is a limiting check, not a replacement model for an external-field orbit.

## Fixed-field benchmarks

For the simple law, there is a sharper, exact bound at fixed input magnitudes. Put $u=|\mathbf u|$, $v=|\mathbf v|>0$. Its largest Jacobian eigenvalue is $1-(1+x)^{-2}$, an increasing function of $x$. Since $|\mathbf u+t\mathbf v|\le u+tv$, integrating the norm bound from $t=0$ to $1$ gives

$
\frac{a_\mathrm{eff}}{a_N}\le 1-\frac{1}{(1+u)(1+u+v)}.
$

The bound is attained for parallel, same-direction inputs. For a two-solar-mass binary at 10,000 AU, taking the original model's $a_\mathrm{ext}=2.1\times 10^{-10}\,\mathrm{m\,s^{-2}}$ and $a_0=1.2\times 10^{-10}\,\mathrm{m\,s^{-2}}$, its orbital speed is at most **0.95012** times Newtonian at fixed parameters.

The [numerical study cited in §5.2](https://doi.org/10.1051/0004-6361/202555656) compares a numerical effective one-body calculation and a numerical complete two-body calculation. In its highlighted simple-law transition regime it finds an enhancement in both, with a relative acceleration around 1.2–1.3 times Newtonian in the complete calculation. That is a comparison between those two numerical calculations. It does not show that the literal C3PO equation, which never gives a simple-law enhancement, overestimates that enhancement. Nor can that comparison establish the direction of change in a fitted posterior.

An additional limiting check for any replacement implementation: in [Banik and Zhao's external-field-dominated QUMOND point-mass solution](https://arxiv.org/abs/1509.08457), the radial acceleration ratio tends to $\nu_e(1+K_e\sin^2\theta/2)$, where $K_e=d\ln\nu_e/d\ln u_N$ and $u_N$ is the **Newtonian** external acceleration in units of $a_0$. For the simple law and $u_N=1.144$ this gives 1.354–1.560 across angles. The literal C3PO equation evaluated at the same input magnitude gives an acceleration ratio no higher than 0.78246 as $v\to 0$. Pflamm-Altenburg's corresponding **physical** field is $1.785a_0$, not $1.144a_0$. This is a limiting benchmark, not permission to use the point-mass asymptote as a two-body force throughout the transition region.

## Follow-up: the projected-separation likelihood is far wider than its 5% floor

The same pinned release makes a separate, measurable error in both the main and supplementary gravity fits. It uses uncertainty in the distance **from Earth to the pair** as uncertainty in the distance **across the pair on the sky**. It does not multiply that uncertainty by the pair's angular separation.

In [the released data preparation](https://github.com/seratsaad/wb3d-mond/blob/677a87b522ea9ff2319b1ee195c74625bcc3dd90/mond_analysis.py), the measured projected separation is approximately \(s=\theta\bar d\), with \(\theta\) in radians and \(\bar d\) the arithmetic mean of the two inverse-parallax distances. Thus the first-order parallax contribution to the uncertainty of \(s\) is \(\theta\sigma_{\bar d}\), not \(\sigma_{\bar d}\). The exact pinned [data-prep lines 130–156](https://github.com/seratsaad/wb3d-mond/blob/677a87b522ea9ff2319b1ee195c74625bcc3dd90/mond_analysis.py#L130-L156) instead set `r_err` to the greater of \(0.05s\) and \(\sigma_{\bar d}\). That value enters the projected-separation likelihood in [the main](https://github.com/seratsaad/wb3d-mond/blob/677a87b522ea9ff2319b1ee195c74625bcc3dd90/mond_analysis.py#L411-L416) and [supplementary](https://github.com/seratsaad/wb3d-mond/blob/677a87b522ea9ff2319b1ee195c74625bcc3dd90/mond_analysis.py#L592-L600) fits. [The paper describes the observable and floor in Table 1](https://arxiv.org/html/2512.19652v3#S4.T1).

| Across 57 retained input rows | Minimum | Median | Maximum |
|---|---:|---:|---:|
| Released separation standard deviation ÷ measured separation | 1.67 | 17.85 | 221.61 |
| Released standard deviation ÷ standard deviation after propagating the angle and keeping the floor | 33.38 | 356.98 | 4,432.20 |

On these rows, the properly propagated parallax-only uncertainty is at most **0.36%** of the projected separation. Even adding all the first-order standard-error contributions from parallax and [Gaia's angular errors](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html) in absolute value, so the bound does not require them to be uncorrelated, gives at most **0.51%**. The retained 5% floor therefore controls every row in this check. The exact spherical angle and the released small-angle separation agree to better than 0.000006% here. The 57 are fit-input **rows**, not a claim of 57 independent systems.

For scale: holding all else fixed, predicting twice the measured separation loses a median **0.00157** log-likelihood units in the released separation term. It would lose **200** units at the 5% width. This calculation isolates one likelihood term. The code still uses the measured separation when centering its prior on orbital size, so the measured separation has **not** vanished from the model. We did not fit the posterior, verify which software produced the published chains, or infer whether the corrections favor either gravity model.

### Replay the separation check

```sh
base=https://raw.githubusercontent.com/seratsaad/wb3d-mond/677a87b522ea9ff2319b1ee195c74625bcc3dd90
curl -fsSLo mond_analysis.py "$base/mond_analysis.py"
curl -fsSLo c3po_wide_binaries.csv "$base/data/c3po_wide_binaries.csv"
python3 check-separation.py mond_analysis.py c3po_wide_binaries.csv
node benchmark-separation.mjs c3po_wide_binaries.csv
```

The Python replay uses NumPy and pandas, verifies both upstream hashes, and executes only the pinned data-preparation functions. It checks an independent spherical-angle propagation. The dependency-free Node replay predicts the same ratios from scratch with a haversine angle, numerical derivatives, and a separate implementation of the published sample cut. No upstream code or data are redistributed.

## Reproduce

Run `python3 check.py` for a scalar/vector comparison, an exact rational example, and a sharpness witness. To also run the two acceleration functions taken directly from the pinned upstream Python file without importing its inference environment:

```sh
curl -fsSLo mond_analysis.py https://raw.githubusercontent.com/seratsaad/wb3d-mond/677a87b522ea9ff2319b1ee195c74625bcc3dd90/mond_analysis.py
python3 check.py --upstream mond_analysis.py
```

Run `node benchmark.mjs` to replay the fixed-field checks.

The Python script checks the file checksum, extracts only the two equation functions, and evaluates them alongside an independently written vector calculation. No telescope data, third-party code or figures are redistributed here.

**Scope.** This does not identify the exact inputs or implementation from which the journal’s posterior was made, nor quantify what a refit with a physically valid force law would show. It does not decide whether MOND is true, invalidate other gravity tests, or revise the paper’s separate effective-gravity-factor test. The orbital-speed bound holds for the model’s **orbital** component at fixed parameters, not for every line-of-sight velocity after projection and systemic motion. It is separate from the [UVES measurement discrepancies](../uves-wide-binary-velocity-audit/). The next empirical check is a baseline-reproduced fit with a verified external-field prescription. The main equation result does not depend on that fit.

Original AI-assisted Research1 audit. Not peer reviewed or an official correction.
