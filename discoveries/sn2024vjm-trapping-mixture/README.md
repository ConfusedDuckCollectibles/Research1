# How much of SN 2024vjm's light can come from fast-leaking material?

**Result:** In a radioactive-deposition model that allows any nonnegative mixture of trapping times, the released central light-curve and Webb values leave less than **0.60%** of the day-56 luminosity attributable to components with escape times of 45 days or less. That bound rises to **17.72%** when the early energy-to-light ratio and Webb-to-day-56 ratio are allowed to rise by 5% and 10%, respectively. Neither figure is a measured fraction or a statistical confidence limit.

A supernova can have a wide range of gamma-ray columns rather than one trapping time. [Zimmerman et al.](https://doi.org/10.1038/s41550-026-03024-z) fitted a long effective escape time to SN 2024vjm. We asked whether that inference might conceal a large fast-leaking component of the kind that powers ordinary Type Ia events. In this model the two luminosity anchors alone permit a 45-day component supplying about 64% of the day-56 light if combined with a 110-day component. But that mixture overshoots the reconstructed early time-weighted energy by about 30%. Including the energy constraint is what excludes large fast-leaking fractions at the central inputs, not estimating the width of a one-parameter fit.

## Inputs and model

- [Author code at e9e9765](https://github.com/erezimm/SN2024vjm/tree/e9e9765bbddfb2a8aad268037c8db824c3f61e1c): `bolometric_lightcurve.py` generates a multiband curve at 10,000 interpolated times. The released script ends at day **56**, which is the date used here even though the [preprint text](https://arxiv.org/abs/2602.09096) describes an approximately day-57 endpoint. The replay gives day-56 luminosity 2.58649e40 erg/s. The early moment is the trapezoidal integral of time times this luminosity from explosion through that endpoint.
- [Figure 3 script](https://github.com/erezimm/SN2024vjm/blob/e9e9765bbddfb2a8aad268037c8db824c3f61e1c/scripts/fig3_Thermo_figure.py): the plotted Webb input is 1.45e39 erg/s at MJD 60766.3396, about day 200.76 on the companion code's clock. We use that released aggregate value; we did not re-integrate or recalibrate the spectrum. For the late spectrum and physical interpretation, see [Baron et al.](https://doi.org/10.3847/2041-8213/ae99c9).
- Each component follows the same deposition prescription as the companion Katz calculation: the Ni/Co gamma term multiplied by `1 - exp(-(s/t)^2)`, plus a fully deposited positron term. We allow any nonnegative distribution of escape times `s`, not only discrete mixtures, and take the time-weighted energy relation at the final early epoch as given by the model. See [Katz et al.](https://arxiv.org/abs/1301.6766) and [Sharon and Kushnir](https://arxiv.org/abs/2004.07244) for the energy relation and its application.

## How the check works

Write `Q_s(t)` for a component's deposition per unit nickel mass, `T=56` and `W=200.7596`. For one component let

`x(s) = integral_0^T [t Q_s(t)] dt / (1000 Q_s(T))`

`y(s) = Q_s(W) / Q_s(T)`.

Weight the components by their shares of the day-56 luminosity. Then their mean x and y must match the reported curve and anchor ratios: 2.6427260227 and 0.0560606240. Bound the low-trapping fraction by finding a line in x and y that lies above 1 for `s <= 45` and above 0 for larger s. Taking the weighted average proves the bound without having to choose the number of components. The checking scripts partition s into 0.01-day cells, plus the entire tail from 450 days to infinity. Each numerator is bounded below by its value on the left, and the positive denominator above by its value on the right. Within the integration, the gamma deposition is decreasing with t, so its right-endpoint sum with exact time weights is a lower bound. The C++ checker independently bounds even the positron integral using endpoints.

| Allowed upward change in x, y | Upper bound on mixed-in day-56 light from s ≤45 d |
| --- | ---: |
| 0%, 0% | 0.60% |
| 5%, 10% | 17.72% |
| 10%, 20% | 32.55% |

The central answer is an upper bound, not evidence for zero. For example, a two-component central-input solution with times 45 and about 83.66 days uses nickel masses approximately 0.0000293 and 0.003288 solar masses, respectively, for a fast-leaking day-56 contribution of about 0.49%.

## Replay

Run the author's `scripts/bolometric_lightcurve.py` at the commit above to generate `outputs/bolometric/bolometric_lightcurve_faraway_60565.58.txt`. This replay used Python 3.12, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, scikit-learn 1.8.0, astropy 8.0.3, extinction 0.4.10, and SNeSCOPE at [ef6d82a](https://github.com/idoirani/shock_cooling/tree/ef6d82aeed2e176dbac61d59640246c1fc5b26ff). Only new analysis code is redistributed here. Tiny differences in interpolation or library versions can shift the last decimals.

```sh
python check.py /path/to/bolometric_lightcurve_faraway_60565.58.txt
c++ -O3 -std=c++17 verify.cpp -o verify
./verify /path/to/bolometric_lightcurve_faraway_60565.58.txt
```

This conditions on treating the reported finite-band Webb measurement as the late bolometric anchor, the unmodified energy relation, and the specified decay physics. The allowances are illustrative, not a joint error region. A nonzero stored-radiation term adds to the deposition energy needed to explain the observed early integral, which is one reason to test a larger x. In particular, residual stored energy, time-dependent reprocessing, missed flux, or an additional non-radioactive power source need separate modeling and are not ruled out by this check. The fit cannot determine how much nickel sits in a bound remnant or which stellar system exploded. This independent public-data reanalysis has not been peer reviewed.
