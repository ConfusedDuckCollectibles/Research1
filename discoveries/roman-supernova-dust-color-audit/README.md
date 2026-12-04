# Could changing supernova colors hide Roman's dust signal?

**A published simulation forecasts a 3.6-sigma signal from intergalactic dust. In its plotted data, a steady change in supernova color with redshift can mimic almost all of that signal.** If that one trend is allowed to vary freely, the expected separation falls to **0.71 sigma** for the largest dust model tested.

Astronomers use the brightness of Type Ia supernovae to help measure how the universe expands. Dust can make an explosion look redder and dimmer. [Peterson et al., arXiv:2611.33276 v1](https://arxiv.org/html/2611.33276v1#S5.SS2.SSS2) ask whether Roman could use the average color of supernovae at different redshifts to detect that dust. The authors explicitly flag the possibility that supernova colors themselves might change over time ([discussion](https://arxiv.org/html/2611.33276v1#S6)). This check measures how much of their plotted signal could be confused with that change.

## What the published figures say

We recovered the curves and error bars directly from the vector objects in the paper's source PDFs, not from screenshots. Figure 4 has 19 Roman bins from redshift 0.25 to 2.05. With only a constant color offset fitted, the published rounded chi-square values reproduce exactly.

| Roman comparison | Constant offset | Constant plus a free linear color trend |
| --- | ---: | ---: |
| Figure 4 simulated data vs. no dust, chi-square | 5.54 | 5.53 |
| Figure 4 simulated data vs. M10 maximum dust, chi-square | 18.27 | 5.18 |
| Expected maximum-dust vs. no-dust separation, in sigma units | 3.63 | **0.71** |
| Expected middle-dust vs. no-dust separation, in sigma units | 1.68 | 0.54 |

The first two rows use the particular noisy simulated data drawn in the figure. The last two rows instead use the difference between model curves and the plotted data errors. They show expected separation for this comparison, not a detection or a new p-value. An independent replay using a different PDF reader and weighted least squares reproduced these numbers. In the published DES comparison (Figure 2), introducing the same free slope changes the data-to-model comparison from chi-square 8.54 vs. 1.83 for five times maximum dust versus no dust to 1.73 vs. 1.79, respectively. This does not establish that such a large dust level is realistic or compatible with other measurements.

## How well would the color trend have to be known?

The linear trend that best mimics the Roman maximum-dust curve is **0.01262 in SALT color `c` per unit redshift**. It absorbs about 96% of the squared separation under the paper's diagonal-weight comparison. With an independent Gaussian constraint centered on zero intrinsic slope, this model comparison stays above 3 sigma only if the slope uncertainty is about **0.00248 per unit redshift or tighter**. For example, a width of 0.005 gives 2.18 sigma, and a width of 0.010 gives 1.39 sigma. These are conditional sensitivity thresholds, not measurements of supernova color evolution.

## Method and limits

Let `d` be the difference between two digitized model templates, `W` the diagonal inverse variances from the simulated data error bars, and `x` the redshifts. Remove the weighted mean from both `d` and `x`. The squared separation with a fixed slope is `D = d' W d`; for a Gaussian slope width `s` it is `D - (x' W d)^2 / (x' W x + 1/s^2)`. A free slope sets the prior precision to zero. This adds the same nuisance term and error model to both hypotheses. It does not rerun the simulator, refit individual light curves, use any new Roman observations, or model calibration or between-bin correlations. It does not rule out dust or more discriminating measurements, such as wavelength-dependent signals and comparisons with foreground structure. It specifically tests the leverage of Figure 4's mean-color-versus-redshift statistic.

## Replay

With Python 3.10+ and `pypdf` installed:

```sh
curl -fL https://arxiv.org/src/2611.33276v1 -o peterson-v1.tar.gz
python replay.py peterson-v1.tar.gz
```

An independent cross-check is also available: install `PyMuPDF` and `numpy`, then run `python verify_wls.py peterson-v1.tar.gz`. It uses a different PDF parser and orthogonal projection rather than the closed-form formula.

The primary script verifies the PDF hashes and checks the original rounded chi-square values before fitting anything new. The repository does not redistribute the source figures. AI-assisted reanalysis of published figures; independently replayed by two implementations, not externally peer reviewed.
