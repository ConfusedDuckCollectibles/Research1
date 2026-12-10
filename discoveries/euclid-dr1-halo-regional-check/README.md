# Euclid DR1: a regional check on late-type galaxy halos

**The published numbers do not support the accompanying sentence about the north–south check for late-type galaxies.** As printed, the north–south difference is more than four times its stated uncertainty. The corresponding check for early-type galaxies is consistent with zero.

| Galaxy sample | Reported north minus south, `f_h` | Difference ÷ stated uncertainty | Nominal two-sided Gaussian p |
| --- | ---: | ---: | ---: |
| Early-type | +0.015 ± 0.035 | 0.43 | 0.668 |
| Late-type | +0.430 ± 0.102 | 4.22 | 0.0000249 |

In the [Euclid Collaboration’s preprint, §5.2](https://arxiv.org/html/2612.06413v1), the authors report these two differences and then describe them as consistent within their uncertainties. The numbers and sentence are also in the [versioned PDF, §5.2, PDF page 12](https://arxiv.org/pdf/2612.06413v1#page=12). The parameter `f_h` describes how much of the projected halo flattening lines up with the host galaxy’s visible shape. It does not measure a halo’s shape independently of that alignment.

### What follows from the printed numbers

- If the late-type uncertainty is a standard error, its nominal 95% interval is **+0.230 to +0.630**, excluding zero. If both late-type numbers were rounded to the nearest 0.001, even the least significant pair gives at least 4.19 standard errors. These are local checks, not a correction for the number of diagnostics the team performed.
- A single common additive north–south shift in `f_h` would give the same difference for both samples. Instead the late-type difference minus the early-type difference is **+0.415**. Even allowing any cross-sample error correlation, the standard error of their difference is at most **0.137** (the sum of the two reported errors), giving at least **3.03** nominal standard errors. This uses the reported errors as complete and does not exclude effects that differ by galaxy type.
- The paper already calls its pooled late-type result tentative and reports that it shrinks when the lowest-redshift lenses are excluded. The printed split is a separate reason to leave late-type regional robustness unresolved. It does **not** undo the paper’s main early-type detection, show a physical north–south difference, or identify which number or sentence needs correcting.

### Reproduce

Run `python3 check.py` (standard library only). The script takes the four reported numbers as inputs. It checks the arithmetic; it does not reprocess Euclid’s galaxy catalogues. A physical or calibration interpretation would need per-region estimates, their covariance, and a replay with matched lens selections. This note is not peer reviewed. It was prepared with AI assistance.
