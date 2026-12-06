# Most of the plotted FRB-only dark-energy posterior needs emulator extrapolation

In the first simultaneous matter-density and dark-energy fit using localized fast radio bursts as its only astronomical likelihood, **at least 58.37% of the displayed flat-`w`CDM posterior weight is outside the published training box of its matter-power emulator**. That is a lower bound from the plotted, binned marginals, not an estimated exact fraction of the underlying chain. No assumption about the correlation between the two fitted quantities, or about the location of samples inside a displayed bin, is needed. The authors already warn that their broad posteriors extend beyond the training domain. This readback quantifies a minimum size for that caveat.

This is not a new dark-energy fit. It does not say the interpolator fails beyond its box, show where the dark-energy estimate shifts in a validated rerun, or contradict the paper's finding that a cosmological constant is consistent with the FRB data.

## Inputs and result

- Wang et al., [arXiv:2611.25312v1](https://arxiv.org/abs/2611.25312v1), Figure 5 (Appendix B), red histograms, flat `w`CDM. The FRB likelihood uses 125 bursts, a stated nucleosynthesis prior on physical baryon density, and a cosmic-dispersion scatter calculation based on the GokuNEmu nonlinear matter-power emulator.
- Yang et al., [GokuNEmu Table 1](https://arxiv.org/html/2507.07177v2#S2.T1): the wide box spans `0.60 ≤ h ≤ 0.76` and `0.040 ≤ Ωb ≤ 0.055`. Its training ranges for `Ωm` and `w0` are `[0.22, 0.40]` and `[-1.30, 0.25]`. These also match the published [GokuNEmu 0.2.1 package](https://pypi.org/project/GokuNEmu/0.2.1/). This is the calibrated box, not a software rejection rule.
- Figure 5 plots physical baryon density `ωb = Ωb h²` and `H0 = 100h`. Treating the displayed `ωb` as `Ωb` would give a spurious result. Using the correct conversion, the two plotted marginals alone give a minimum of **58.3766%** outside, by both vector readers. The `H0` histogram alone gives at least **44.025%**; `Ωm` and `w` alone give at least **36.16%** and **9.89%**, respectively. These percentages overlap and must not be added.

## A one-line certificate

In the plotted marginals, at least 51.0048% have `H0 ≤ 62.10`, and at most 0.12745% have `ωb ≤ 0.055 × 0.621² = 0.021210255`. A draw in that low-`H0` group with larger `ωb` necessarily has `Ωb > 0.055`. Another disjoint 7.4993% are in bins lying entirely above `H0 = 76`. So the displayed out-of-box mass is at least `51.0048 − 0.12745 + 7.4993 ≈ 58.3766%`, even if the exceptional low-`ωb` samples match low `H0` as favorably as possible. Percentages come from complete bins only (including a straddling bin when upper-bounding an exception), not uniform interpolation.

For a cross-check, a transportation LP assigns the two sets of bin weights to pairs of bins with all possible correlations. It counts a bin pair as potentially valid if **any** point in its rectangle meets **both** training-range restrictions, and then seeks the assignment with the smallest possible invalid mass. The optimum agrees with the explicit certificate. The PDF and SVG geometry recover the same result to within 0.00001 percentage point.

## Reproduce

Download the originating figure from each format; the script reads their native vector paths separately, calibrates axes from the published ticks, and compares bin weights. No third-party files are bundled.

```sh
curl -fL https://arxiv.org/pdf/2611.25312v1 -o frb.pdf
curl -fL https://arxiv.org/html/2611.25312v1/2611.25312v1/Figure7_corner.svg -o corner.svg
python -m pip install numpy scipy lxml pymupdf
python replay.py
```

Expected source SHA-256: PDF `b2ea8dc2a9d72e3a19bc1d0d05588efc4838170f8a6cfa9bf173c2e6cf9663d3`; SVG `6a64b3503cb643490c4ebba034eb70a4b4ebde7bccb8eae7ff6e2d8bdd57a573`. Compare with [the recorded output](replay.txt). The plot is a summary, not the chain: exact out-of-box weight, posterior shifts, and recovery under a strict in-box likelihood need released samples or a new fit. This computation was AI-assisted and has not undergone external peer review.
