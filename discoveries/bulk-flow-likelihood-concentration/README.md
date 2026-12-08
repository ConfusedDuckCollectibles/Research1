# How many simulated observers drive the local bulk-flow result?

**Two simulated observers carry 84.6% of the weight, despite 1,000 profiles
being retained.** The effective sample size is **2.71** under the paper's
stated likelihood. This limits how confidently its weighted curves identify
the matter outside our local region as the cause of the observed pattern. It
does not show that the measured flow is wrong or that the proposed explanation
is false.

## What was checked

[Duangchan, Valade and Libeskind, arXiv:2612.07462v1](https://arxiv.org/abs/2612.07462v1)
compare an observed local bulk-flow profile to a large simulation. They
retain the 1,000 simulated observers that best match the measured profile,
then use probability weights to describe how those observers' motions line
up with the gravitational pull from surrounding matter (Eqs. 2–3 and
13–14; Figs. 1–4).

The paper reports a strong but imperfect best match. We asked a different
question: **how evenly is the evidence in the weighted sample
distributed?** We recovered the nine observed values and error bars, and the
corresponding nine predicted values for each of the 1,000 curves in Figure 1's
D26 panel. These are vector paths, not pixels read by eye. One implementation
reads the original Matplotlib PDF's content operators and graphics states.
The other extracts the paths from the assembled paper PDF with a different
parser. They recover the same likelihood weights to the precision shown
below. The two files render the same underlying simulation, not independent
simulations.

| Raw likelihood result | Value |
| --- | ---: |
| Retained trajectories | 1,000 |
| Minimum chi-square | 17.0793 |
| Largest normalized weight | 47.47% |
| Top two combined weight | 84.56% |
| Top three combined weight | 90.43% |
| Top ten combined weight | 98.78% |
| Effective sample size, 1 / sum(weight²) | 2.7115 |

The error bars and simulated curves recover the display opacity as
`10 × 1.4^(-chi_square/2)`, to within (3.1 × 10^{-8}) in the native figure.
That display scaling makes faint lines visible; it is not the likelihood
used for the table. We recompute the documented statistical weight
`exp(-chi_square/2)` from the velocities and normalize it. The fitted
minimum agrees with the paper's reported value of about 17. Assuming the
retained paths are the 1,000 best matches as specified in Eq. 14, the
other 99,000 observers together could have added no more than about
(3.8 × 10^{-8}) of the retained weight. Simply undoing the cutoff
would not make this weighted sample large.

At the observed peak radius of 140 Mpc/h, the measurement is 373.5 ± 27.6
km/s. The two dominant simulated observers give 289.8 and 303.0 km/s,
respectively. Their weights are high relative to the other simulations,
not because either profile matches that peak closely.

## Why it matters

A central range from weights as concentrated as those of fewer
than three evenly weighted observations need not describe a stable ensemble feature. As a
concrete illustration, the entire weight outside the two dominant paths
is 15.44%; for a noninterpolated weighted 16th/84th percentile, the central
interval must therefore have those two paths at its endpoints, regardless
of how the remaining paths are ordered. The paper does not specify a
quantile interpolation convention, so this is a mathematical illustration,
not a claim to have recovered the identities behind a particular band.

A larger independent simulation ensemble, or targeted rare-event sampling
with validated reweighting, could test whether that angular or mass pattern
persists. The result here is about the precision of the **weighted
environment interpretation**, not the paper's separate global fit statistic,
the reality of any named mass structure, or the validity of ΛCDM. The audit
also assumes the paper's published treatment of correlations between radial
measurement bins.

## Reproduce

Requires Python with `numpy`, `pypdf`, and `PyMuPDF`, plus `curl` and
`tar`. Run `bash reproduce.sh`. It downloads the public, version-pinned
source and paper, checks their hashes, and compares both extraction methods
against [the recorded result](results.json). This folder does not redistribute
the figures or the simulation profiles.

Research1 reproducibility note, 2026-12-08. AI-assisted analysis and code;
not externally peer reviewed.
