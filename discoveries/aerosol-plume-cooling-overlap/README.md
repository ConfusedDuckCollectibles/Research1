# When does aerosol-plume cooling double the modeled effect?

In [Hernandez, Mayer & Glassmeier (2026), arXiv:2612.06265v1](https://arxiv.org/abs/2612.06265v1), concentrated aerosol plumes prolong the reflective stage in simulated marine clouds. **We reproduce the high contribution under the paper's assumptions. The satellite marginal plume fraction alone does not determine that contribution.** The crucial quantity is the overlap between plume exposure and cloud trajectories susceptible to the modeled transition.

## What the published figure and equation imply

Two pixel readbacks of the black three-deck mean in Figure 3 use the embedded high-resolution image and an independent whole-page render. Only 4 of 21 plotted longitude-bin means exceed 3%. The five closest bins average about **3.18%**, consistent with using 3% as a near-coast scenario. Equal weight across all 21 bins gives about **2.16%**. Neither averaging convention is an observation-weighted estimate of the fraction of susceptible clouds.

Holding the paper's radiation scale, modeled plume response (0.24), susceptible-trajectory fraction (1/3), and background cooling (~0.04 W/m²) fixed, Equation 2 gives:

| Exposure input | Added cooling magnitude | Background plus plume / background |
|---|---:|---:|
| Paper: 3% | 0.05174 W/m² | 2.294× |
| Five nearest bins, equal weights | 0.05477–0.05492 W/m² | 2.369–2.373× |
| All 21 bins, equal weights | 0.03721–0.03737 W/m² | 1.930–1.934× |

The small ranges reflect readback methods, not observation uncertainty. Allowing the printed 0.04 and 0.24 to vary within their last-digit rounding intervals gives **1.81–2.09×** for the all-bin scenario; this is not a statistical interval. The break-even plume fraction under the product rule and central inputs is **2.319%**.

## An identification limit, not a lower global forcing estimate

Let P be plume exposure and D the susceptible control-trajectory category. With the same constant response assigned to every joint case, the extra cooling is
`(400 × 0.7 × 0.077) × 0.24 × Pr(P and D)`.
Equation 2's product is valid if the 3% is the plume fraction *within* D, or if exposure is independent of D. The coastal cloud-gap retrieval is not a direct measurement of either the joint or conditional probability. Calling the plume classifier conservative about weak plumes does not, by itself, supply the missing conditioning.

If 3% and one-third are supplied only as marginals, their overlap can range from 0 to 3%. Both endpoints admit valid two-by-two tables, so the extra cooling is compatible with **0 to 0.15523 W/m²** under the fixed-response model. These are structural bounds, not a real-world forcing confidence interval. The plume term matches the background term when approximately **25.8% of plume exposures** occur among susceptible control trajectories; the product rule sets this share to one-third.

This audit does not test the cloud dynamics, assert that equal weight is geographically correct, estimate the unobserved overlap, or refit climate forcing. The 3% model scenario itself is reproduced. An observed or trajectory-linked conditional exposure estimate would narrow the ambiguity.

## Replay

Download v1 of the [preprint PDF](https://arxiv.org/pdf/2612.06265v1), SHA-256 `b2f0b4153150e305e10d8e9a79e16ad184a9ff5b536364b27b31e79e8acf7406`. Run `python replay.py paper.pdf` with Pillow and Poppler installed. The two plot readbacks agree within 0.09 percentage points at every bin; the replay also checks threshold sensitivity and both extremizing joint tables exactly. No satellite files or images are redistributed here.
