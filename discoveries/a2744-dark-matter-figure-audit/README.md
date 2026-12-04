# Does the Abell 2744 dark-matter plot support its 95% headline?

**The visible curves give about 5.31%, not the 4.7% printed on Figure 4.** The shaded region itself gives about 5.27%. This is a mismatch between the plotted comparison and its label, not a reanalysis of the telescope data or a demonstration that the authors' underlying calculation is wrong.

Harvey et al. applied a machine-learning model to JWST images of Abell 2744, a galaxy cluster formed by merging groups. Higher model scores look more like simulations in which dark-matter particles can scatter off each other. The important comparison isn't whether the model score is 0.70, but **how often simulations without self-interactions reach a score that high**.

## What the published figure shows

The paper's abstract and Section 5 describe a one-tailed comparison above 95% confidence. The graphic labels the tail as 4.7% (1.68σ). Integrating the displayed vector paths from the observation line to the right edge, then dividing by the full visible curve area, gives:

| Displayed collisionless comparison | Tail above the marked observation |
| --- | ---: |
| BAHAMAS | 5.54% |
| DARKSKIES | 6.84% |
| FLAMINGO | 6.19% |
| TNG-Cluster | 2.64% |
| Black marginal curve | **5.31%** |
| Equal weights across the four displayed suites | 5.30% |

The plotted pooled tail corresponds to about **1.62σ** on a one-sided normal scale. Dropping one suite at a time from the equal-weight reconstruction gives **4.79% to 6.19%**. This is a sensitivity check, not a recommendation to select or drop a simulator.

**The positive cross-section estimate also leans on extrapolation.** The preprint explicitly says simulations only calibrated the response up to 1 cm²/g. About **64% of the area under the displayed Figure 8 curve**, measured on its log-cross-section axis and within the displayed range, is above that limit. This quantifies the authors' own extrapolation caveat; it is not a new posterior or a claim about a different choice of measure.

## Replay and limits

Source: [Harvey et al., arXiv:2612.00145v1](https://arxiv.org/abs/2612.00145v1), Figures 4 and 8 and §§5, 5.2. The replay downloads the versioned typesetting bundle from arXiv and verifies the two figure hashes. It redistributes neither figure.

```sh
python -m pip install -r requirements.txt
python replay.py
```

For an offline replay, pass the downloaded arXiv source archive as the only argument. One implementation reads paths via MuPDF and integrates segments by clipping trapezoids. The other reads the original PDF drawing instructions with pypdf and integrates by polygon clipping and the shoelace formula. The two implementations agree on the Figure 4 fractions within 0.000012 percentage points. [Numerical output](results.json) is included.

The comparison is conditional on the plotted model outputs and the visible domains. The public typesetting bundle does not contain per-halo score rows, weights, scores for each orientation/noise realization, or the code used to compute the 4.7% annotation. An empirical tail from the raw samples, a kernel bandwidth choice, or integration over a different domain could differ from the printed smooth curve; this replay does not settle which explains the label. It does not independently test the train–test split, map construction, mass weighting, or cluster selection. Neither 4.7% nor 5.31% by itself establishes that dark matter scatters.
