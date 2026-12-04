# Can a dark-matter mass calibration fix the galaxy-profile discrepancy?

**Not if it changes the mass by the same factor at every radius.** In the published sample of 136 nearby galaxies, 89 have a best-fit dark-matter profile flatter than the lower 16th-percentile edge of TNG100 at the same stellar mass. **62 of 136 still do** when we give every galaxy the most favorable combination of stellar mass and profile slope within its published ranges.

A flatter profile means less dark matter near the center **relative to** the amount farther out. This particular test compares the mass inside 5 kpc with the mass inside 20 kpc. Multiplying both masses by the same factor leaves that ratio unchanged, even if each galaxy gets a different factor. It would take a correction that changes the inner mass differently from the outer mass, or changes the comparison with simulations.

| TNG100 comparison at fixed stellar mass | Best-fit values | Most favorable values within the published ranges |
| --- | ---: | ---: |
| Flatter than the median | 101 of 136 | 73 of 136 |
| Flatter than the 16th-percentile edge | 89 of 136 | 62 of 136 |

For the 62 galaxies still below that edge, the median minimum correction would increase the **inner-to-outer mass ratio by 45%**, even after the favorable range choices. Alternatively, adding the same +0.353 to every measured slope's favorable upper value would reduce the count below the edge to 21 of 136. That's a sensitivity calculation, not a proposed correction. The companion [TNG50 validation paper](https://arxiv.org/abs/2606.14271v3) reports differences of 0.05–0.07 between the medians of recovered and true slopes at these radii for two viewing orientations. Those differences are not per-galaxy error bounds and do not establish how large biases could be in real galaxies.

## What was checked

- Used all 136 rows of [Lei et al., Nature Astronomy, Supplementary Data 1](https://www.nature.com/articles/s41550-026-03017-y#MOESM3). All 136 best-fit slopes agree within rounding with `3 − log(M20/M5) / log(4)`, using the released enclosed masses.
- Recovered the central simulation curves and lower band edges directly from the vector figure in [the authors' versioned manuscript](https://arxiv.org/abs/2609.16740v1). Used linear interpolation between its plotted knots. Two PDF parsers give identical row-level decisions.
- For each galaxy, took its highest tabulated slope and the lowest point of the simulated curve over its tabulated stellar-mass range. Added a rounding allowance to both observed coordinates. This lets slope and mass move independently, even if the most favorable combination was never produced by a single fit. No simulation curve was extrapolated.
- The size of the discrepancy depends on the simulation. Among 78 galaxies with mass ranges entirely covered by all four cold-dark-matter curves, 20 remain below all four lower edges. Adding the two plotted self-interacting models leaves 19 of those 78 below every edge. These are comparisons with specific runs, not tests of every version of either theory.

The calculation reuses dynamical estimates rather than fitting or observing the galaxies again. Their reported ranges are not hard physical bounds, the simulation bands are not universal, and the sample was selected for usable hydrogen spectra and stellar kinematics. A radius-dependent error in stellar mass, gas modelling or dynamics remains possible. The audit does not determine the cause of the mismatch, show whether it applies to every galaxy population, or identify what dark matter is.

## Replay

```sh
python -m pip install -r requirements.txt
python replay.py
```

The script downloads the public supplement and versioned vector figure, verifies their SHA-256 hashes, and compares two independent PDF parsers. For offline replay, pass the original supplement TXT and the original `figure/gamma_DM.pdf` from the authors' arXiv source bundle. No source figure or table is redistributed. See [the numerical output](results.json).

AI-assisted reproducibility note; the audit has not been externally peer reviewed.
