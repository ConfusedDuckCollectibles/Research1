# Earth's mercury sources: a Figure 3 reproducibility check

The reported mercury-isotope measurements from Ryugu and Bennu are not in dispute here. This note identifies a specific gap between a published simulation figure and the standard reading of the accompanying inputs. **A clearly isolated result in Figure 3a would occur with probability at most about one in a billion in 10,000 draws if the listed isotope spreads are interpreted as twice the standard deviation of the sampled normals.** The released measurements are not the Monte Carlo draws. The discrepancy does not by itself identify the sampling convention, give a revised mass fraction, or overturn a claim about Earth's origin.

## What was checked

In Moynier et al.'s [Nature article](https://doi.org/10.1038/s41586-026-11444-0), the red points in Figure 3a are labeled as all model results. The horizontal axis measures the non-carbonaceous (NC) fraction of mercury, not the NC fraction of Earth by mass. A red point near (0.863, +0.345) is well inside the plotting region. Two publisher-rendered rasters of the same plot put the *entire marker*, with an added pixel margin, at NC mercury fraction at least 0.85 and isotope output at least +0.32.

[Supplementary Table S8](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-026-11444-0/MediaObjects/41586_2026_11444_MOESM1_ESM.pdf) (printed page 17, PDF page 18) lists 10,000 iterations, NC/CC isotope means −0.25/+0.19 and widths 0.14/0.11 under its twice-standard-deviation heading. On a literal Gaussian reading, the standard deviations are 0.070 and 0.055. The check uses the isotope scale as plotted and a concentration-weighted two-endmember mixture. It gives a bound for that model, not a fit to unknown unpublished inputs.

## Calculation

Let x be the fraction of mercury from NC, and N and C the NC and carbonaceous (CC) isotope values. The output is xN + (1 − x)C. If neither source value exceeds its mean plus z standard deviations, then:

> xN + (1 − x)C ≤ x(−0.25 + 0.070z) + (1 − x)(0.19 + 0.055z).

For z = (0.32 + 0.184) / 0.06775 = 7.439114…, this expression equals 0.32 at x = 0.85 and decreases for larger x. Thus any point above the conservative threshold requires at least one source draw past its z-sigma upper tail. Over 10,000 draws for each source, a union bound gives 10,000 × erfc(z / √2) ≤ 1.014 × 10⁻⁹. This does not assume independence between draws, between sources, or between isotope draws and mixture weights. It assumes the plotted rows use the stated marginal normals without an additional isotope-based selection that changes those marginals. The table describes resampling the *concentrations* for its concentration criterion. A literal truncation of the isotope draws at the stated twice-SD limits would make this point impossible.

## What remains unresolved

The published wording may refer to a different convention, an additional component of isotope variability, or a different simulation run. The audit cannot tell which. It does not recompute Figure 3b or test the measurement data, and it does not establish that the approximately 10% mass estimate is wrong. The study itself notes dependence on the chosen endmembers. As an illustration, with fixed central isotope values and 6 ppb total mercury, 2%, 10% and 30% bulk CC mass fractions can each fit a zero isotope anomaly using concentrations within the table's allowed ranges. These are feasible mixtures, not equally plausible histories or revised confidence limits.

The most useful missing artifact is the exact draw table (or the original spreadsheet/run settings), particularly the isotope distribution widths and the width of the bulk-mass input distribution. [The cited Zenodo deposit](https://doi.org/10.5281/zenodo.24584081) contains the measurement workbook, not those draws. The published [peer review file](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-026-11444-0/MediaObjects/41586_2026_11444_MOESM2_ESM.pdf) already discusses sensitivity to bulk mercury abundance and endmember concentrations; the specific Figure 3 tail check is separate.

## Replay

Run `python check.py assets` with Python 3 and the `pillow`, `numpy` and `scipy` packages. It downloads and checksums the two source rasters and the table PDF if not already present. Open the checked PDF at page 18 to verify the transcribed isotope parameters. The source figures and PDF are not redistributed here. See [reference output](check.out). A [second implementation](crosscheck.py) uses manual tick coordinates, a separate pixel flood fill, and a slightly looser Gaussian tail bound; run it with the same assets directory. This is an independent, AI-assisted reproducibility note, not an externally peer-reviewed result.
