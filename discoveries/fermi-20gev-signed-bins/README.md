# Were all energy bins used to fit dark matter to the 20 GeV excess?

**The extended spectrum looks materially less like a standalone dark-matter signal when the negative fitted bins are retained. This does not make the 20 GeV feature disappear.**

The Milky Way has more gamma rays near 20 GeV than several descriptions of the foreground predict. Stenhouse, Ghag and Deppisch’s [November 30 reanalysis](https://arxiv.org/html/2607.08552v2) fitted a freely signed halo coefficient in each energy bin, then compared the spectrum to nonnegative annihilation predictions. Their favored foreground alternatives include models of giant gamma-ray bubbles near the Galactic center. This audit studies the difference between the halo coefficients they measured and the bins they used for the subsequent spectral fit.

## What changed

The two Lorimer baseline rows in [Table 4](https://arxiv.org/html/2607.08552v2#A1) each have 13 measured energy bins and are marked full and comparable in [DM_FITS.json](https://github.com/trinitystenhouse/Totani-Reanalysis/blob/9a854153f6b27dc1c7c64ddbbd745321a47dd44e/Totani_reanalysis/robustness/envelope/DM_FITS.json). The photon model fits use 12 and 11, respectively. The code [selects only positive fitted fluxes](https://github.com/trinitystenhouse/Totani-Reanalysis/blob/9a854153f6b27dc1c7c64ddbbd745321a47dd44e/Totani_reanalysis/robustness/envelope/dm_fits.py#L145-L156); the [full/comparable flag](https://github.com/trinitystenhouse/Totani-Reanalysis/blob/9a854153f6b27dc1c7c64ddbbd745321a47dd44e/Totani_reanalysis/robustness/envelope/dm_fits.py#L405-L416) uses the number available before that filter. The 1.51 GeV bin is omitted in both rows, and the published Cholis–Hu–Zhong (CHZ) template row also omits the nearly zero 814 GeV bin. The 1.51 GeV medians are negative by 10.40 and 4.13 times their respective reported half-widths.

A negative coefficient is not negative light. It means that for this template and bin, subtracting its shape fits those data better than adding it. For a nonnegative prediction g and a negative measured fit y, the squared residual (g − y)²/s² is at least y²/s², even if particle mass and normalization are reoptimized. The bound does not depend on a positive bin-by-bin conversion from region-mean intensity to intensity at the Galactic poles. The public percentiles give floors of **108.20** and **17.07** in the diagonal squared-error diagnostic for retaining these omitted bins. Applied to the archived positive-only minima, if the same per-bin summaries are used throughout, the CHZ fit cannot stay at 17.89 for bottom quarks or 15.64 for W bosons: the corresponding lower bounds are 34.96 and 32.70.

## Separate refit using the released spectrum

We recovered the coefficient-to-intensity conversion in each bin from the public [baseline coefficient table](https://github.com/trinitystenhouse/Totani-Reanalysis/blob/9a854153f6b27dc1c7c64ddbbd745321a47dd44e/Totani_reanalysis/robustness/bubble_interior/BINT_report.json) and [region spectra](https://github.com/trinitystenhouse/Totani-Reanalysis/blob/9a854153f6b27dc1c7c64ddbbd745321a47dd44e/Totani_reanalysis/robustness/envelope/ENVELOPE.json). All three percentiles give the same conversion. We used the authors’ PPPC spectra, mass grid and pole normalization, and compared selections on the **same recovered input**. The spectrum report can use percentiles from cleaned chains, while the archived fit reads the stored percentiles directly. The positive-only refit is close, not identical, to the published table; the inputs to the archived fit were not available bin-by-bin in these reports.

| Foreground and channel | Positive bins only | All signed bins | Fixed cut: ≥5.6 GeV |
|---|---:|---:|---:|
| Baseline, bottom quarks | 80.38 (12 bins) | 341.36 (13) | 30.63 (10) |
| Baseline, W bosons | 80.10 (12) | 329.50 (13) | 15.34 (10) |
| CHZ bubbles, bottom quarks | 17.45 (11) | 63.87 (13) | 12.21 (10) |
| CHZ bubbles, W bosons | 15.15 (11) | 60.09 (13) | 8.84 (10) |

Entries are minimized squared-error sums, not likelihood ratios or detection significances. The fixed energy cut is a sensitivity check, not a newly optimized or validated search. Its relatively good fits reinforce that the disagreement concerns the **full** spectrum and could reflect low-energy foreground mismatch. It does not identify the origin of the high-energy feature or select a particle mass.

As a separate cross-check, 2 of 50 released foreground-only scores reach the observed likelihood gain using the authors’ bubbles, and 25 of 50 do so in the CHZ-bubble fitter. The corresponding add-one ranks are 0.059 and 0.510. Since these foreground simulations were fitted and selected using the data, the ranks are descriptive, not calibrated probabilities for dark matter.

## Replay

- `python audit.py` downloads three checksum-pinned public JSON reports. `--upstream /path/to/checkout` uses a local checkout instead.
- `python refit.py /path/to/checkout` runs the independent diagonal spectral scan with Python and NumPy. It verifies the inputs before running. The checkout is [Totani-Reanalysis at 9a85415](https://github.com/trinitystenhouse/Totani-Reanalysis/tree/9a854153f6b27dc1c7c64ddbbd745321a47dd44e).
- [Arithmetic output](results.txt) and [refit output for three foregrounds](refit_baseline.json). No photon maps or original chains are redistributed.
- This is a Research1 reproducibility audit. It does not refit the photon maps, determine the foreground, or replace the paper’s likelihood analysis. Derived from public data, with AI assistance; not externally peer reviewed.
