# The Little Red Dots visibility cutoff depends on a missing AB magnitude term

**Result.** The model in Pacucci & Loeb (2025) does not establish that a representative, one-percentile-spin Little Red Dot with rest-UV absolute magnitude −19 falls below its stated JWST brightness threshold at redshift 8. Its original Figure 4 matches the printed conversion that omits the standard AB redshift term. Once that term is included for a matched UV band, the same toy galaxy remains brighter than the assumed limit at that redshift, even with a simple point-spread blur. This is a correction to one physical justification of the cutoff, not a measurement of catalog completeness or a ruling on the low-spin origin of these objects.

## What was checked

The authors' [journal paper](https://doi.org/10.3847/2041-8213/ade871) gives a rest-frame UV absolute magnitude in Figure 1 and uses an absolute UV magnitude in Equation 9. Their Figure 4 compares a representative example at fixed mass and one-percentile spin to a point-source-derived mean surface brightness threshold of about 25.2 AB mag/arcsec². We extracted the blue vector path and the axis calibration from the journal PDF and separately from [arXiv v2](https://arxiv.org/pdf/2506.03244v2). The paths cross 25.2 at redshift 7.48. In both versions the path agrees within 0.03 mag at 12 checkpoints with Equations 3–5 and 9–10, using the cited illustrative parameters (halo mass 10¹¹ solar masses, one-percentile spin with median 0.05 and log dispersion 0.5, M_UV = −19). A nearly constant ~0.02 mag offset is immaterial here.

An AB magnitude compares flux **per unit frequency**. For an observed filter shifted to cover the same rest-frame band, the standard relation in [Hogg et al.](https://arxiv.org/abs/astro-ph/0210394) is m_AB = M_AB + 5 log₁₀(D_L / 10 pc) − 2.5 log₁₀(1+z). This follows independently by dividing bolometric flux dilution by the narrower observed frequency interval: f_ν = (1+z)L_ν/(4πD_L²) evaluated at the paired frequencies. The omitted term brightens the source by 2.386 mag at redshift 8, a factor of 9 in flux. The first calculation integrates the distance and then computes apparent flux and angular radius separately; the algebraic check eliminates distance using D_L = (1+z)² D_A, giving the same intrinsic surface brightness.

| Redshift | Journal Figure 4 | Replayed printed formula | Matched AB, source only | Matched AB, Gaussian blur |
|---:|---:|---:|---:|---:|
| 7.5 | 25.205 | 25.225 | 22.902 | 24.572 |
| 8 | 25.330 | 25.350 | 22.964 | 24.663 |
| 9 | 25.559 | 25.579 | 23.079 | 24.829 |

Smaller magnitudes mean brighter. The blur uses a Gaussian half-light radius of 0.07 arcsec, combined in quadrature with the source radius, and compares to 25.221, the threshold obtained from the paper's 29 AB point-source magnitude and same radius. At redshift 8 the model's angular size is about 0.036 arcsec, and its matched-band apparent magnitude is 28.19. If the physical radius is held at 300 pc instead, which is larger than the 177 pc from the specified spin model at that redshift, the corrected blurred surface brightness is 25.02, also brighter than 25.22 in this specific sensitivity model. A realistic filter- and profile-dependent detection test is not the same as this Gaussian calculation.

## What this does not show

The survey detects and classifies sources using multiple bands with finite depth, filter coverage and color cuts. The matched-filter calculation is a controlled check of a rest-UV brightness argument, not a synthetic JWST survey, and an apparent empirical cutoff may still occur. Real filters differ from a perfectly redshifted AB filter. Independent spectroscopic and photometric census work explicitly finds selection incompleteness; for example, [Hviding et al.](https://doi.org/10.1051/0004-6361/202555816) and [From the Cliff to Virgil](https://arxiv.org/abs/2512.15853). Pacucci & Loeb already describe the abundance correction as partly empirical. An empirical redshift curve can be refit after correcting its brightness variable: when the halo radius scales approximately as (1+z)⁻¹, the printed and corrected intrinsic brightness curves differ approximately by an affine rescaling, which a logistic model with free midpoint and slope can absorb. We do not claim the observed turnover disappears, or that either the low-spin or merger theory wins.

## Replay

With Python 3, SciPy, NumPy and PyMuPDF:

    python check.py
    python check_figure.py downloaded-paper.pdf

Obtain the PDF from the [publisher](https://iopscience.iop.org/article/10.3847/2041-8213/ade871/pdf) or [arXiv v2](https://arxiv.org/pdf/2506.03244v2). The vector extraction uses recorded SHA-256 hashes to guard against changed PDF page layouts, and no third-party PDF is stored here. The derived numeric extraction is in `results.txt`.

AI-assisted research audit, not externally peer reviewed. No independent observational remeasurement of the population was made.
