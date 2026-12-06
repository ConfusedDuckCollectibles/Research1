# Does Gaia’s Proxima wobble match the 2020 image candidate?

**The available measurements do not favor that identification.** At the date of the strongest candidate peak reported by the 2020 imaging search, the 2026 Gaia paper’s best-fit orbit places a dark companion about **2.0 arcseconds away**, on the other side of Proxima. In a separate test using the measurements plotted by Gaia, a nonnegative stellar reflex along the old imaging orbit did not improve the fit over zero. The unrestricted fit preferred motion in the other direction. This is evidence against identifying that particular old image feature with a dark companion on the recovered orbit. It is **not** evidence that Proxima has no long-period planet, a confirmation of the Gaia signal, or a new determination of the planet’s period.

Gratton et al. had already noted an opposite-direction tension with Gaia DR2’s catalog proper-motion anomaly (Section 4.2). The contribution here is the phase comparison and direct along-scan readback using Gaia DR4’s plotted time series; it is not the first report of a direction discrepancy. The Gaia releases also share some observations.

## Two checks

**1. Predict where the Gaia companion should appear.** On MJD 58244, the strongest individual image peak in Gratton et al. Table 2 was at east +0.385″, north −1.022″. The photocentric solution in the Gaia companion table, interpreted as a single optically faint companion, predicts east −0.277″, north +0.855″. The difference is 1.9897″. The offsets differ by 1.926–2.072″ in all five May–June 2018 epochs. A separate propagation using only the Gaia figure’s two time-stamped sky positions and published circular period reproduces this difference. We used the sign of the published relative positions to check the conversion from stellar reflex to companion position. The astrometric node ambiguity does not reverse the projected position.

**2. Let the imaging orbit predict the direction of Gaia’s motion.** In the vector PDF of Gaia Figure 12, the two panels independently encode the uncertainty (lengths of top segments and bottom bars). Of 1,409 plotted residuals, 1,365 align in drawing order by both uncertainty and the expected along-scan projection (max discrepancies 0.00000047 and 0.000160 mas, respectively). The remaining 44 are assigned the scan direction of a neighboring measurement in the same transit; the retained-only test omits them entirely. The direction recovery leave-one-out error is below 0.002° for the retained measurements. These are reconstructed **plot** values, not the underlying archive astrometry.

Re-fit circular and eccentric orbits to the eight published selected image peaks (excluding the 2017 candidate, as the imaging paper did for its eccentric fit). Fit a signed amplitude for the predicted stellar motion to the extracted Gaia points. A positive amplitude means the primary moves opposite the companion; a negative one means the fitted motion goes the same way. Illustrative fit with free annual terms and 0.100 mas fully shared jitter within each approximate transit:

| Gaia inputs | Circular image orbit | Eccentric image orbit |
| --- | ---: | ---: |
| 1,365 directly recovered points | −0.0326 ± 0.0139 | −0.0420 ± 0.0141 |
| 1,409 including nearest scan directions | −0.0402 ± 0.0144 | −0.0486 ± 0.0145 |

Units: milliarcseconds of photocentre shift per arcsecond of candidate separation; errors are transit-cluster sandwich standard errors, conditional on the fixed image orbit. The direction is unchanged with independent instead of shared 0.100 mas jitter, when omitting absolute plotted residuals above 0.5 mas, and when dropping any one transit. Repeating the fit only on the 946 plotted values after mid-June 2016 (past the DR2 observing window) gives −0.0730 ± 0.0210 and −0.0724 ± 0.0206 in the same units. The earlier DR2 result is therefore not necessary for the sign in this replay. Exact block whitening and an independent transit-coadded variable-projection fit agree on the sign. When the image shape, eccentricity and period (3–8 years) are fitted jointly, the numerically best nonnegative-amplitude model again sits at zero, including with doubled image position errors. This optimization is not an exhaustive proof over all orbital families, and its objective is not a calibrated cross-instrument likelihood.

## Limits

- Gaia’s plotted observations are already reduced around its reference astrometric model. This replay cannot re-fit Gaia’s actual CCD calibration, chromatic factors, or parallax factors. Annual sine/cosine terms and transit-correlation sensitivity are safeguards, not a substitute for a mission-data fit. The Gaia-only period profile is broad in this replay.
- The imaging positions were picked in a targeted search and include weak peaks. The original authors themselves did not claim an unambiguous identification. We neither reprocessed the images nor searched for a different counterpart.
- The sign test is for a dark companion. A sufficiently luminous source could in principle change the optical photocentre sign. We did not measure an optical contrast or model a multi-companion system.
- This is an AI-assisted, non-peer-reviewed reproducibility note, not a new exoplanet detection or a major breakthrough.

## Replay

In this directory install Python 3.10+, NumPy, SciPy and PyMuPDF, then run `bash replay.sh`. It fetches the public PDF and orbital table rather than republishing either. Run time is roughly 1–2 minutes. `read_figure.py` is specific to the exact arXiv v1 figure layout. `fitsets.py` and `cluster.py` fit the CCD-scale measurements; `joint.py` separately solves orbit coefficients linearly at each trial period, eccentricity, phase and amplitude. Approximate transit boundaries are defined by gaps longer than 0.30 h.

Primary sources: [Gaia Collaboration/Kervella et al., arXiv v1, Figure 12](https://arxiv.org/abs/2612.03619v1), [Gaia orbit table deposited by the collaboration](https://doi.org/10.5281/zenodo.23489011), [Gratton et al., VLT/SPHERE search, Table 2](https://arxiv.org/abs/2004.06685).
