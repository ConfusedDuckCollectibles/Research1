# An archival test of the IRAS–AKARI Planet Nine pairing

**Question.** Is the 1983 far-infrared leg of the single proposed pairing
a moving 500–700 AU object, or mostly emission fixed on the sky?

**Short answer:** The original 1983 scans favor a source that stayed put.
That weakens this proposed infrared match. It does not rule out Planet Nine.

A [previous public concern about the inferred orbit](https://www.astronomy.com/science/have-astronomers-found-planet-nine/) used the two catalog positions. Our test instead uses the separate 1983 measurements.

The 2025 candidate paper ([Phan et al.](https://arxiv.org/abs/2504.17288),
Table 2, §4.1) uses the 18-arcsecond *orbital* shift implied by 67 days at
700 AU to explain why coadding individual IRAS scans leaves a single
source. At this line of sight the JPL Horizons Earth ephemeris gives
0.9517 AU transverse baseline, corresponding to 280–393 arcseconds of
parallax across the search range. The actual east shift is small and
the main sky displacement is south; the late IRAS tracks are aligned
well enough to test it. At 600 AU the expected native along-scan position
moves by about negative 5 arcmin by the September scans, rather than
staying near zero. True angular motion on a solar bound orbit is at most
about 18–31 arcseconds over the two-month interval.

**Data.** Read NASA/IPAC SCANPI's *native* calibrated offset tables, not
merely peak summaries or the oversampled profile. They give flux samples
and coordinate pairs in B1950. Convert those to ICRS and directly extract
the origin and along-/cross-track scale for each scan; this also checks the
position-angle sign. The largest local geometric residual in the 60-µm
scan tracks is under 0.05 arcminutes. The target has 12 accepted native
60-µm scans and 14 native 100-µm scans grouped around late June, early
July and late August/early September. Fit both hypotheses to the same
measurements, with identical per-scan background terms, photometric-noise
floors from the archive, and nonnegative source flux. The moving model
is intentionally generous: 500–700 AU; free first position in several
arcminutes around the catalog center; independent east and north drift up
to 3.3 arcminutes per year each, larger than the bound speed over this
range; annual parallax fixed by date. It does not force the putative
AKARI position, so the infrared data alone are being compared. Use one
flux per band, independent between bands, with sensitivity to scan-to-scan
relative gains and detector width models.

**Result.** A stationary 60-µm IRAS source has stronger
likelihood than the tested single moving source under finite beam width
and roughly stable intrinsic emission. Two numerical implementations
agree (cached matched-profile likelihood from native samples with AR(1)
noise and a separate exact per-sample fit with different trend/noise
choices, a dense grid and local refinement). The latter fit separately
also prefers stationary at 100 µm. A joint per-sample fit lets the two
bands have independent flux and shares the same sky position or trajectory.
The two bands do not have independent pointing calibration or necessarily
independent astrophysical background; do not treat the joint score as a
formal significance level.

![All twelve 60-micron native scans with stationary and moving model fits](native-scans.svg)

The figure shows the 60 µm part of one joint fit. Regenerate it after the
replay with `python3 plot-scans.py`.

On 60 µm the preference survives marginal gain scatter of 45% per scan
and detector-dependent beam widths. Two nearby bright stationary IRAS
controls have 10% and 13% robust scatter in SCANPI fit amplitudes after
requiring usable 5+ sigma profiles. The 60-µm model trained without the
late scans predicts them better if stationary. But if every scan is
allowed an unrelated amplitude with no physical response loss, positions
alone do not consistently discriminate the tested tracks. This limitation
is central: the result concerns a single stable or moderately variable
thermal source, not every imaginable pairing. Allowing a stationary
component plus a weaker unseen mover is not excluded.

WISE and 2MASS independently show an extended dusty source about 33
arcseconds from the FSC position (1.84 quoted error-ellipse units).
AKARI Wide-S forced photometry yields a faint signal at the WISE position
but it is not a secure identification. The best-fitting static position
need not coincide exactly with that galaxy. This is evidence against the
single-moving-source interpretation of these scans, not a conclusion
about the existence of Planet Nine or a claim that the 2006 AKARI event
has been identified.

## Numbers and reproducibility

- Native direct-sample fits: the improvement in the objective $2\Delta\ell$
  from stationary over moving was 38.4–44.9 at 60 µm and 12.6–24.8 at
  100 µm across the finite-beam sensitivity checks. The joint constant-flux
  fits gave 59.9–75.4. These are comparisons of specified models, **not**
  chi-squared detection significances. Combining independent fluxes with
  a common location does not make shared instrument errors independent.
- The independent AR(1) 60-µm fit with detector-dependent widths and
  45% fractional gain scatter still preferred stationary by 18.2 score
  units. Fitting the same AR model without the late scans and then scoring
  the late scans favored stationary, 8.14 to −21.18 relative to a
  no-source prediction. At the archive position the September projected
  parallax is approximately −5 arcminutes along the late 60-µm scans at
  600 AU. The key comparison is on the measured scans, not angular
  separation in a coadded map.
- The conservative starting-position box widened from ±3.2 to ±6 arcmin
  and distances widened to 498–702 AU gave a comparable 60-µm difference
  (42.7) with 25% wider detector footprints. The search is a grid plus
  numerical refinement, not a proof that the reported local maximum is
  the exact maximum of a continuous likelihood. With physically
  unconstrained per-scan amplitudes, the joint score instead slightly
  favors moving (4.0 units); a full flux-variability/mixture analysis and
  a third celestial epoch remain open.

Require Python 3, NumPy, SciPy and Astropy. Run `bash reproduce.sh`. Public
IRAS queries can take several minutes. Output snapshots are separate
from the replay. The checksums pin the native tables and JPL ephemeris;
if a service version changes, do not silently substitute the changed
input. No third-party dataset is bundled. A different scientific finding
could follow from other coverage, a more complex source model, or new
observations.

**Primary data and instrument:** [SCANPI API](https://irsa.ipac.caltech.edu/applications/Scanpi/docs/ScanpiProgramInterface.html),
[IRAS detector dimensions](https://irsa.ipac.caltech.edu/IRASdocs/exp.sup/ch2/C4.html),
[cross-scan calibration](https://irsa.ipac.caltech.edu/IRASdocs/exp.sup/ch4/A.html),
[JPL Horizons](https://ssd.jpl.nasa.gov/horizons/), and
[JAXA AKARI maps](https://darts.isas.jaxa.jp/en/datasets/darts%3Aakari-fis-image-allsky-map-2.1).
AI-assisted Research1 analysis; not externally peer reviewed.
