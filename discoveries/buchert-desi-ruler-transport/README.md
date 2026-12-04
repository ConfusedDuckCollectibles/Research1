# One acoustic ruler, three ways to carry it through an expanding universe

**Result.** A recent dark-energy alternative fits DESI’s compressed distance data well if its acoustic ruler is isotropic early and then carried along by the template geometry. If the same ruler is required to remain locally isotropic at every emission time instead, the fit gets substantially worse. Early transport also restores the standard curved-universe limit that the printed radial rule does not recover. This is an independent, unreviewed test of two particular geometric templates, not a finding about all backreaction models or about whether dark energy exists.

## What changes and what does not

[Davari and Appleby, §§II.3 and IV.4](https://arxiv.org/html/2612.05125v1) supply the two evolving-curvature metrics (templates I and II), expansion and redshift maps, and a coordinate prescription for the radial BAO ruler. We keep their dynamics, light propagation and transverse ruler fixed. Changing the **physical interpretation of the radial ruler** alone gives three tests:

1. **Coordinate ruler (paper, Eq. 41):** the ruler spans a constant interval in the dimensionless radial coordinate.
2. **Isotropic at emission:** the local physical ruler has the same length along and across the line of sight, at each emission time.
3. **Isotropic early, then transported:** start with an isotropic physical ruler on one early slice and carry its endpoints along fixed comoving coordinates. For this toy extension, the same curvature law is continued to a representative drag scale factor 1/1060. The late-time template does not itself predict the drag epoch, its sound horizon, or the accuracy of this continuation.

In the template metric, a local radial interval has physical length `L a dr / G(a,r)`, where `G(a,r) = sqrt(1 - kappa(a) r^2)` and `L=c/H0`. Consequently, holding the transverse ruler fixed, the three predicted radial distance scales are respectively `Dcoord`, `Dcoord/G(a,r)`, and `Dcoord/G(a_initial,r)`. For the early case this follows by calculating the coordinate separation on the initial slice and keeping it fixed, not by imposing isotropy again at emission. It is an infinitesimal-ruler calculation; it does not propagate a reconstructed galaxy-correlation function. The use of an initially isotropic transported ruler is not itself new; see, for example, [the analogous LTB treatment](https://arxiv.org/abs/2611.12556).

Template II has constant curvature at scaling index `n=-2`. Both physical constructions then recover standard open-FLRW radial and transverse distances. The printed coordinate rule retains an extra `G` in the radial scale. In an illustrative open model with matter fraction 0.30, that factor is 1.430 at redshift 2.33. At the fitted evolving-template values it is much closer to one on the **initial** slice: the early-transport radial difference from the coordinate calculation at the highest redshift is below 0.03% for either template. The limits do not commute: taking the initial scale factor to zero first for any n>−2 sets initial curvature to zero and gives the coordinate rule; taking n to −2 first leaves finite initial curvature and gives the open-FLRW ruler. At n=−1.9 with the same illustrative matter fraction and finite initial slice, the coordinate radial prediction is still about 25% larger than its transported counterpart at redshift 2.33.

## Fit to the same compressed data

We use the 13 [DESI DR2 distance measurements](https://arxiv.org/abs/2503.14738), in [the pinned Cobaya data bundle](https://github.com/CobayaSampler/bao_data/tree/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2), with the full published covariance. Each fit re-optimizes the matter fraction, scaling index and a common BAO calibration. No CMB or supernova likelihood was added.

| Template | Coordinate minimum χ² | Isotropic at emission | Isotropic early, then transported |
|---|---:|---:|---:|
| I | 5.95 | 52.53 | 5.95 |
| II | 6.32 | 36.65 | 6.32 |

Our flat ΛCDM comparator gives χ²=10.27. The coordinate fits reproduce the paper’s matter fractions and scaling indices closely; the absolute minima are about 0.21 below Table 6, and the relative differences versus flat ΛCDM agree within 0.06. The emission-isotropic penalty is at least 26.09 (I) or 19.08 (II) after omitting any one redshift bin and refitting.

**What the data actually distinguish.** If each redshift gets its own unrestricted ruler calibration, only the radial-to-transverse ratio constrains the shape. The χ² differences shrink to 0.53 and 0.13. Even an illustrative common-direction ruler varying smoothly with redshift can bring the fits back to χ²≈7, at the cost of a 24–27% change in its effective calibration between redshifts 0 and 2.33. This is not evidence for such evolution. It shows that the large penalty assumes a single constant calibration and emission isotropy jointly. Neither test gives a model-independent rejection of an averaging explanation.

## Replay and limitations

Run `python3 replay.py` with NumPy and SciPy. It downloads the pinned mean and covariance, verifies both SHA-256 digests, checks independent integrations in observed-redshift and scale-factor time, matches the analytic open-FLRW solution, profiles the nuisance scale, and repeats the redshift omissions and variable-scale tests. The scripts use only compressed observables. Fiducial-FLRW compression, nonlocal curvature, galaxy evolution, ruler finite width, and early-time validity are not independently tested. The paper’s main supernova, chronometer and angular BAO fits are unaffected by changing this radial rule.
