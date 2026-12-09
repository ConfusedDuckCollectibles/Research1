# MINERVA's two candidate early-quiescent galaxies have lower redshift fits in older catalogs

**Independent catalog and photometry check; not peer reviewed.** [Robbins et al.](https://arxiv.org/abs/2612.12028) report two candidate massive galaxies whose star formation may have already subsided at redshift around six. We found the same objects in a separately processed catalog. Both show a marked rise in near-infrared flux, but existing photometric redshift estimates do not all put the objects at the reported distances. For the UDS source in particular, a simple lower-redshift emission-line model can approach the residual error of a continuum-break toy model. This is not a refutation of the published full modeling or a new redshift measurement.

## Same positions, different distances from the photometry

We matched the reported coordinates to the [MINERVA DR0 catalogs](https://minerva.colorado.edu/data-release.html) and to the 20 March 2025 [ASTRODEEP-JWST PRIMER catalogs and photometric redshift tables](https://doi.org/10.26093/cds/vizier.36910240).

| Candidate | Robbins et al. Prospector-β | MINERVA DR0 EAZY | ASTRODEEP-JWST catalog |
|---|---:|---:|---:|
| UDS | 6.14 | 5.671 (ID 1080923) | 4.875 (ID 65335, offset 0.058 arcsec) |
| COSMOS | 6.33 | Not tested in this DR0 check | 5.925 (ID 118166, offset 0.030 arcsec) |

The UDS raw F277W/F200W flux ratio is 2.83 in MINERVA DR0 and 3.01 in ASTRODEEP. For COSMOS, the ASTRODEEP ratio is 3.51. Thus the sharp colors are not merely a catalog cross-identification mistake. The independently constructed catalogs share some imaging, and these redshift estimates use different band sets, reductions, templates, and priors. These are not independent measurements of the true redshift, and the older estimates might be less accurate. None of these matched candidate entries supplies a spectroscopic redshift. As a FITS parsing sanity check, the known comparison source RUBIES-UDS-QG-z7 is identified at ID 1153832 with the expected measured redshift 7.2718.

## A specific UDS alternative to test with spectroscopy

All 16 NIRCam DR0 bands with data from F090W through F460M were used. With public [SVO NIRCam throughput curves](https://svo2.cab.inta-csic.es/theory/fps/), we compared two intentionally limited model families on the published catalog fluxes: a smooth log-quadratic continuum with a movable step, and a smooth log-quadratic continuum plus nonnegative lines at fixed physical wavelengths. The line model ties the Balmer series, enforces the [O III] doublet ratio, and limits the strengths of [O III], [N II], [S II], and [Ne III] relative to their corresponding line groups. Both models use a simple Lyman cutoff. The code specifies the complete grids. There is no matched new fit to the COSMOS medium-band data here.

At the catalog statistical errors, the best tested step has a weighted squared residual sum **19.68**. The line model obtains **22.84** at **z = 4.80** and **23.45** for its best fit constrained to z ≥ 5.7. The lower-redshift fit's main discrepancy is F250M (it predicts about 129 nJy versus the measured 59 ± 21 nJy). With an illustrative 10% fractional uncertainty added in quadrature, the step and lower-redshift line fits give 10.70 and 14.57 respectively. These are residual sums, not probabilities, significance levels, or calibrated model odds. The models have different freedoms, and the probe does not include full stellar populations, an absolute dust energy budget, or the complete data and error model used by Robbins et al. Lower redshift is a worthwhile observational alternative, not a preferred classification from this test.

For UDS the lower-redshift line solution would put the strong [O III] 5007 feature near **2.90 μm**, rather than **3.58 μm** at z = 6.14; spectroscopy can distinguish such placements and also test for a continuum break. A low star-formation rate and the date it stopped are not independently established by this exercise.

## Replay

Run `bash fetch.sh`, then `python3 catalog-check.py` and `python3 uv-test.py` (NumPy and SciPy). The public FITS downloads total about 330 MB; the script retrieves them only when absent. The catalog check parses FITS bytes and verifies the linked photometry and redshift rows agree in position and ID. STScI/MINERVA FITS products, ASTRODEEP/VizieR catalog results, and SVO filters remain with their original custodians. Prepared with OpenAI assistance.
