# Draco: a bright-star check on the proposed central depletion

**An independent Gaia selection did not reproduce a shortage of bright tracers within three arcminutes of Draco's center.** It does not rule out a smaller hole, a feature confined to fainter stars, or differences between populations.

[Vitral et al.](https://doi.org/10.1093/mnras/stag2282) report a faint-star central depletion and ring-like residual in deeper Subaru data. Their method fits and filters a smooth baseline and uses artificial stars to correct completeness; the reduced inputs used for the plots are not openly downloadable from the paper. We test a simpler question: would Draco's brighter population show a central shortfall relative to smooth fits that have not seen the central sample?

Earlier work measured [Gaia-based surface densities](https://doi.org/10.1051/0004-6361/202661281) and found a [rising HST central profile](https://academic.oup.com/mnras/article/375/3/831/1135898). The new comparison here is the held-out bright-star count against the reported Subaru central feature, not the first Gaia profile of Draco.

## Public data and independent test

We queried 14,666 sources with Gaia DR3 photometry within 0.8 degrees of Draco in the [ESA archive](https://gea.esac.esa.int/archive/). We match two released [Pascale et al. catalogs](https://doi.org/10.5281/zenodo.20142437) to Gaia and train a straight color–magnitude locus using probable members with velocities within 35 km/s of −292 km/s **outside six arcminutes**. The matching and fit do not use central stars to learn the color locus. We then apply the same color, parallax, proper motion, and astrometric-quality cuts over the full Gaia field. The two spectroscopic samples overlap; they guide the color cut, not an independent census of completeness. See [Pascale et al., Appendix C](https://doi.org/10.1051/0004-6361/202660016) and [the alternative center](https://doi.org/10.1093/mnras/stac805).

- At the Muñoz center used by Pascale et al., 117 selected stars lie inside 3 arcmin and 210 in the 3–6 arcmin annulus. Area correction gives a central-to-annular ratio of 1.67 (counting-only 95% interval 1.32–2.11); the other center gives 1.80 (1.42–2.26).
- In the circular 3–36 arcmin training region, Plummer plus constant background predicts 112.6 in the held-out inner disk; an exponential plus background predicts 125.3. The observed 117 is within the Plummer fit's outer-resampling prediction range of 96–133 (fit uncertainty, not prediction uncertainty).
- With the HSC ellipticity and position angle and both literature centers, the innermost 3-arcmin elliptical apertures have 95 and 97 stars; their corresponding blind Plummer predictions are 85.5 and 83.7. The Gaussian benchmark underpredicts the center and is not a good baseline for claiming a deficit.
- The first arcminute has only 15 and 19 selected stars in the two circular apertures. A hypothetical modest positive inner slope would have low power in these samples. No formal contradiction of the Subaru fit is claimed: this tracer mix, completeness, and radial statistic differ. We do not infer dark-matter subhaloes or their absence.

## Replay

Run `bash fetch.sh`, then `python3 central.py`, `python3 holdout.py`, and `python3 check.py` with Python 3, NumPy and SciPy. The independent CSV count check and analytic Plummer integral confirm the scalar count and quadrature. Source catalogs are not redistributed. The analysis does not include a new Gaia completeness map or spectroscopic selection-function fit. It was prepared with AI assistance and has not been externally peer reviewed.
