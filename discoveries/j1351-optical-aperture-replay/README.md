# The reported J1351+0039 optical limit does not follow from its stated aperture

**Finding.** An isolated hydrogen cloud, J1351+0039, is a candidate dark-matter halo without stars. The discovery paper gives a distance of 3.6 Mpc, an assumed optical diameter of 0.21 kpc, and limiting surface brightnesses of 28.1 and 27.5 mag/arcsec². These inputs do not reproduce its integrated magnitude limits of 20.7 and 20.1. At the stated diameter they give **22.96 and 22.36** in a uniform circular aperture if the quoted surface brightnesses are used as written. The published magnitudes encode an area eight times larger. An independent check of the survey cutouts does not reveal a significant counterpart at either published radio centroid.

This is an audit of an aperture conversion, not a detection or a proof that the cloud is starless. The study's measured 10-arcsecond-scale surface-brightness limit and its radio data are not changed by this arithmetic.

## Reproduction

The [version of record](https://doi.org/10.1051/0004-6361/202662889) (also [in the university archive](https://boa.unimib.it/handle/10281/631782)) states the optical diameter and magnitude conversion on page 3. A 210 pc diameter at 3.6 million pc subtends 12.032 arcsec. A circular aperture has area 113.703 arcsec². With a uniform surface brightness \(\mu\) and area \(A\) in square arcseconds, \(m=\mu-2.5\log_{10}A\). For comparison, applying that identity to a literal 10″ × 10″ box yields 23.10 and 22.50; even treating 0.21 kpc as a *radius* yields 21.46 and 20.86, not 20.7 and 20.1. Inverting the two published magnitudes gives the same area, 912.011 arcsec² (34.08″ diameter, about 0.595 kpc at 3.6 Mpc). No such aperture is specified for this calculation in the text.

Using the paper's mass-to-light relation, its implied fiducial color \(g-r=0.6\), and \(M_{g,\odot}=5.12\), the 0.21 kpc arithmetic example corresponds to about \(1.42\times10^4\,M_\odot\), not \(1.2\times10^5\,M_\odot\). These numbers are **conditional conversions, not measured survey completeness or a universal upper mass limit**. Changing the assumed stellar extent or color changes the inference. In particular, the difference of two nondetection thresholds is not an observed galaxy color; even at a fixed aperture a color assumption is needed for a mass limit. More diffuse light can also be missed, as the discovery paper itself notes.

## Independent checks on the images

At the [new VLA centroid](https://arxiv.org/abs/2612.06403) and original FAST centroid, I used the public [Legacy Imaging Surveys DR10 cutout service](https://www.legacysurvey.org/viewer/urls) in both bands. Within the stated diameter I subtracted the mean local sky at 1.5 to 2.5 aperture radii. The reported Gaussian-scaled median absolute deviations come from an off-center distribution of aperture contrasts in each cutout, not from independent trials or source-injection completeness. Center measurements and scale for these particular apertures:

| Image | g center / robust scatter | r center / robust scatter | Magnitude for 3× scatter, g/r |
|---|---:|---:|---:|
| VLA centroid, raw survey | +0.16 | −0.37 | 22.02 / 21.24 |
| VLA centroid, catalog-model residual | +1.19 | −0.04 | 23.22 / 22.69 |
| FAST centroid, catalog-model residual | +0.27 | +0.21 | 23.29 / 22.70 |

The residual images remove modeled sources and can also remove some real light. The raw measurements are affected by source confusion. These results only check compact local contrast at the specified centers; they cannot rule out diffuse, offset, or resolved stars. No new HST or JWST exposure is used. A public MAST cone search at the new centroid found no HST or JWST rows within 0.055°; HST images returned in a wider 0.18° cone did not cover the centroid. This is a check of the returned archive entries, not a complete search of all possible imaging data.

## Replay

Run `python aperture.py` for the arithmetic or give it the downloaded FITS files to check the images. Requires Python, NumPy and SciPy. The direct stencil and the FFT agree for tested image apertures. The cutouts used are:

- [VLA raw](https://www.legacysurvey.org/viewer/cutout.fits?ra=207.88716&dec=0.65191&pixscale=0.262&size=640&layer=ls-dr10&bands=gr)
- [VLA residual](https://www.legacysurvey.org/viewer/cutout.fits?ra=207.88716&dec=0.65191&pixscale=0.262&size=640&layer=ls-dr10-resid&bands=gr)
- [FAST residual](https://www.legacysurvey.org/viewer/cutout.fits?ra=207.8891667&dec=0.66&pixscale=0.262&size=512&layer=ls-dr10-resid&bands=gr)

Independent AI-assisted audit. Not externally peer reviewed.
