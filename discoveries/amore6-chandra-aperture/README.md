# AMORE6: the apparent Chandra signal depends on the aperture

**Forced photometry at AMORE6-B does not give a stable point-source detection.** With the CLUES tool's default aperture, the 90% full-band upper limit is about **2.6 × 10⁻¹⁶ erg s⁻¹ cm⁻²** under either of its two power-law conversions. That limit is above the three model fluxes quoted in the AMORE6 paper. A slightly wider aperture gives an apparent detection, but it adds photon events without adding any exposure pixels in the tool's background calculation.

## Why this matters

[Curti et al.](https://arxiv.org/abs/2611.31355v1) found strong helium emission in this lensed galaxy at redshift 5.725. They favor a model with first-generation, metal-free stars, but an accreting compact object could also contribute hard radiation. Their brightest X-ray alternative predicts approximately 1.7 × 10⁻¹⁶ erg s⁻¹ cm⁻² (0.5–7 keV), with two other models near 0.9 and 0.7 in the same units. They specifically call for a limit measured at AMORE6 rather than relying on the catalogue's typical depth.

We used [Wang et al.'s public CLUES photometry tool](https://sywang0302.github.io/a2744-photometry/) at the positions in Curti et al.'s Table 1. The [CLUES catalogue paper](https://arxiv.org/abs/2609.17673v1) describes the data; the tool tests specified positions and uses a different detection rule from the blind catalogue. Dataset `f48762521c6eca6b`, service version 0.4.2, checked December 12, 2026. These positions are flagged as lying over the central intracluster gas, where a local background gradient can bias annular photometry.

## Default aperture and sensitivity check

At the updated B position (3.5843994°, −30.4033756°), the default source radius is 1.099 arcsec. The full-band aperture has 136 observed counts and an estimated background of 128.25. The background-only tail probability is 0.266. At the original published B position the full-band upper limit is about 3.1 × 10⁻¹⁶. The other lensed image, A, also gives no default detection (full-band limit about 1.7 × 10⁻¹⁶); it is less magnified. The images are only about 1.27 arcsec apart, so their default apertures overlap and we do not combine them as independent measurements.

The following comparisons keep the **same B position and the same background annulus**, changing only the source radius. R90 is the tool's nominal radius enclosing 90% of the full-band point-source signal. PB is its background-only probability; the tool flags a detection at PB < 0.01.

| Band | Counts at 1.1 / 1.2 R90 | Exposure pixels at both radii | Reported PB at 1.1 / 1.2 R90 | PB at 1.2 R90 if local background scales with area |
| --- | ---: | ---: | ---: | ---: |
| Full, 0.5–7 keV | 172 / 206 | 21 | 0.161 / 0.00030 | 0.122 |
| Soft, 0.5–2 keV | 86 / 106 | 21 | 0.092 / 0.00038 | 0.036 |
| Hard, 2–7 keV | 86 / 100 | 21 | 0.474 / 0.069 | 0.558 |

The service counts events at continuous positions but uses integer pixel centers for aperture exposure and point-source response. Here the source exposure sum, background expectation and point-source fraction all stay unchanged across the two radii, while the circular aperture's area grows by 19%. In the last column we scale the 1.1-R90 local background by that area ratio. The large-aperture flags disappear under this sensitivity check. This is **not** a replacement for exposure-weighted background modelling in the structured cluster gas. The same discretization also affects smaller apertures: at 0.5 R90 the service's nominal full-band limit for photon index 2 is 1.45 × 10⁻¹⁶; scaling the default background down by geometric area instead gives 1.94 × 10⁻¹⁶. These bracket the brightest quoted alternative.

The default forced photometry therefore does not exclude the quoted alternatives. A smaller aperture can give a tighter nominal limit, but the result is sensitive to how the background is measured and to the assumed spectrum (the two tool conversions are not accretion-disc spectra). Conversely the wide-aperture flag is not sufficient evidence for an X-ray counterpart. More detailed event-level fitting with consistently integrated apertures, the cluster background, and the specific model spectra could strengthen the test. None of these checks determines what produced the helium emission.

## Replay

Run `python -B replay.py` with SciPy. The [numeric snapshot](measurements.json) records the coordinates, aperture settings and relevant public tool fields, including query IDs; it contains no raw event files. The replay checks the reported background-tail probabilities by two computational methods, recovers the default flux limits, and recalculates the area-scaling comparison. See [example output](results.txt). This audit has not been independently peer reviewed.
