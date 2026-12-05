# One-way versus round-trip attenuation in the Mars south-polar radar comparison

**The weak SHARAD echo reproduces in the released processed data. But a published comparison appears to overstate by about twofold the loss tangent needed to make a high-permittivity bed that faint. This does not tell us whether the bed is wet or dry.**

A bright low-frequency MARSIS echo beneath about 1.5 km of ice at Ultimi Scopuli was [initially interpreted as evidence of liquid water](https://doi.org/10.1126/science.aar7268). [Morgan et al. (2025)](https://doi.org/10.1029/2025GL118537) measured a much weaker echo there with the higher-frequency SHARAD radar. Their §4 gives a loss tangent of about **0.007** for a high-permittivity reflector and describes the required attenuation as unusually high. Loss tangent is a dimensionless measure of how strongly a material dissipates the radar signal. This note audits the time convention in that specific calculation, not the paper's complete radar model.

## The calculation

For weak dielectric loss and a uniform ice layer, the returned **power**, not field amplitude, is multiplied by

```
A = exp(−2π f t_round_trip tanδ).
```

Equivalently, use `exp(−4π f t_one_way tanδ)`. With one-way physical depth d, the complex refractive index has imaginary magnitude about n·tanδ/2. The field travels 2d, and power is the squared magnitude of that field. Those two factors are both needed. [Lauro et al. (2022), equations 1 and 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC9519933/), explicitly use the two-way time in the same power attenuation law. The [NASA PDS radargram specification](https://pds.nasa.gov/ds-view/pds/viewProfile.jsp?dsid=MRO-M-SHARAD-5-RADARGRAM-V1.0) likewise defines radargram delays as round-trip. The 17.55 μs echo delay corresponds to about 1,482 m of ice in this simple calculation, not twice that depth.

Morgan et al.'s Eq. (2) uses the first exponent but calls its time term one-way. Their reported approximate values are consistent with using half of the 17.55 μs measured delay in that exponent. Using standard normal-incidence Fresnel **power** coefficients, representative ice permittivity 3.15, and the reported echo ratios:

| Band and observed bed-to-surface power | Assumed basal permittivity | Required loss tangent, round-trip | Value if half the delay is used |
|---|---:|---:|---:|
| Full, 20 MHz, −29.2 dB | 4–4.5 | 0.00158–0.00194 | 0.00315–0.00387 |
| Full, 20 MHz, −29.2 dB | 21–40 | **0.00339–0.00361** | 0.00678–0.00722 |
| Low, 17.5 MHz, −26.8 dB | 21–40 | **0.00359–0.00384** | 0.00718–0.00768 |

A second implementation solves the exact complex-wave expression, without the small-loss approximation, and agrees to better than 0.000001 in loss tangent. We have not inspected the authors' unpublished inversion code; the evidence is the equation as stated and the reproduction of the reported approximate numbers.

## What still holds

- We also replayed the [public SHARAD VLR4 products](https://doi.org/10.5281/zenodo.17162698). An independently chosen eight-trace window near 81.1°S, 193°E gives a full-band peak of **−28.2 dB** in the published-delay gate (before local background subtraction); 26 nearby traces yield **−28.9 dB**. These are not assumed to be the authors' exact eight indices. The result reproduces the order of the weak return, not an exact extraction. [Published MARSIS summary arrays](https://doi.org/10.5281/zenodo.10993721) show radar powers near or above the surface echo at lower frequencies. The instrument contrast is not removed by this correction.
- A high-permittivity bed still requires more SHARAD attenuation than a low-permittivity bed in this simple model. The revised value is above the **0.0019** mean in a [separate SHARAD regional study](https://doi.org/10.1029/2022JE007566), but substantially closer to the observed spread (reported ±0.0012). It also overlaps the published range in the bright region at **MARSIS frequencies**, which is not a direct 20 MHz comparison. Neither comparison measures the true local attenuation above this bed. Equal attenuation down to one internal reflector also does not measure the remaining several hundred meters beneath it.
- Unknown roughness, dielectric layering, footprint differences, instrument response, and spatially varying ice losses can alter this inference. The corrected number weakens one numerical argument against a high-permittivity bed; it does not establish liquid water, invalidate the whole paper, or supersede independent geological and thermal constraints.

## Reproduce

Run `python3 replay.py` and `node independent.mjs`. For the separate observation check, download the single ZIP at the SHARAD DOI above and run `python3 radargram.py Morgan_et_al_2025_Database.zip` with NumPy. The script verifies the source package checksum and reads the archive in place. No third-party data are redistributed here. AI-assisted, independently recomputed using two implementations, not externally peer reviewed.
