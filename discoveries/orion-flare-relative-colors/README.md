# A second Orion flare candidate brightened more in the red relative to its host

In two public JWST light curves, **STORM 55 and STORM 65 showed a larger fractional brightening at 2.50 μm than at 1.62 μm**. The ordering held for both objects in all 45 tested local-baseline and integration-window combinations. For STORM 65 it also held in a fixed ten-minute interval near the peak, so it does not depend only on its longer red tail. The red channel can gain more *relative to its starting brightness* even when the blue channel gets more energy in absolute terms. A simple hotter photospheric patch does not explain this relative color under the blackbody assumptions below.

## Separate the two color comparisons

Let **ED** be the signed integral of excess flux divided by the local pre-/post-event baseline, in minutes. Then ED-red / ED-blue is the event's color relative to the quiescent source. To get the event's *absolute* in-band energy ratio, multiply by the red-to-blue quiescent band luminosity. These are different questions. For example, [Ju et al. (2026), Table 1](https://doi.org/10.3847/2041-8213/aec1d9) gives STORM 65 an ED ratio of 8.73/3.86 = **2.26**, but an energy ratio of 65.14/117.13 = **0.56**. The same paper identifies STORM 55 as the only candidate with a point estimate favoring the red band in absolute energy. STORM 65 is not an exception to that statement; it is an additional example of the *relative* behavior.

We used the [released GO 8155 rev6 light curves](https://doi.org/10.5281/zenodo.24443008), not the paper's fitted flare models. For each source, integrate simultaneous data within 25, 35, 45, 55 or 65 minutes of the plotted event, fitting constant, linear and quadratic baselines over 45, 55 or 70 minutes on each side outside the window. The fixed centers are BJD − 2460000 = 943.077, 943.125 and 943.374. The choices are a sensitivity grid, not statistically independent trials or confidence limits. Negative integrated excess in either band is left out of the ratio comparison, rather than reinterpreted as a flare color.

| Source | Fits with positive excess in both bands | ED-red / ED-blue range | Fits with larger red fractional ED | Fits with larger inferred red in-band energy |
|---|---:|---:|---:|---:|
| STORM 55 | 45/45 | 1.06–4.30 | 45 | 39 |
| STORM 65 | 45/45 | 1.52–1.96 | 45 | 0 |
| STORM 80 | 44/45 | 0.09–1.07 | 2 | 0 |

The energy column holds the quiescent ratios implied by the published event table fixed; we did not refit the sources' spectra or propagate their calibration uncertainty. The original study used photometry without its systematics correction for STORM 55 because it has a resolved disk, so the companion survey's rev6 photometry is not a reproduction of that input. Under the tested public reduction, red absolute energy dominance for STORM 55 depends on the integration or baseline choice. For STORM 65 the red/blue ratio in the fixed central ten-minute window is **1.73–1.87** across the same grid.

## What this rules out, and what it does not

For idealized, separated [NIRCam passbands](https://jwst-docs.stsci.edu/jwst-near-infrared-camera/nircam-instrumentation/nircam-filters), an added blackbody component hotter than a blackbody host, both subject to the same wavelength-dependent extinction, must produce a greater fractional increase in the blue band. At fixed wavelength its fractional excess is proportional to the Planck ratio Bλ(T-hot)/Bλ(T-host), which decreases with wavelength for T-hot > T-host. Each band measures a positive weighted average of this ratio over its wavelengths. The ordering also holds if a hot patch replaces rather than adds to the host continuum, or if such patches vary in area and temperature over time while staying hotter than the host.

This is a test of a **simple continuum model**, not of the existence of a flare or of magnetic reconnection. Molecular structure in real photospheres, dust reddening or emission, multiple emitting regions, differing apertures and baseline choices can all change the conclusion. The companion survey's light curves and two filters alone cannot separate those explanations. Spectroscopy through the rise and decay, with resolved background and independent aperture extractions, would test whether a particular red component is required. This analysis also does not establish STORM 80's mass or what caused its brightening.

## Reproduce

```sh
curl -fL https://zenodo.org/api/records/24443008/files/rev6csv.zip/content -o lc.zip
python check.py lc.zip        # NumPy 2
python crosscheck.py lc.zip  # Independent standard-library integration
```

The archive itself is not redistributed. AI-assisted analysis; not externally peer reviewed.
