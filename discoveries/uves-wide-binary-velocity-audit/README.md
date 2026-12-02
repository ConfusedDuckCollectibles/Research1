# Two wide-binary speed discrepancies in the original UVES observations

**Finding.** For two pairs in a public dataset used to test gravity, an independent reduction of eight original VLT exposures finds differences in line-of-sight speed of about **0.24 to 0.31 km/s**. The public C3PO table reports differences of **3.01 and 4.79 km/s**. Each pair was observed on two nights; neither same-night pair reproduces the corresponding table value. This is an archival measurement check, not a determination of which gravity model is right.

## Signed results

All speeds are km/s, in the released table's Gaia B-minus-A order, with velocities corrected for the observatory's motion. Intervals show the two extraction-aperture estimates, not statistical confidence intervals.

| Pair, in Gaia A / B order | Published data file | First night | Second night |
|---|---:|---:|---:|
| HD 92677 / HD 92652 | −3.00505 ± 0.03699 | 2022-02-26: −0.301 to −0.279 | 2022-03-04: −0.272 to −0.261 |
| HD 25927B / HD 25927A | −4.78870 ± 0.42642 | 2021-12-11: +0.241 to +0.262 | 2021-12-12: +0.265 to +0.309 |

The Gaia identifiers are (3749791158495959552, 3749791055416743552) and (4857866023347844608, 4857866019051550976). Use these IDs and the physical star names, not the archive's observing-block A/B labels. For HD 92677 / HD 92652, the observing-block labels are opposite the released Gaia order. The values were checked against [Saad & Ting's pinned data release](https://github.com/seratsaad/wb3d-mond/blob/677a87b522ea9ff2319b1ee195c74625bcc3dd90/data/c3po_wide_binaries.csv) and that study's [published methods](https://astro.theoj.org/article/172194-high-precision-differential-radial-velocities-of-c3po-wide-binaries-a-test-of-modified-newtonian-dynamics-mond). These are targeted audit cases, chosen after checking for anomalous published velocities, not a random sample.

### Two ways of reading the detector

* **CCD20, atmospheric reference.** Trace the stellar light directly in each raw frame. In a window around the 628 nm oxygen band, fit the stellar and atmospheric absorption patterns jointly, using separate shape/depth nuisance parameters and a local quadratic wavelength warp. Use the terrestrial absorption as an in-frame wavelength reference, then correct to the Solar System barycenter at mid-exposure. No claimed C3PO or Gaia velocity is used to seed that joint fit. Differences between nights for the *same* star are at most 0.059 km/s for the first pair and 0.133 km/s for the second. A second CCD20 band yields visibly worse inter-night stability or ambiguous template alignment; its exploratory output remains in the CSV and is not used above.
* **CCD44, uncalibrated pixel check.** A separate trace and interpolation/correlation pipeline, with no atmospheric or stellar atlas inputs, shows that the same-night offsets are only about 0.30 to 0.34 pixel, based on 34 to 60 windows per night, while different-night comparisons of the first pair are roughly 2.5 to 3.1 pixels. Pixel lags are not calibrated velocities or on their own proof of the sub-km/s values. They do support the large difference between same-night and mixed-night pairings.

A separate same-night pairwise registration during development, fitting shifts directly in the 628 nm band rather than against stellar templates, found roughly −0.29 to −0.33 (February) and −0.34 to −0.37 (March) for the first pair. That spread sets expectations for method dependence; the hundredths displayed above are not claims of external accuracy. [Chae et al.](https://arxiv.org/abs/2601.21728) report −0.383 ± 0.073 in the same orientation from other telescopes in 2024–25. Gaia DR3 entries in the released file give differences of −0.401 ± 0.247 and +0.455 ± 0.255 respectively (uncertainties here treat the two catalog errors in a pair as independent). The new evidence is the check on these original UVES archive exposures at two epochs per pair.

### What the observations cannot establish

Crossing the first pair's nights without correcting for Earth's motion gives about +3.07 to +3.08 km/s for one pairing in the cold reduction, and about −3.69 to −3.72 km/s for the reverse pairing, in the same Gaia B-minus-A orientation. The first magnitude is near the released magnitude, and switching sign conventions would change it to negative. That is an illustration of how a kilometers-per-second discrepancy can arise, **not evidence that the authors made that specific mistake**. We did not establish the exact archive IDs, reductions or frame conventions behind either released row. No other epochs are ruled out, and we do not identify the source of the second discrepancy. We do not replace the paper's measurements or run a revised gravity inference.

## Replay

On a Linux machine with Python 3.12, Bash and `curl`, `sha256sum`, `uncompress`:

```sh
python -m pip install -r requirements.txt
bash fetch-inputs.sh
OPENBLAS_NUM_THREADS=1 python reduce.py
OPENBLAS_NUM_THREADS=1 python pixel-check.py
python verify.py
```

The downloads total about 210 MB and the uncompressed working files require another 275 MB. The manifest names every archive exposure and hash. The two checks write `frame-results.csv` and `pixel-check.csv`; their recorded outputs are included. The atlas choices are [Baker et al.'s IAG solar flux atlas](https://doi.org/10.5281/zenodo.3598136) and the [NSO reference telluric atlas](https://doi.org/10.5281/zenodo.14674504). The telluric array was interpreted on an air-wavelength scale in this fit and converted to vacuum wavenumber with [Ciddor's dry-air equation](https://emtoolbox.nist.gov/wavelength/EquationA22.asp); this specifies our processing, not the source study's. Downloaded observations and templates are linked, not redistributed.

Based on observations collected at the European Southern Observatory under ESO programme 108.22EC.001. See the [ESO Science Archive data policy](https://www.hq.eso.org/cms/eso-data-access-policy.html). This Research1 note and its scripts were prepared with AI assistance and have not received external peer review.
