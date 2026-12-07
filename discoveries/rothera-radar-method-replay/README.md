# Rothera sea-ice radar: two implementation differences, a robust mean contrast

[Mallett et al. (2026)](https://doi.org/10.1029/2026GL126356) measured unusually bright radar returns from a wetted snow layer on Antarctic sea ice after flooding. We found two differences between the methods in the paper and the [public analysis files](https://github.com/robbiemallett/rothera_flooding/tree/f6e2c31db79cccfa537763580a419c0978eb02fb). The checks below support the reported order of magnitude of the main averaged contrasts; they do not establish a satellite correction.

## Cross-polarized range selection

The paper describes finding the strongest subsurface maximum in the cross-polarized waveform, then taking the nearest eligible copolarized peak. The Oct. 2 and Oct. 3 notebooks instead sample the cross-polarized power **only at the eligible copolarized maxima** and take whichever of those samples is largest. The notebooks also use an interpolated aligned window ending at 0.50 m below the snow-surface origin, rather than a 3 m absolute-range cutoff in the prose.

We independently reconstructed both methods from the saved waveform arrays. The native Ku range spacing (7.6293945 mm) is determined from the stored sample indices and range shifts; the reconstruction uses the notebook's 1 mm interpolation grid and −44 dB copolarized cutoff. The notebook-style replay matches all exported Oct. 2 CoPol picks and Oct. 3 CrossPol picks; two picks differ in each of the other combinations, so the exports themselves are retained as the reference for reported power. The alternative searches cross-polarized local maxima first, up to 3 m absolute range, and then selects the nearest eligible copolarized peak. Varying the lower search guard from 0 to 10 cm changes the comparison little:

| Saved Ku transect | Exported waveform count | Alternative picks differing from exported CrossPol range | Change in average retrieved power |
|:--|--:|--:|--:|
| Oct. 2, flooded | 197 | 17 | +0.18% |
| Oct. 3, flooded | 225 | 15–16 | −3.4% to −3.6% |

Oct. 3's public export contains 225 waveforms, including 166 identical CrossPol/CoPol ranges, while the manuscript text mentions 220. We use the exported set and do not infer which five, if any, were excluded elsewhere. Some individual range picks can change while the large mean wet-snow return survives the selector change. The published method's cutoff and polarization rules are not sufficient to reconstruct any additional trace exclusions.

The Oct. 2 over pre-flood ratio from the reported transect statistics is **24.49× for CrossPol and 24.92× for CoPol**. Using medians gives **25.95× and 30.71×**, respectively. The pre-flood means and medians are saved Sept. 23 notebook outputs, not a separate raw reprocessing. This is one site's before/after comparison, not many independent flood events or a climate-wide effect. The alternative wet selection was not rerun on raw pre-flood records.

## Fresnel factor

The paper's Eq. 4 applies the complex square root of each permittivity before computing normal-incidence reflection. The saved post-flood Fresnel cell in `3_GEOPHYS_AND_WEATHER.ipynb` instead feeds the **permittivities themselves** into the refractive-index formula. Its output mean is 0.4091, not the paper's 0.16. Holding the cell's chosen rows fixed and using complex refractive indices gives 0.1317. Pairing the deepest non-visibly-wet sample with the author's exported deepest wet sample at each of the six pits then gives **0.1634**, consistent with the paper's average. This distinguishes a formula error in the saved cell from sensitivity to the selected rows.

For the pre-flood notebook's seven published-input pit rows, we retained the complex phase and each pit's own temperature in the brine-volume expression. Using SMRT 1.5.1 gives **0.02714 at 13.0 GHz** or **0.02797 at 13.5 GHz**, close to the paper's 0.027. Thus the tested before/after Fresnel ratio is **5.84–6.02×**, still far smaller than the measured mean radar-power contrast. This does not identify whether roughness, interface sharpness, geometry or another factor explains the remainder; no such mechanism is fitted here.

## Replay

Run `python3 replay.py` with NumPy, pandas, SciPy and [SMRT 1.5.1](https://smrt.readthedocs.io/en/v1.5.1/smrt.permittivity.html), including its package dependencies. It fetches four pinned, public CSV/notebook files and only reads the notebook JSON; it never executes notebook code or deserializes pickles. See [results.txt](results.txt). The underlying field data and authors' code are cited in the paper's availability statement and [archive](https://doi.org/10.5281/zenodo.21905316). No satellite waveform, classification error rate, coverage fraction or freeboard bias was measured in this audit.
