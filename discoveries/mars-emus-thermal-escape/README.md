# Mars hydrogen escape: a peak is not an annual budget

**The highest thermal hydrogen escape rate in one recent Mars archive nearly reaches the scale of a proposed molecular-hydrogen discrepancy. Its time average does not.** We integrated 131 published Emirates Mars Ultraviolet Spectrometer (EMUS) retrievals and tested how much unobserved intervals would need to contribute. This is an atmospheric accounting check, not a detection of a missing sink.

## Why compare the rates?

[Luo, Forget & Lefèvre](https://doi.org/10.1016/j.icarus.2026.117170) report that molecular hydrogen rose in their standard Mars climate–photochemistry simulation by about 0.49 ppmv per Martian year. [Spacek's hypothesis paper](https://arxiv.org/abs/2612.13446) expresses that model drift as about **302 million kg of H₂ per Earth year**, conditional on the real atmosphere being steady and the other modeled terms being right. The paper notes that newer retrievals give higher seasonal escape rates than the older estimate it used for scale, and does not add unrelated model terms.

[Brines et al.'s EMUS archive](https://doi.org/10.5281/zenodo.17797042), associated with [their 2026 study](https://doi.org/10.1038/s43247-025-03157-5), provides time-stamped thermal atomic-H fluxes. We annualized mass rates at a spherical radius of 3,589.5 km ([NASA mean Mars radius](https://nssdc.gsfc.nasa.gov/planetary/factsheet/marsfact.html) plus a 200 km nominal exobase), and repeated the Jeans calculation from the archived atomic density and temperature. It reproduces all 131 fluxes to within 0.41%, which checks the interpretation of the flux units and reference height.

## Results

| Comparison | Equivalent rate, million kg of hydrogen per Earth year |
|---|---:|
| Highest single EMUS retrieval, if sustained for an Earth year | 279 |
| Time-weighted average across the full 972-day archive window, including the partial second Martian year | 51.4 |
| Mean across short, bracketed intervals in Martian Year 36 | 79.3 |
| Martian Year 36 with all remaining intervals filled at the archive peak | 132 |
| Same peak-fill scenario with a further 39% added everywhere | 184 |
| Conditional molecular-hydrogen drift from the model | 302 |

The first result is a peak, not an annual measurement. The archive-window mean connects adjacent retrievals linearly in time; log-linear interpolation gives 51.1 million kg per year. The [Martian Year 36](https://ode.rsl.wustl.edu/mercury/pagehelp/Content/Web_Interface/Data_Products_Search_Tab/Search_Page.htm) scenario interpolates only between retrievals at most 14 Earth days apart, covering 505 of 687 days. With that rule the unsampled intervals would have to average **3.30 times the highest archived thermal flux** for thermal escape alone to numerically equal the model drift. Including the two long internal gaps in linear interpolation gives a smaller result; using a stricter ten-day bridge and filling more time at the peak still gives only about 148 million kg per Earth year before the 39% increment.

The peak is an observed sample maximum, **not** a physical upper bound. The 39% addition is a sensitivity case informed by a [published nonthermal model](https://doi.org/10.1029/2022JE007713), not an empirical cap. The calculations contain no retrieval or atmospheric-interpolation confidence intervals.

## What this can tell us

The newer retrievals change the scale comparison with older values, but treating a short-lived peak as an annual flux would substantially overstate this dataset's escape contribution. Even that comparison is generous: thermal **atomic** hydrogen may come from water rather than the **molecular** H₂ reservoir, and some escape is already represented in atmospheric models. The relevant term is *additional molecular loss relative to the same simulation's boundary conditions*. These results neither quantify that term nor distinguish chemistry, transport, surface uptake, or errors in a model's source terms.

## Replay and attribution

Run `python3 check.py` with the supplied CSV. It uses only the Python standard library. The CSV is a four-column, UTC-sorted extract from Brines Montoro et al., “Out-of-season water escape during Mars’ northern summer triggered by a strong localized dust storm (Dataset),” [Zenodo 17797042](https://doi.org/10.5281/zenodo.17797042), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). It serializes the original timestamps and flux, density and temperature values to text, does not copy the full dataset, and retains that attribution and license. The source file is `emus_H_corona_l3_fit_dictionary_20250421.npy` (SHA-256 `db702d53ee81ac913bc530c6e34f538fff5e81360fde3642c00e747df5c1955c`).

Independent AI-assisted analysis; not externally peer reviewed.
