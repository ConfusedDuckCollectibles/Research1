# The LZ recoil gap depends on which events are accepted

A xenon detector recorded one unusually energetic recoil. Could ordinary electron recoils occasionally look like it? The lack of other events nearby is a useful check only if “nearby” is defined using the cuts that produced the event list. With the actual search cuts, the empty region gives **about nine times less leverage** against the heaviest background tail tested in a recent preprint than the preprint's wider figure interval gives.

## What the public data show

The [LUX-ZEPLIN paper](https://arxiv.org/html/2609.02823v1) used a ceiling of **4.15** on log10(S2c), its corrected charge coordinate, for the WIMP search. The [public event tables](https://doi.org/10.17182/hepdata.182472.v1) contain 1,710 science rows and 121 veto rows; all are below that ceiling. The 500–600 phd S1c slice has exactly one science row, at (540.07916, 3.966964). Its charge is about 9,267.53 phd, agreeing with 9,268 in the paper's main text and not with the rounded exponent 3.98 in the Figure 4 caption.

The [electron-recoil-tail preprint](https://arxiv.org/html/2610.27105v1#S3) tests a gap from the event to **4.30** read from Figure 4. That figure also displays points outside the search box, and the wider interval may be useful with a separately defined selection. But the released search list cannot test the portion above 4.15; those rows were excluded by design. A like-for-like test with the published event list or another exposure under the same cuts stops at 4.15.

## How much does that change the check?

The table keeps the preprint's model and normalization fixed. Only the upper charge cut changes. At present exposure, the expected number of ordinary electron recoils between the candidate’s charge and the upper edge is:

| Model shape κ | Wider Figure 4 interval, to 4.30 | Released search interval, to 4.15 |
| --- | ---: | ---: |
| 2.0, nominal | 0.02144 | 0.000141 |
| 1.8 | 0.08087 | 0.001919 |
| 1.7 | 0.14500 | 0.005607 |
| 1.6 | 0.25043 | 0.014615 |
| 1.5 | 0.42038 | 0.034728 |
| 1.4, heaviest tested | 0.68857 | 0.076222 |

For κ = 1.4, a fixed-window Poisson calculation at **four times** present exposure gives a **74%** chance of still seeing zero intermediate events under the existing search cuts, versus **6.4%** for the wider interval if observable with the assumed normalization. With unchanged rates and cuts, the 5% zero-count threshold would require about **39×** present exposure, not **4.4×**. This is model-conditional planning arithmetic for a fixed region, not an experimental exposure forecast or a look-elsewhere-corrected significance.

The narrower count does not resolve the detector-response uncertainty or show that the candidate was dark matter. It strengthens the original caution that a null count by itself tells us little. The complete background likelihood and an event-level selection and exposure definition for the wider interval would be needed to go further.

## Reproduce

Run `python replay.py` with NumPy, SciPy, and PyYAML. It downloads the HEPData v1 archive and the response-prediction scripts in the preprint authors’ [pinned Zenodo archive](https://doi.org/10.5281/zenodo.23318901); pass local copies as positional arguments to run offline. No event data, external model code, or figure is redistributed here. The two YAML readers agree, and an independent generalized-normal integration reproduces the six archived model results and six cut-matched results to within 0.3%. See [results.json](results.json) for the measured coordinates, hashes, and numerical checks. AI-assisted public-data reanalysis; not externally peer reviewed.
