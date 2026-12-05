# Which parts of the new (z>8) quasar spectrum repeat across JWST exposures?

For Euclid quasar J1504+6252, the **wavelength** of the reported magnesium absorption repeats across both NIRSpec slit settings, but the **relative depths** of the two absorption lines do not. A separate coverage check identifies the correct grating for the ultraviolet brightness fit. Neither result changes the quasar’s discovery, distance, or headline black-hole mass.

## Magnesium: a stable wavelength, a slit-dependent depth ratio

[Wolf et al., §3.4 and Figures 3–4](https://arxiv.org/html/2611.31385v1) identify a magnesium (Mg II) absorption feature close to the quasar’s redshift and leave detailed interpretation for later work. We independently replayed the four public G235H/NRS2 one-dimensional target spectra from [JWST program 12761](https://www.stsci.edu/jwst/science-execution/program-information?id=12761), two nods per target slit. Each FITS input was built with the archive’s pipeline 3.0.0 / jwst_1584 context, not the study’s custom PypeIt extraction of the same observations.

A local model tied the two absorption centers to one redshift using the [laboratory doublet separation](https://academic.oup.com/mnras/article/370/1/43/1023754), shared a width, and fit a separate continuum to each exposure. Four continuum-window/order variants gave an absorption redshift of **about 8.1183**, or **about −352 km/s** relative to the paper’s central systemic redshift of 8.129. The velocity inherits the published systemic-redshift uncertainty (roughly 150–165 km/s); the precise-looking digits should not be read as a similarly precise physical velocity.

| Slit | Fitted absorption depths, blue / red | Direct rest equivalent-width averages, blue / red |
| --- | --- | --- |
| S200A1, two target nods | 0.775 / 0.214 | 0.649 / 0.200 Å |
| S200A2, two target nods | 0.410 / 0.717 | 0.334 / 0.585 Å |

Representative fit: 25,430–25,640 Å observed, quadratic continuum. The ordering persists at the slit-average level in all four choices under both the profile fit and a separate estimator that fits the continuum outside fixed windows and directly sums the absorption pixels. It does not reverse in every individual comparison under every continuum choice. Allowing separate depths by slit reduces the weighted residual sum by 9.9–14.9 for two extra fit parameters; this is descriptive, **not** a formal significance test that accounts for the extraction covariance. The two nods in a slit should not be treated as independent discovery confirmations; source and background processing can couple them. These fits cannot distinguish extraction, calibration, noise, or physical explanations, and do not justify deriving saturation or a column density from the combined ratio.

## Ultraviolet brightness: a grating-label mismatch

In §4.2 the [arXiv version](https://arxiv.org/html/2611.31385v1#S4.SS2) assigns the rest-frame 142.5–147.5 nm fit to G235H. At redshift 8.129 that window is **1.30088–1.34653 µm** observed. The actual archive’s **G140H/F100LP** spectrum covers it, with **192** usable samples before clipping; **G235H/F170LP** starts at **1.65477 µm** and supplies none. This is a data-source label issue, not evidence the published magnitude is wrong. Two fits to the Figure 3 vector trace recover about **3.46–3.47 × 10⁻¹⁹** in the paper’s flux units, matching the quoted 3.47 × 10⁻¹⁹. The current public G140H reduction gives **3.29 × 10⁻¹⁹**, or **M₁₄₅₀ ≈ −24.02** instead of –24.08, comparable to the quoted calibration allowance; a version-for-version extraction comparison was not made.

## Reproduce

Run `python replay.py` with NumPy, SciPy and PyMuPDF. It retrieves six small public FITS files and the arXiv PDF, verifies their hashes, and prints the slit comparisons and the grating-coverage replay. Pass an input directory to reuse downloaded files. [Recorded output](replay-output.txt).
