# Can the complete 3I/ATLAS carbon-isotope fit be re-extracted from the released cube?

**Not from the reduced Zenodo cube alone.** The released one-dimensional carbon-13 monoxide (¹³CO) fit inputs contain 74 wavelength samples per annulus beyond the last science plane in the accompanying JWST cube. A separate coordinate mismatch also affects the uncertainty and quality planes. The measurements supplied in the one-dimensional files are still available. This report does not revise the carbon-isotope ratio, age estimate, or deuterium result.

## What we checked

[Cordiner et al., Nature](https://doi.org/10.1038/s41586-026-10771-6) report a ¹³CO retrieval over 4.71–5.05 µm using JWST/NIRSpec G395H. Their [public Zenodo release](https://doi.org/10.5281/zenodo.20531681) contains calibrated cube `G395H_subCube.fits` and the annular spectra used as input to the model. Replaying a model from those one-dimensional values is different from independently extracting all those values from the spatial cube.

| Artifact | Result |
| --- | --- |
| Reduced cube science array | 59 × 49 spatial pixels, 2,182 wavelengths; science-plane centers from 3.549962385121 to **5.000327384187 µm**. |
| Nine ¹³CO retrieval configurations | All nine contain 507 spectral rows, with **74** at **5.000992384186–5.049537384155 µm** beyond the cube. These rows contain finite fluxes and positive quoted uncertainty. The 433 other wavelengths lie on the cube grid. The paper omitted the two outermost annuli from its ¹³CO curve; the same coverage gap occurs in the retained annuli. |
| Error, quality, and weight arrays | All three still have **3,610** wavelength planes, with the original wavelength start of 2.870332385559 µm recorded in the embedded ASDF metadata. Aligning the error array to science requires a zero-based offset of **1,022 planes**. |

Independent checks: a direct FITS-block parser and the separate CFITSIO library give the same shapes and science endpoints. The error offset comes from the coordinate headers, not from optimizing the match. Independently, with that offset every finite science pixel has a finite positive error and vice versa. A zero offset disagrees on 492,944 pixel-validity flags; either neighboring offset disagrees on 6,611. The released [extraction reader](https://github.com/apertureSynthesis/jwstComet/blob/dcc4d130801af6d9c28bb800f05c50442b0b7c96/utils/readCube.py#L33-L50) directly combines the science and quality arrays without an offset or reslicing, so that expression cannot broadcast on this particular archived file as distributed.

## Reproduce

Run `python replay.py` with NumPy installed. It downloads the roughly 151 MB cube and the nine small configuration files from Zenodo, checks their registered checksums, and prints the shapes, missing interval, and mask comparisons. Pass an existing directory with those input files to skip their downloads. Optionally run `python cfitsio_check.py zenodo-inputs/G395H_subCube.fits` with the system CFITSIO library installed. [Recorded replay](replay-output.txt).

**Scope:** This is a version-specific check of Zenodo record 20531681, not a claim that the original JWST observations lack those wavelengths. The authors also identify [MAST program 5094](https://doi.org/10.17909/1jvn-1z72); a fresh reduction from that archive was not compared here. We counted missing input channels, not missing lines or signal, and did not determine how much weight those samples carried in the published fit. To make the full spatial extraction replayable from this package, release the science planes through the end of the fit window and align the auxiliary arrays and coordinate metadata with the science grid.
