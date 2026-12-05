# Europa water vapor: one of seven published line windows is clipped in the reduced archive

**Finding.** The publicly released reduced Keck spectrum does not contain the full published window for one of the seven lines that fed the tentative 26 April 2016 Europa water-vapor signal. This is a reproducibility gap in the reduced release. It is not evidence that the line was absent in the original exposures or that Europa has no plumes.

## What differs

[Paganini et al.](https://doi.org/10.1038/s41550-019-0933-6) describe stacking water-line windows extending **±1 cm⁻¹** around each Doppler-shifted center. In [Supplementary Figure 6, panel six](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41550-019-0933-6/MediaObjects/41550_2019_933_MOESM1_ESM.pdf#page=10), the blue model peaks near **3399.28 cm⁻¹** and the black residual trace continues to about **3400.62 cm⁻¹**. A second measurement of the peak in a Poppler raster gives 3399.27 cm⁻¹.

The [Keck archive's 26 April north–south Level 1 bundle](https://koa.ipac.caltech.edu/data/Contributed/EuropaKSMS/20160426_kl1_ns_level1.tar) contains six wavelength-calibrated 1D orders. Only **D5** covers this line center, and it ends at **3399.3630 cm⁻¹**. It provides two samples beyond the modeled peak, spanning only about **0.086 cm⁻¹** of the specified 1 cm⁻¹ window on that side. The next order starts at 3481.679 cm⁻¹. Thus no published 1D order supplies the missing portion of the window. The six arrays in the date-level tar and the separate Level 1 bundle were checked for byte agreement.

This check does not estimate what the missing wavelengths would have done to the stack or its reported significance. They could reflect a difference in wavelength coverage or detector-edge trimming between reductions. Reprocessing the original exposures, or releasing the wavelength grid and residuals actually used for the figure, would resolve the discrepancy. The archive also contains raw observations; this note is not an independent raw-data reduction or a conclusion about Europa’s atmosphere.

## Replay

Download the two linked inputs and run:

```sh
python3 -m pip install numpy pymupdf pillow
python3 replay.py supplement.pdf 20160426_kl1_ns_level1.tar
pdftoppm -f 10 -l 10 -png -r 576 supplement.pdf ras
python3 raster_check.py ras-10.png
```

Input SHA-256 values:
- Supplement PDF: `9f183746f651412f82e25c951a0966bb8a93ee1e4be2153147cae38b1e230d50`
- Keck Level 1 tar: `1b7e949a27b3741582ebaf7d3750a9e3bf979a76a6c09856599cd4c80986c10a`

The original data and images are linked, not redistributed. Research1 reproducibility note, prepared with AI assistance and not externally peer reviewed.
