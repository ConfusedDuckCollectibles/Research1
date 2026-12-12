# WOSCOPS: cumulative and late-window cardiovascular admission rates

**A lower cumulative admission rate after almost 30 years does not imply the same-sized difference near the end of follow-up.** In the public accepted manuscript, the cumulative rate ratio through years 20 and 25 is 0.81 and 0.84. Reconstructing *new* cardiovascular admissions per year alive during years 20–25 from the plotted curves instead gives an approximate ratio of **1.02** (43.8 versus 42.8 events per 1,000 years alive). A separate reconstruction from the published cumulative ratios and the placebo curve gives **0.94–1.10** across plausible rounding, graph read-off, and a conflicting survival-table entry. That range describes input sensitivity, not sampling uncertainty or an equivalence test.

## Source and reproduction

- Petrie et al., [JAMA report](https://doi.org/10.1001/jama.2026.22665) and [public accepted manuscript](https://eprints.gla.ac.uk/396914/2/396914.pdf), eFigures 2 and 3a and eTables 3, 5, and 9. This audit uses the public accepted manuscript; it does not establish whether the final journal supplement repeats the table error.
- Download the public PDF as `accepted.pdf`; run `python replay.py accepted.pdf` with NumPy and PyMuPDF installed. The script verifies the file digest, extracts the existing plot rasters in memory, and does not redistribute the source images or use patient records.

## What the calculation measures

The Figure 3 caption defines the ordinate as time multiplied by the cumulative while-alive rate. Divide by time to recover that cumulative rate. Multiplying by corresponding restricted mean survival time (RMST) gives estimated cumulative admissions per originally assigned participant. Subtract at 20 and 25, then divide by the corresponding **difference** in RMST. This differs from subtracting two rate ratios. The direct reconstruction digitizes both event curves; the separate check uses eTable 9's ratios with rounding and only digitizes the placebo curve. Its envelope also admits alternative corrections to eTable 5, including retaining the printed values.

At 20 years eTable 5 prints 17.67 versus 17.34 years but reports a difference of 0.23 years. The displayed arms imply 0.33, too far off to be rounding. Integration of eFigure 2 gives 17.665 versus 17.424, a difference of 0.241; the same digitization is systematically low by roughly 0.01 years at other displayed placebo timepoints. This favors a placebo mean near 17.44, not an exact corrected value. The corresponding event-rate sensitivity includes all tested table repairs rather than relying on that inference.

## What this does not establish

This is a descriptive, post hoc reconstruction from published aggregate plots, not an independently observed outcome. It does not establish equal late rates or rule out a late benefit, and it does not change the reported cumulative admission or cardiovascular mortality results. The paper already notes attenuation of the cumulative ratio; the new calculation separates the later window rather than inferring its rate from the cumulative endpoint. Similar prescribing among surviving participants by year 20 does not equalize individual treatment history or remove survivor selection. Routine prescription data started in 2009, leaving an earlier interval with unreported exposure. The analysis cannot isolate a biological benefit after stopping therapy from effects of later care or from earlier events prevented.

AI-assisted independent secondary analysis. Not peer reviewed. No individual treatment advice.
