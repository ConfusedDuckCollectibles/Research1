# ATTAIN-J’s supplement repeats quality-of-life values in a bodyweight row

**Finding.** In the publisher’s Appendix 2, Table S2, the four arm estimates and all eight confidence limits in the week-72 **bodyweight change in kilograms** row exactly match the main paper’s **quality-of-life physical-function score** row. The resulting arm differences are positive, but the same appendix row’s printed kilogram contrasts are negative. This is an inconsistency in one secondary-outcome row, not evidence against the trial’s primary percent-change result.

Primary sources: [Yokote et al., *The Lancet Diabetes & Endocrinology*, Table 2 and Figure 2](https://doi.org/10.1016/S2213-8587(26)00232-9); [publisher’s Appendix 2, Table S2, printed p. 8](https://ars.els-cdn.com/content/image/1-s2.0-S2213858726002329-mmc2.pdf#page=10); [ATTAIN-J registry results, NCT05931380](https://clinicaltrials.gov/study/NCT05931380?tab=results). These checks use public aggregate results only.

## The four arm cells do not support the listed contrasts

The copied-looking arm estimates, in order from placebo to 6, 12 and 36 mg, are −0.4, +3.7, +3.1 and +2.5. Subtracting the listed placebo mean gives the three positive differences below. They exactly match the main paper’s quality-of-life contrasts, including the direction. They do not match the contrasts printed in the appendix’s kilogram row.

| Assigned dose | Difference implied by appendix arm means | Kilogram contrast printed in Appendix 2 |
|---|---:|---:|
| 6 mg | +4.1 | −5.5 kg |
| 12 mg | +3.5 | −7.7 kg |
| 36 mg | +2.9 | −9.3 kg |

Even allowing each of the two means and the contrast to round independently to one decimal, the gaps are at least **9.45, 11.05 and 12.05** in their listed numerical units. The exact duplication across four means and eight confidence limits is consistent with a table transcription or production mix-up. It does not establish where the mix-up occurred, and the public tables do not recover the intended arm-level kilogram estimates. Do not use the four cells as kilogram data.

## The primary result is a different row

The primary week-72 percent-change results under the treatment-regimen estimand (assignment regardless of continuation) agree with the registry to displayed precision. The main paper’s hypothetical-adherence point estimates are separate again. Within that analysis, the text’s −12.2% at 36 mg is for the subgroup **without type 2 diabetes**, as confirmed by the row label in Appendix 2. The overall hypothetical-adherence estimate at that dose is −11.8% in Table 2 and Figure 2B. These are percent changes, not the problematic absolute-kilogram cells.

The overall percent-change point estimates favor 12 mg over 36 mg by 0.8 percentage points under the treatment regimen, and favor 36 mg by 1.9 points under hypothetical adherence. These descriptive differences do not establish a head-to-head dose advantage or the causal contribution of discontinuation. At 36 mg, 20 of 60 stopped study treatment, but 14 of those 20 still supplied measured week-72 outcomes; the other six had imputed outcomes. Treatment discontinuation and missing measurements are not interchangeable.

## Reproduce

Run `python3 audit.py` against the factual transcriptions in `inputs.json`. Add `--appendix Appendix2.pdf`, `--article Article.pdf`, or `--registry registry.json` to check corresponding numbers directly from the sources (PDF checks require Poppler’s `pdftotext`). The [registry JSON](https://clinicaltrials.gov/api/v2/studies/NCT05931380) is public. The publisher’s Appendix 2 PDF SHA-256 checked here was `ada44deee739b8712f497458b089ea936dee081b2a70e66ea26ab3988e8f357d`. See `results.txt` for the replay output.
