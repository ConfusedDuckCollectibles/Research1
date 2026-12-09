# Some Arctic snow-depth validation errors cannot come from the same matchups

Two reported snow-depth comparisons in [Li et al., *The Cryosphere*, December 8, 2026](https://doi.org/10.5194/tc-20-7341-2026) are internally inconsistent under the usual error metrics. Separately, the ice-thickness sensitivity comparison in Table 6 shows a smaller mean offset with the new snow inputs, but a larger spread in the remaining errors once the mean offset is removed from each product.

## 1. The published snow-depth errors

For the same set of errors with the same nonnegative weights, mean absolute error (MAE) cannot exceed root mean square error (RMSE). Squaring both sides reduces this to nonnegative variance of the absolute errors. Table 3 reports the opposite for the Modified Warren 1999 (MW99) climatology in every group:

| Monthly matchup group | Printed MAE | Printed RMSE | Minimum gap after rounding |
|---|---:|---:|---:|
| All ice | 8.55 cm | 7.59 cm | 0.95 cm |
| First-year ice | 7.37 cm | 6.70 cm | 0.66 cm |
| Multi-year ice | 9.15 cm | 7.79 cm | 1.35 cm |

If the reported overall and subgroup rows summarize the same partition of equally weighted collocations, the pooled MAE and bias must be count-weighted means of subgroup metrics, and the pooled RMSE squared must be the count-weighted mean of subgroup RMSEs squared. The script finds **17** overall entries in Table 3 and **7** in Table 5 that cannot be obtained this way even allowing for rounding of all inputs. These counts are conditional on that interpretation of the table, not 24 independent errors.

A stronger case does not require the printed count weights: Table 5 gives the daily LSTM an overall MAE of **8.06 cm**, higher than either subgroup's 6.39 and 7.24 cm. No nonnegative averaging of those two subgroup MAEs can produce that overall value. The count-weighted value from 1,627 and 3,506 observations would be 6.966–6.976 cm, conditional on treating the subgroup rows as correct. Neither this check nor the MW99 inequality identifies which published entries should be changed. The PDF contains the same key values as the XML.

## 2. Smaller mean thickness offset, larger error spread

Table 6 reports thickness estimates at 427 matchups. For one set of residuals, the RMSE remaining after subtracting its mean is sqrt(RMSE² − bias²). This is a diagnostic, not a calibration validated on a new sample.

| Thickness estimate | Raw RMSE | Mean bias | Centered RMSE |
|---|---:|---:|---:|
| Baseline FT4 | 0.48 m | +0.36 m | **0.317 m** |
| LGBM | 0.48 m | +0.05 m | 0.477 m |
| MLR | 0.47 m | +0.04 m | 0.468 m |
| RF | 0.48 m | +0.04 m | 0.478 m |
| LSTM | 0.51 m | +0.07 m | 0.505 m |

Allowing for table rounding, FT4's centered RMSE is at most 0.331 m and the lowest of the four alternatives is at least 0.463 m. Thus the smaller raw average offset is not evidence of better tracking from matchup to matchup. This calculation accepts Table 6 as printed and does not prove that a fixed bias correction transfers across sites or years.

## Replay and limits

Run `python3 audit.py` to read the publisher XML and reproduce the rounded intervals; to work offline, pass a downloaded copy of the XML as the first argument. For a separate source check, convert the [publisher PDF](https://tc.copernicus.org/articles/20/7341/2026/tc-20-7341-2026.pdf) with `pdftotext -layout` and pass its text to `python3 pdf_check.py`. Both outputs are included.

This is an audit of published summary statistics, not a re-execution of either retrieval pipeline. It does not identify the cause of the table inconsistencies, establish that the observations or gridded products are wrong, or establish a long-run Arctic ice-thickness correction.
