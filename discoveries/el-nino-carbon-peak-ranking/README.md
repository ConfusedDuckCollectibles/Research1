# Three El Niño carbon-growth peaks came later than 2023/24 in the paper’s own table

**The seven-month lag is right for 2023/24. The claim that it was the latest across all 12 events is not supported by the paper's supplementary results.** [Sun et al.](https://doi.org/10.1038/s41612-026-01613-3) describe 2023/24 as later than every other event in their 12-event analysis, referring to Figure 1c. That figure highlights strong events. Tables S1 and S3 include the full set and show three later maxima:

| El Niño event | Peak Oceanic Niño Index (°C) | Months to the maximum CO₂-growth anomaly |
| --- | ---: | ---: |
| 2006/07 | 0.94 | 14 |
| 1994/95 | 1.09 | 13 |
| 2004/05 | 0.70 | 11 |
| 2023/24 | 2.06 | 7 |

One of the 12 events has no positive maximum and cannot be ranked by lag. That makes 2023/24 **fourth-latest of 11 defined lags**, but **latest of the five strong, non-volcanically confounded events** under the paper’s 12-month calculation. All three later maxima belong to weaker events. The supplement cautions that such maxima need not represent a distinct delayed response to El Niño. The full-sample calendar ranking and the strong-event scientific comparison are different claims.

## What survives a different growth window?

Using the archived NOAA concentration record and the published peak dates, we independently reconstructed all 11 defined 12-month lags plus the undefined one. The point of this check is lag ranking, not exact reproduction of every detrended amplitude, duration or integral. We then changed only the width of the centered difference, keeping common dates, background procedure and evaluation period. A six-month difference puts the 2023/24 maximum at **+3 months**, versus **+10 months** in 1987/88 and **+1 month** in 2015/16. In the 4-, 8-, 10- and 12-month cases, 2023/24 is latest among the five strong events. Across all five tested windows, 2023/24 still peaks later than 2015/16 and has the larger 18-month integrated anomaly.

Hence the comparison against 2015/16 survives this check; the exact 2023/24 peak month and the record wording depend on which statistic and comparison group are meant. Shorter windows admit more short-term variability. None of these calculations isolates a causal land-flux peak, identifies the true physical response lag without smoothing, or disputes the paper’s supporting satellite and model-based land-flux analyses.

## Reproduce

Run `bash replay.sh` with Python 3.11+, NumPy, Bash and curl. It fetches the authors’ [immutable data archive](https://doi.org/10.5281/zenodo.21395747) and the [published supplement](https://static-content.springer.com/esm/art%3A10.1038%2Fs41612-026-01613-3/MediaObjects/41612_2026_1613_MOESM1_ESM.docx), verifies both SHA-256 digests, and reads Tables S1/S3 and the archived [NOAA global marine-surface CO₂ trend](https://doi.org/10.15138/9N0H-ZH07). No raw source files are redistributed here. The archive version is the submission-aligned release to which the paper's Zenodo record resolves.

Each window uses an annualized centered difference on common January 1980 through September 2025 center months, with a 120-neighbor robust local-linear trend excluding lags −6 through +21 around the 12 events, and residual calendar-month centering. Peak lag and signed accumulation are evaluated in the same 18 months beginning at the archived ONI peak. Weighted least squares and independent closed-form weighted regression agree across every window to within 1e−10. Our own 12-month cumulative estimates can differ slightly from the published rounded numbers; we match the lags, not the exact processing history. This analysis was prepared with AI assistance and has not been externally peer reviewed.
