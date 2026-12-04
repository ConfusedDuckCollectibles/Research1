# A lecanemab regulatory figure and its event table do not agree

**Finding.** In the German Clarity AD submission, Table 4-24 lists **123 lecanemab** and **173 placebo** patients with confirmed worsening on the global dementia rating. The next page's figure, labeled as that same analysis, would require **at least 153 and 223 events** using its curves and risk-set counts with conservative reading allowances. A separately published U.S. figure has the same displayed risk-set rows and essentially the same curves, and phrases the endpoint differently. Those descriptions can be equivalent for ordinary stages on this discrete scale, so this does not explain the mismatch. We cannot determine which plot or analysis file was used or which label should change.

This is a check on the public figure, not a reanalysis of the trial. It does not contradict the main randomized result, which was on a different rating measure, or estimate a treatment benefit from the discrepant figure.

## Where to look

* [German dossier, Table 4-24, printed p. 132](https://www.g-ba.de/downloads/92-975-9109/2025_08_26_Modul4A_Lecanemab.pdf#page=133): 123 of 859 and 173 of 875 events, and a hazard ratio of 0.704. The listed definition requires a confirmed increase of at least 0.5 points for those starting with mild cognitive impairment and at least 1 point for those starting with mild dementia.
* [German dossier, Figure 4-3, printed p. 133](https://www.g-ba.de/downloads/92-975-9109/2025_08_26_Modul4A_Lecanemab.pdf#page=134): the caption describes those same thresholds. The risk sets and step curves do not fit the table above.
* [U.S. sponsor briefing, Figure 8, p. 27](https://www.fda.gov/media/169264/download#page=27): the twelve follow-up risk-set counts and two baseline counts match the German graph, and the cumulative curves agree closely. The U.S. briefing describes a confirmed increase of at least 0.5 points from baseline on two consecutive visits and reports a hazard ratio of 0.69. Matching curves do not establish what the source analysts did. We found no correction to Figure 4-3 in the material checked.

## Why this is an incompatibility, not an estimate of counts

Suppose an interval ends with \(n\) participants still at risk and contains \(e\) events. For a given \(e\), the Kaplan–Meier survival ratio across that interval is smallest if all censoring happens before the events. Then it is \(n/(n+e)\). Therefore a survival ratio of \(r\) requires at least \(\lceil n(1/r-1)\rceil\) events. This bound does not need to know the actual censoring order, assume proportional hazards, or interpret a plotted event rate as a raw percentage of participants.

We extract the original vector paths, rather than reading off a screenshot, and sum interval lower bounds. We allow the equivalent of roughly three quarters of a day in either direction at each tick and an extra 0.2 percentage points in each curve reading. With no horizontal allowance and the same vertical allowance, the implied minima are 162 and 237. The independent U.S. raster reading, treated separately and with more conservative pixel intervals, also requires many more events than the German counts, but the German result does not depend on the U.S. chart.

| Source | Lecanemab events | Placebo events |
|---|---:|---:|
| German Table 4-24 | 123 | 173 |
| German Figure 4-3, conservative lower bound | ≥153 | ≥223 |

The table may be correct on its own. The comparison shows only that these two parts of the dossier cannot both represent the same Kaplan–Meier analysis. A resolution would require the plotted endpoint definition and its actual event counts or a corrected figure. No individual data were used or redistributed.

## Reproduce

Download the linked [German dossier](https://www.g-ba.de/downloads/92-975-9109/2025_08_26_Modul4A_Lecanemab.pdf) as `Lde.pdf` and run `python3 german.py` with PyMuPDF installed. Run `python3 km_bounds.py` for the separate interval check using the U.S. figure's digitized pixel bands. The two methods read different public figures and do not depend on shared patient data files.

Original AI-assisted Research1 audit. Not peer reviewed or medical advice.
