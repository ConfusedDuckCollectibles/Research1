# The one-year survival gap in RASolute 302 narrowed with follow-up

**The survival benefit held, but the one-year gap was smaller in the later data.** In the same 500-person randomized trial of daraxonrasib versus chemotherapy for previously treated metastatic pancreatic cancer, the first paper reported 53.2% versus 17.3% survival at one year, a 35.9 percentage-point difference. Reading the later European regulatory curves gives about **51.8% versus 27.5%**, or **24.4 points**. The gap was about one-third smaller, mainly because the chemotherapy group's estimated survival rose as more follow-up accrued. The later median survival was still 12.4 versus 6.7 months in the European label.

This is an audit of public aggregate results, not a new trial, a claim that the earlier report was wrong at its original cutoff, or treatment advice.

## What can be said without assuming how missing follow-up turned out?

The later chart gives the number still at risk and marks people whose follow-up ended. Independently counting those marks and decoding the sizes of survival-curve steps gave the same death counts at the landmarks below. For each time separately, we then gave those whose follow-up had already ended every possible alive/dead outcome. Administrative follow-up that simply had not reached the landmark is also treated as unknown. These are deterministic bounds on the randomized groups' completed observed proportions, **not confidence intervals**.

| Time since randomization | Daraxonrasib: known alive / dead / unknown | Chemotherapy: known alive / dead / unknown | Possible survival difference |
|---|---:|---:|---:|
| 6 months | 193 / 55 / 0 | 133 / 109 / 10 | +21.1 to +25.0 points |
| 9 months | 149 / 84 / 15 | 80 / 149 / 23 | +19.2 to +34.4 points |
| 11 months | 100 / 106 / 42 | 52 / 166 / 34 | +6.2 to +36.6 points |
| 12 months | 76 / 112 / 60 | 35 / 169 / 48 | −2.3 to +40.9 points |

The completed difference remains positive at months 6, 9 and 11 under **every** assignment. At 12 months it could reverse under an extreme assignment: at least **43 of 48** chemotherapy patients with unknown status would need to have survived to one year, and **no more than 5 of 60** daraxonrasib patients with unknown status could have survived. Both are necessary, not jointly sufficient; the script checks all count pairs. This is a sensitivity result, not an estimate of what happened to those patients.

## Trace and replay

- Early estimate: O'Reilly et al., *New England Journal of Medicine*, [Figure 2B](https://doi.org/10.1056/NEJMoa2605555), February 10, 2026 cutoff. The publicly reported month-12 risk set then had 11 and 5 patients; the later chart has 76 and 35. These are risk-set counts, not totals of everyone who was alive at month 12.
- Later estimate and denominators: [European Commission product information, Table 4 and Figure 1, PDF pages 11–12](https://ec.europa.eu/health/documents/community-register/2026/20261116171392/anx_171392_en.pdf#page=12), June 15, 2026 cutoff. At the published chart's month-12 tick, vector coordinates give 51.846% and 27.489%. An independent Poppler raster reading gives 51.849% and 27.472%. The extra digits describe extraction precision, not statistical precision.
- Original curve paths give the survival levels; discrete step sizes and monthly risk sets give the event-count check. Censor marks independently give the same landmark counts by subtraction. The final graph counts, 124 and 169, match Table 4. These checks use only the aggregate regulatory graph, not patient-level records. Same-cohort follow-up is not external replication.
- The [FDA multidisciplinary review](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2026/220910Orig1s000MultidisciplineR.pdf#page=131) independently reports a later hazard ratio of 0.49 (95% confidence interval 0.38–0.62), versus 0.40 at the first cut. It describes the June results slightly differently; the chart counts and landmark estimates above use only the internally matching European figure and table, not pooled sources.

From this directory:
 
```sh
curl -fL 'https://ec.europa.eu/health/documents/community-register/2026/20261116171392/anx_171392_en.pdf' -o eu.pdf
sha256sum eu.pdf
# Expected: d4149367a60739a2d780883514800fe24ceb027a2e25bb784f28ae0256d160fc
python -m pip install pymupdf pillow
python curve_check.py
python censormarks.py
python raster_check.py  # also needs pdftoppm (Poppler)
```

Review status: AI-assisted independent numerical replay and two cross-checks against the public chart; not externally peer reviewed. No reinterpretation of trial eligibility, individual prognosis, symptoms, or clinical recommendations.
