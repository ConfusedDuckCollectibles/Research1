# Rectal cancer immunotherapy: what the follow-up actually confirms

**At least 51 of the 154 people who started dostarlimab had a complete clinical response visibly documented at the 24-month mark after enrollment in AZUR-1's interim follow-up figure.** Two more traces end within about four days of that mark. At 30 months, 16 clearly reach the mark, with three more traces near it. These are minimum documented counts, not estimates of what happened to everyone by those dates. People whose follow-up had not reached those milestones did not necessarily relapse.

Dostarlimab is an immunotherapy tested here in a specific group: stage II/III rectal cancers with deficient mismatch repair or high microsatellite instability. “Complete clinical response” means that the trial's examinations did not detect the tumor. It does not mean the cancer was proved cured.

## Why two readers reported different response rates

The paper reported 98/144 (68%) with a response sustained for the trial's 12-month window by treating investigators, and 54/116 (47%) by independent central review, the primary endpoint. The two denominators are not interchangeable. Re-reading the paired assessment strips in Figure 2 recovers this cross-tabulation:

| Investigator assessment | Central: response | Central: pending | Central: surgery confirmed response | Central: other nonresponse |
|---|---:|---:|---:|---:|
| Response | 53 | 31 | 0 | 14 |
| Pending | 1 | 6 | 0 | 3 |
| Surgery confirmed response | 0 | 0 | 12 | 0 |
| Other nonresponse | 0 | 1 | 0 | 33 |

Of the 98 investigator successes, 31 were still pending by central review, while 14 were already classified as nonresponses by the central interim rules. Among the 112 people evaluable by **both** approaches, investigators counted 67 successes and the central readers counted 53. In Supplementary Table S8 the 14 are classified as not having achieved a centrally confirmed complete response, rather than centrally confirmed responses that had not lasted long enough. This is not a finding of cancer recurrence in those 14, nor does it prove either reader was right.

Even granting all 38 pending central assessments success, its count under the other interim classifications as printed would be 92/154, below the 98 successes already recorded by investigators. This arithmetic is not a ceiling on a new analysis: longer follow-up can create new response assessments and classifications. S8 independently corroborates the 14, 53 and 67 counts. Its binary section prints 67 as 48%; with the stated denominator of 116 it is 58%, as printed in the detailed section. That percentage typo does not change the counts.

## What “two years of follow-up” means here

We read Supplementary Figure S2A using the enrollment axis and counted the dark-red traces whose documented clinical response spans the chosen date. We counted neither pale-gray follow-up after the last response assessment nor later pathology as ongoing clinical response. The published plot is for the 110 people who eventually had an investigator-assessed clinical complete response. We use all 154 treated people only as the denominator for a minimum documented fraction, not to count missing outcomes as failures.

| Time from enrollment | Clearly documented by that time | Ended within ±3 source pixels of the date |
|---|---:|---:|
| 24 months | 51/154 (33.1%) | 2 |
| 30 months | 16/154 (10.4%) | 3 |

The trial's formal response-duration clock instead starts at the first complete response assessment after treatment; the nominal cCR12 threshold is at least **346 days**, not 365. Counting continuous dark-red durations at that threshold recovers the reported **98** investigator successes, with no traces within the ±0.15-month screen used for that check. The enrollment-clock counts above are not the trial's future cCR24 endpoint, and a short or pale-gray trace is not evidence of treatment failure.

The [FDA's October 2026 accelerated-approval notice](https://www.fda.gov/drugs/cancer-approvals/fda-grants-accelerated-approval-dostarlimab-locally-advanced-rectal-cancer) reports that 110/154 had no additional treatment or recorded progression as of the cutoff, and that 26 underwent surgery. Those interim counts answer a different question from the documented response at a fixed date. The trial did not randomize patients against standard care; these checks cannot establish equal survival, estimate who can safely skip surgery, or be generalized to other rectal cancers.

## Reproduce

Requires Python 3, NumPy and Pillow. Download the [high-resolution Figure 2](https://ars.els-cdn.com/content/image/1-s2.0-S0923753426080701-gr2_lrg.jpg), the [separately sized Figure 2](https://ars.els-cdn.com/content/image/1-s2.0-S0923753426080701-gr2.jpg), and the [publisher's supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0923753426080701-mmc1.docx) into this folder under the filenames from the links, renaming the last file to `mmc1.docx`. Run:

```sh
unzip -p mmc1.docx word/media/image2.png > sw2.png
python figure.py
python time.py
python crosscheck.py
```

The two figure reads use different raster sizes, sampling and color classification; the time cross-check uses a separately calibrated axis and whole-band voting rather than a center pixel. Both recover the same aggregate counts. No source image or participant-level extraction is redistributed here. This is an independent AI-assisted audit of the [published AZUR-1 interim analysis](https://doi.org/10.1016/j.annonc.2026.10.1280), not a peer-reviewed finding or medical advice.
