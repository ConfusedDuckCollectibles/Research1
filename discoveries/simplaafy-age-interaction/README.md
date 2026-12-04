# How much does the SIMPLAAFY age finding depend on incomplete follow-up?

**Two different results.** In the Watchman post-implant trial, the six-month composite **point estimate** still favors aspirin over two antiplatelet drugs among people aged 75 or older under every completion of the published missing-event counts. But the evidence that the treatment comparison **differs by age** is fragile: in a sensitivity scenario, one additional composite event among the younger control participants is enough to move three versions of the joint age test above 0.05. The trial’s prespecified overall noninferiority results are unaffected by this reanalysis.

## What the trial reported

[Kar et al., SIMPLAAFY, JAMA, doi:10.1001/jama.2026.21361](https://doi.org/10.1001/jama.2026.21361), Table 2 and Supplement 3 eFigure 3, compared two antiplatelet drugs (DAPT), a reduced-dose anticoagulant strategy (NOAC) and aspirin alone. The published age panel reported a nominal age interaction for each alternative compared with DAPT. These comparisons use the same control group.

| Age and availability | DAPT | Reduced-dose NOAC strategy | Aspirin |
| --- | ---: | ---: | ---: |
| Under 75, events / evaluable | 7/229 | 13/238 | 8/216 |
| 75 and older, events / evaluable | 34/367 | 18/365 | 12/382 |
| Randomized but not included in the binary endpoint denominators | 28 | 17 | 15 |

The endpoint combines death, stroke, systemic embolism and major bleeding. The [JAMA research summary](https://jamanetwork.com/journals/jama/fullarticle/2856270) independently confirms the overall evaluable denominators. The source supplement used here has SHA-256 `c77d55ee446c7119dbb041bf8000fa5a4af212e771f761c7a23941b0ce0b1455`; the plotted counts were checked against the actual PDF, not just machine-extracted text.

## Three tests of the age interaction

Using the published counts as observed, the age-by-arm omnibus P values are 0.0428 on the relative-risk scale (joint Wald, explicitly including shared-control covariance), 0.0292 on the odds scale (ordinary likelihood ratio), and 0.0297 on the odds scale using an exact conditional test. In the first test, the two estimated interactions have correlation 0.51; they are not independent confirmations.

To see how the result could change, allocate 11, 7 and 5 of the incomplete participants to the younger stratum, approximately in proportion to its size in each evaluable arm, and assign no events to the remaining incomplete participants. Assigning **one** otherwise unknown younger DAPT participant a composite event changes the three P values to **0.0665, 0.0514 and 0.0530**, respectively. This asks what the published aggregates permit, not what actually happened. These are separate post hoc tests, not a rerun of the authors’ patient-level model.

For the exact test, under a shared old-vs-young odds ratio, condition on the total events in each arm and the total older events across all arms. The nuisance odds ratio then cancels. Enumerate older-event allocations, weighting each by the product of older and younger binomial coefficients in its arm, and sum the weights no greater than the observed configuration’s weight.

## What does survive?

- **Older aspirin point estimate:** The worst permitted aspirin-minus-DAPT difference is `27/397 − 34/395`, about **−1.8 percentage points**. This assigns all 15 incomplete aspirin participants and all 28 incomplete DAPT participants to the older group, with an event in every incomplete aspirin participant and none in DAPT. Moving participants to the younger stratum cannot make either risk more extreme in the relevant direction. This is a bound on a sample risk difference, not a confidence interval or proof of a population subgroup effect.
- **Older NOAC point estimate:** The analogous worst completion is `35/382 − 34/395`, about **+0.55 percentage points**; the ordering can reverse.
- **No separate stroke-prevention conclusion:** The published counts do not identify how many older or younger participants had a nonbleeding component of the composite. Allocating the observed deaths, strokes and bleeding overlaps in all ways consistent with the published counts can give either sign for the age interaction after removing major-bleeding-only cases. This is not a mediation analysis; deaths and strokes can themselves be related to bleeding.

A separate supplement reading caution: the last eTable 4 row displays a device-thrombus risk ratio of 0.31 alongside 16 aspirin and 5 NOAC events. The reported rates make 0.31 the **NOAC-over-aspirin** direction, unlike the aspirin-over-NOAC direction of the other rows. This does not change the age analysis.

Run `python3 replay.py` to reproduce the exact counts, 8,352 zero-event age allocations, inference sensitivity and component bounds. Aggregate observations only; no patient records. Independent and not peer reviewed. Not a recommendation to change post-implant treatment.
