# VISIONARY: how much of the kidney result survives a stricter test?

Under an ordinary Kaplan–Meier reading of the VISIONARY trial's published figure, even assigning an event to every treated participant not still under observation and event-free at week 104 leaves **at least a 2.62-percentage-point placebo excess** for the broad outcome at a common, slightly earlier horizon. That protection does not extend to the finding on dialysis/transplant initiation alone.

## What was tested

Rizk et al. randomized 259 participants to sibeprenlimab and 251 to placebo. The reported combined endpoint was 1 versus 28, with a hazard ratio of 0.029. The question here is not whether the drug improved the separate estimate of the rate of kidney-function decline; it is how much the composite result depends on the outcome definition and follow-up.

### 1. A bound that does not use the published hazard model

In the vector version of Figure 1B, x ≈ 410.8 is roughly week 102, between labeled week 96 and week 104 ticks. At that coordinate the placebo curve is flat at approximately 10.46% in the inset, read as a cumulative event probability. The conservative input is 10.40%, not a rounded-up reading or the final step after week 104. Both the study figure and the authors' slides report 240 treated and 208 placebo participants still in the broad endpoint risk sets at week 104.

Under a product-limit interpretation, if E placebo events had occurred by this earlier point, at least 208 people would remain event-free and under observation. The smallest possible survival estimate for that event total occurs if all permitted early censoring precedes all events, giving 208/(208+E). Equivalently, at each event time the denominator is at least 208 plus the number of events still to be applied, including ties; using these smallest denominators telescopes to the same result. Twenty-four events could thus produce at most 10.345%; the plotted value implies at least 25 already observed. By contrast, 240 treated participants still at risk at week 104 cannot have had the endpoint before the earlier horizon. Even granting an event to all 19 others yields an upper treated risk of 19/259. The crude full-denominator difference is therefore at least 25/251 − 19/259, or 2.624 percentage points, in this sensitivity calculation.

### 2. What happens when the endpoint gets stricter

The congress report gives the following patient counts. The relative ≥40% decline component alone has exactly the same patient totals as the broad composite. As it is a subset of the composite, every observed composite case also eventually met that criterion within the reported component follow-up. This says nothing about which criterion triggered the first event.

| Reported outcome | Sibeprenlimab | Placebo |
| --- | ---: | ---: |
| Broad composite | 1 | 28 |
| Sustained eGFR decline ≥40% | 1 | 28 |
| Sustained eGFR below 15 | 1 | 10 |
| Kidney-replacement therapy | 0 | 5 |

For the narrower union of sustained eGFR below 15 or kidney-replacement therapy, unknown overlap gives **1 versus 10–15**, an observed crude difference of 3.60 to 5.59 percentage points. Across all six feasible overlaps the unstratified two-sided Fisher P value is at most 0.00522. These are post hoc count comparisons on the observed margins, not censoring-robust confirmatory inferences. Figure 1B does not follow participants after their first broad event for purposes of this risk set, so it cannot establish complete follow-up for the narrower outcomes.

Replacement alone is 0 versus 5. Its unadjusted Fisher P value is 0.02829; one additional treated event gives 0.11751, and one fewer placebo event gives 0.05796. These are hypothetical changes, not missing events found in the trial. The headline hazard reduction is not a separately established reduction in replacement therapy.

## Reproduce

Run `python3 audit.py` for exact rational bounds and probability-ordered Fisher tests. The tests were independently compared with SciPy. `extract_trace.py` optionally reads vector coordinates from page 8 of the public PDF with PyMuPDF. The PDF is not redistributed. The output is a check of published aggregate information, not a patient-level reanalysis, a confidence bound for a population effect, a critique of the separate eGFR slope model, or a clinical recommendation.

Primary sources: [Final report](https://doi.org/10.1056/NEJMoa2609127); [public PDF version, Figure 1B](https://mediacenteratypon.nejmgroup-production.org/NEJMoa2609127.pdf) (the downloadable copy checked notes a November 25 update); [Kidney Week investigators' abstract](https://www.asn-online.org/education/kidneyweek/2026/program-abstract.aspx?controlId=4601954); [authors' slides, pp. 11–12](https://prdrndmdlaffrscm.otsuka-us.com/b8f8da77-0311-43d7-a4a8-4bcf7aa8b790/4274fe6d-2b05-4638-a97f-b42c45f95ddc/4274fe6d-2b05-4638-a97f-b42c45f95ddc_viewable_rendition__v.pdf); [trial record](https://clinicaltrials.gov/study/NCT05248646).

AI-assisted aggregate audit, December 9, 2026. Not externally peer reviewed.
