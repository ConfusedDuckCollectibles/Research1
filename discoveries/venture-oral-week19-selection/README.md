# What VENTURE-Oral’s week-19 plot says about weight after treatment

**Finding.** Among the subset shown in the published follow-up, the two highest assigned-dose groups regained about **1.5 and 3.1 percentage points of baseline bodyweight** over six weeks off VK2735. Most of the loss relative to baseline remained in those plotted groups, but only **12 of the 40** participants assigned to the highest dose contributed to that follow-up curve. The chart cannot establish how much weight remained off across the original randomized arm.

Sources: [Castro et al., VENTURE-Oral, Figures 2 and 4 and Tables 2–3](https://doi.org/10.1210/clinem/dgag392); [trial registry NCT06828055](https://clinicaltrials.gov/study/NCT06828055). This audit is of public aggregate results, not a recommendation about treatment.

## Compare week 13 and week 19 in the same plotted groups

Figure 4A shows the efficacy population at week 13. Figure 4B separately shows a subset with a follow-up visit; use **both** endpoints from Figure 4B instead of taking a week-13 value from Figure 4A.

| Assigned arm | Follow-up subset out of 40 randomized | Week 13, approximately | Week 19, printed | Weight regained, percentage points |
|---|---:|---:|---:|---:|
| 90 mg | 18 | −10.65% | −9.2% | 1.45 |
| 120 mg | 12 | −11.98% | −8.9% | 3.08 |

These are group-level model estimates plotted relative to baseline, not individual trajectories. The second and third columns of change compare the same defined subgroup, not necessarily identical measurements at both visits. Allowing two pixels of marker uncertainty, one for each axis calibration point, and one-half of the printed rounding unit at week 19 leaves a positive rebound in both arms: **1.22–1.68** and **2.85–3.31** points. These ranges represent image-reading error, not statistical confidence intervals. The figure’s significance annotations are against **baseline**, not against placebo at week 19 or a test of rebound between visits.

The follow-up figure covers 89 of 236 modified-intention-to-treat participants across the six main arms (89 of 240 randomized), with 12 placebo and 12 highest-dose participants. The separate 40-person exploratory maintenance arm is not in this denominator. As a transparent sensitivity calculation only, if the plotted changes were means from each arm’s 30% represented subset, the unrepresented highest-dose participants would have to average **3.43 points worse** than unrepresented placebo participants to erase the highest-dose arm’s apparent week-19 difference. This is a break-even scenario, not a recovery of actual unobserved outcomes or an averaging identity for adjusted model means. The trial registry lists the registered weight outcomes at 13 weeks.

## A responder after modelling is not the same as a treatment completer

Table 2 reports 38/39 (97%) reaching at least 5% loss in the highest-dose arm, under the paper’s modified-intention-to-treat endpoint analysis with missing values imputed for binary outcomes. It is not a count of people known to have completed treatment and lost at least 5% while doing so. Figure 2 shows only **25 of 40** finished the assigned treatment; the proportion who both finished and met the threshold therefore cannot exceed **62.5%** of the randomized arm. The study did not report the exact intersection. Thirty-five of 40 completed the study, a different count. For the continuous efficacy model the paper also set measurements more than nine days after the last dose to missing; study completion does not imply an eligible week-13 observation.

These checks do not revise the study’s prespecified 13-week model result. They distinguish its estimate from a completion-plus-response endpoint and from the later subset’s persistence.

Run `python3 audit.py` with the figure coordinates and transcriptions in `data.json`. Optional `--figure fig4.jpg` checks the stored marker positions from the exact 520×635-pixel publisher figure (Pillow required). No publisher artwork is copied into this repository.
