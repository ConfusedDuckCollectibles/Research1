# CELESTIMO: how much of the severe-infection excess could be COVID?

**The published numbers cannot attribute the entire observed excess of grade 3/4 infections to COVID among safety-evaluable patients.** Depending on overlap, the non-COVID excess could be as small as 0.79 percentage points, and that lower bound does not survive all assignments for the six randomized patients outside the safety analysis.

The [ASH primary analysis](https://onlineprogram.hematology.org/paper-details.aspx?pid=695631) of [CELESTIMO](https://clinicaltrials.gov/study/NCT04712097) compared mosunetuzumab plus lenalidomide with rituximab plus lenalidomide in relapsed or refractory follicular lymphoma. It reported better independently reviewed progression-free survival (hazard ratio 0.70, 95% CI 0.51–0.96) and higher complete response (88.2% vs 64.0%), but did not establish longer overall survival. It also reported more grade 3/4 infections (35.0% vs 17.4%). We preserve the separate response and safety denominators rather than treating all percentages as if they refer to the same people.

| Aggregate input recovered from the reported percentages | Mosunetuzumab combination | Rituximab combination |
| --- | ---: | ---: |
| Complete, partial, and no recorded objective response | 180, 10, 14 of 204 | 128, 25, 47 of 200 |
| Grade 3/4 infection | 71/203 | 34/195 |
| Grade 3/4 COVID-19/COVID-19 pneumonia | 34/203 | 11/195 |

## How much excess remains after excluding COVID?

Assuming the grade 3/4 COVID category is included in the broader grade 3/4 infection category, a patient can count in both COVID and non-COVID infection categories. Thus the number with at least one non-COVID grade 3/4 infection is **37–71** among 203 on the mosunetuzumab combination, and **23–34** among 195 on the comparator. The low end is achieved if all severe-COVID patients had only COVID infections; the high end if they all also had a non-COVID severe infection.

The resulting sharp **observed sample** risk-difference range is **+0.79 to +23.18 percentage points**. This is not a significance result: spanning separate unadjusted Newcombe 95% intervals over the compatible counts gives a sensitivity envelope of −6.79 to +30.96 points. The reported overall severe-infection comparison gives a simpler aggregate interval of +8.93 to +25.78 points by the same unadjusted method.

If we also allow any infection status for the six randomized patients outside the safety set (one vs five), the non-COVID difference can range from **−1.36 to +23.79 points**. At the most comparator-favorable evaluated overlap, assigning three of its five missing safety outcomes to non-COVID grade 3/4 infection is enough to reverse the point-estimate direction if no additional cases are assigned to the other arm. This is a missing-status sensitivity, not evidence that those patients experienced infections.

## Can the public totals establish response without infection?

We enumerated all 3×2 tables of response category and grade 3/4 infection that reproduce the rounded margins, allowing all missing safety statuses. The fraction with **complete response and no grade 3/4 infection** could be 108–133 of 204 versus 89–128 of 200. The sharp contrast is **−11.06 to +20.70 points**. If counting only non-COVID grade 3/4 infections as harm, the corresponding contrast is **−11.06 to +37.36 points**.

As an illustrative comparison, draw one participant from each observed group and score a tie as half a win. Ranking response first and using grade 3/4 infection as the tiebreak gives a win probability of **51.43–62.38%** for the mosunetuzumab arm. Ranking avoidance of infection first gives **44.85–52.94%**. Ranking with one point per response step and subtracting two for infection gives **46.00–55.64%**. These are intentionally different preferences, not patient-elicited rankings. They omit fatal events, infection timing, response duration, quality of life, and other adverse events. This is not a causal proportion of patients who would benefit or a treatment recommendation.

The reanalysis does not change the trial's primary endpoint. It shows which joint outcomes the public abstract cannot resolve. We do not combine the time-to-event progression-free estimates with adverse-event counts over a different window.

Run `python3 audit.py` (NumPy) and `c++ -O3 -std=c++17 verify.cpp -o verify && ./verify`. The independent C++ verifier checks the rank extrema using cumulative rank counts rather than a comparison matrix. [Output](results.txt).
