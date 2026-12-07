# APOLLO: the fewer-pain-episodes result does not depend only on frequent reporters

**Fewer people reported painful light reactions on bitopertin, not just fewer reactions overall.** Even when each person's count is capped at two, all allocations of the published episode totals favor bitopertin in the observed sample. But the summaries do not establish that more people escaped both reactions and dizziness.

The [December 2026 ASH abstract](https://onlineprogram.hematology.org/paper-details.aspx?pid=695633) reports 71 phototoxic reactions among 24 of 91 assigned to bitopertin and 231 among 52 of 92 assigned to placebo in the six-month [APOLLO trial](https://clinicaltrials.gov/study/NCT06910358). The [sponsor's October presentation filed as an SEC exhibit](https://ir.discmedicine.com/node/11631/ixbrl-viewer) reports dizziness in 45 of 91 and 10 of 92, respectively. The registered sunlight endpoint measures time outdoors on **days without pain** from a phototoxic reaction, not all daylight exposure or risk per hour exposed.

| Observed six-month summary | Bitopertin | Placebo | Difference |
| --- | ---: | ---: | ---: |
| At least one reported phototoxic reaction | 24/91 | 52/92 | −30.15 percentage points |
| Dizziness | 45/91 | 10/92 | +38.58 percentage points |
| Neither a reported reaction nor dizziness | 22–46 of 91 | 30–40 of 92 | −19.30 to +17.94 percentage points |
| Mean reported reaction count, no cap | 0.780 | 2.511 | −1.731 reactions per participant |
| Mean reported reaction count, capped at two | 25/91 to 48/91 | 53/92 to 104/92 | −0.856 to −0.049 reactions per participant |

The range for neither outcome reflects unknown overlap: a person may have had both, one or neither. The study does not describe dizziness and a painful phototoxic reaction as equally severe, so that crude joint endpoint is **not** an overall benefit–harm measure.

## How much can frequent reporters change the result?

If S episodes come from M people, capping counts at k gives a minimum of M−1+min(k,S−M+1) by concentrating every repeat in one person, and a maximum of min(kM,S) by spreading the episodes. Both are attainable. At a cap of three the sharp difference includes zero (−1.410 to +0.193), and caps 3–20 permit both directions. For caps of 21 or more the direction is again fixed because even the control arm's most concentrated allocation retains enough episodes. These are identification bounds at the observed margins, not confidence intervals.

The count of people with at least two episodes is not separately determined: 1–24 in the bitopertin group and 1–52 in the placebo group are consistent with the totals. As a statistical sensitivity check, an exact unstratified randomization test of the observed indicator of any reaction gives two-sided p=0.000046. The corresponding range for the capped-at-two outcome over compatible allocations is 2.26×10⁻¹¹ to 0.684. This is a complete-randomization, sharp-null benchmark, not the trial's prespecified stratified recurrent-event analysis; the fixed direction at cap two does not imply significance for every compatible allocation.

## How large would hidden underreporting need to be?

A possible concern is that an obvious side effect might give away assignment and alter symptom reporting. If the placebo group is held fixed and only missed active-arm reactions are added, it takes **28 additional active-arm participants** reporting a reaction to make the any-reaction rate at least as high as placebo. If all 28 were among patients reporting dizziness, no more than 17 of the 45 dizzy participants could already have reported a reaction. Similarly, 158 additional active-arm episodes erase the raw count-per-participant difference, holding the placebo count fixed. These are one-sided tipping calculations, not evidence that underreporting or unmasking occurred.

The randomized trial met its pain-related and biochemical endpoints as reported. This analysis does not estimate a risk per exposure-hour, establish long-term liver protection, or determine how individual patients should weigh the symptoms. It uses only published arm totals. Run `python3 audit.py` and `python3 verify.py`; the second program checks the extrema by dynamic programming and explicit contingency-table enumeration.
