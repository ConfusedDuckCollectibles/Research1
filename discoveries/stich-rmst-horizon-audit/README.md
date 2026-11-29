# Checking the ten-year survival numbers reported for STICH

A 2025 follow-up analysis reported that bypass surgery added about seven months of survival within ten years. The published averages and time-lost ratio do not fit the same exact ten-year calculation. The original trial’s public at-risk counts independently rule out that interpretation for both the all-cause and cardiovascular mortality results.

**Scope:** This checks how the 2025 numbers can be interpreted. It does not recalculate patient outcomes or dispute the original randomized trial’s finding of lower long-term mortality with bypass surgery plus medical therapy versus medical therapy alone.

## 1. Survival time and time lost must add to the window

In a fixed window, the area below an arm’s survival curve is its restricted mean survival time (RMST). The area above it is restricted mean time lost (RMTL). Together they equal the length of the window, \(\tau\).

[Reinhardt et al. (2025), Methods and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC12142554/#sec0002) report 2,714 days for the bypass group and 2,501 days for the medical-therapy group, a 213-day difference, and a bypass-to-medical time-lost ratio of 0.90. If all four figures come from the same two survival curves on one clock, they must satisfy:

```text
ratio = (tau − 2714) / (tau − 2501)
      = 1 − 213 / (tau − 2501)
```

The printed values imply about **4,631 days**, not about 3,653. Allowing for rounding of both arm means, their difference and the ratio gives a compatible window of **4,525 to 4,748 days**, or roughly **12.4 to 13.0 years**. Conversely, at 3,653 days the two arm means would imply a ratio near 0.815. Neither number reconstructs what the authors actually ran. It matters whether ten years identifies the follow-up publication or the exact restriction used in the calculation.

## 2. The original trial counts give a separate check

Suppose \(Y_j\) patients in the medical-therapy arm are still at risk at year \(j\). Before that year mark, the Kaplan–Meier survival estimate is at least \(Y_j/602\). A failure lowers the survival estimate, whereas censoring only reduces the number still being observed. Formally, the observed at-risk fraction is the product of the Kaplan–Meier failure factors and intervening censoring factors, whose values are at most one. Integrating these right-hand rectangles over years 1–10 gives a conservative minimum for the ten-year medical-arm RMST. This does not require reading coordinates off the plotted curve or knowing the order of failures and censorings.

For the all-cause curve, [the original STICHES report, Figure 2A](https://doi.org/10.1056/NEJMoa1602001) gives medical-arm risk counts of 532, 487, 435, 404, 357, 315, 274, 248, 164 and 82. Their sum is 3,298, for a lower bound of 1,999.62 days using a conservative 365 days per interval. The cardiovascular-death result has the same floor: censoring other causes of death instead of counting them as failures cannot lower the cause-specific survival curve below the all-cause curve on the same data.

For a same-window difference \(D\) and time-lost ratio \(r\), the medical-arm mean must be \(\tau-D/(1-r)\). The table uses the most generous allowances of 3,653 days for \(\tau\) and ordinary rounding of \(D\) and \(r\). It does not use the two reported arm means.

| Endpoint | Reported difference and ratio | Largest ten-year medical-arm mean those two numbers allow | Conservative medical-arm minimum from public counts |
|---|---:|---:|---:|
| All-cause mortality | 213 days; 0.90 | 1,629.19 days | 1,999.62 days |
| Cardiovascular mortality | 276 days; 0.84 | 1,983.30 days | 1,999.62 days |
| Death or revascularization, assuming the original endpoint and follow-up are matched | 662 days; 0.76 | 953.00 days | 1,062.87 days |

For the third row, the original report lists at most 119 medical-arm patients with later bypass surgery (66 in the first year) and 50 with percutaneous coronary intervention across all follow-up. Even subtracting all 50 procedures and all relevant bypasses from every yearly all-cause risk count, ignoring any overlap, gives the floor shown. This check assumes death/revascularization used the same patients and observation windows, with no additional early censoring specific to that endpoint. Using all 119 bypasses even in the first year still yields a floor of 1,030.73 days. The basic at-risk bound **does not settle** the fourth endpoint, death or cardiovascular hospitalization.

## 3. An earlier analysis gives a ten-year cross-check

[Chew et al. (2022), Model Agreement with Empirical STICH Survival](https://pmc.ncbi.nlm.nih.gov/articles/PMC8959089/), separately report an empirical ten-year RMST of **6.11 years** for the medical-therapy arm of STICH, about **2,232 days** at 365.25 days per year. The 2025 figure for that arm is 2,501 days. The earlier paper distinguishes the empirical result from its modeled life expectancy, so this is another reason to clarify which horizons the two papers used. It does not supply a corrected bypass-versus-medical estimate for the 2025 analysis.

## What would resolve the mismatch

Report the exact restriction in days, the analysis time scale, the two arm-specific means and time-lost ratio calculated at that same restriction for each endpoint, and any endpoint-specific censoring or adjustment. The [2022 conference abstract](https://doi.org/10.1161/circ.146.suppl_1.11232) mentioned a separate age-based calculation and reported the same all-cause numbers; this does not establish that the published figures used different clocks. STICHES had a median follow-up of 9.8 years and an observed maximum of 13.4 years, so a longer analytic window is possible. This audit does not establish the exact cause of the mismatch or estimate the ten-year treatment difference. No journal correction linked on the [indexed PubMed record](https://pubmed.ncbi.nlm.nih.gov/40485767/) was found at the time of this check.

For the original results and risk table, see Velazquez et al., *New England Journal of Medicine* (2016), [publisher](https://doi.org/10.1056/NEJMoa1602001) or [institutional full text](https://publicatio.bibl.u-szeged.hu/24156/1/Velasquez.pdf). The original report’s 1.44-year figure compares **median** survival times and is a separate measure.

## Reproduce

Run `node check.js` and compare against [expected.json](expected.json). The script checks the inequalities with integer arithmetic and tests the Kaplan–Meier risk-count bound on synthetic censoring and event orders. It contains published aggregate numbers only. No participant-level records, copied figures or external packages are needed.

Prepared with OpenAI AI assistance. This original reporting audit has not been peer reviewed and provides no treatment recommendation. Sources checked November 29, 2026.
