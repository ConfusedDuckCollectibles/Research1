# Two subgroup p-values in the 13-year NordICC colonoscopy report

**Finding.** The corrected NordICC paper prints `p < 0.0001` for differences in the colorectal-cancer incidence effect by sex and by tumor location. Its own discussion says the sex difference was **not statistically significant**. The public aggregate data support the discussion's caution: different ways of comparing the 13-year effects put the sex interaction p-value near **0.3–0.4**, and we could not reproduce the location p-value either. This does not change the trial's overall incidence or mortality estimates.

## Sources and question

- [Corrected 13-year article, PDF](https://pure.eur.nl/ws/portalfiles/portal/249421918/Long-term_effects_of_colonoscopy_screening_on_colorectal_cancer_incidence_and_mortality.pdf), Summary, Results, Discussion, and Figure 3; [publisher record](https://doi.org/10.1016/S0140-6736(26)00508-8). The institutional copy labels itself as corrected on May 12, 2026 and still prints both values.
- [Publisher supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0140673626005088-mmc1.pdf), Table S2, pages 5–6, gives the subgroup event totals and bootstrap intervals. Its protocol describes planned subgroup analyses. The main Statistical Analysis section describes the intention-to-screen Kaplan–Meier estimator and bootstrap intervals but does not specify how either interaction p-value was obtained.

The question is whether **being invited** to one screening colonoscopy changed 13-year incidence differently in two subgroups. Significance in only one subgroup does not show a difference between the groups. This is not an audit of per-protocol effects.

## Numerical checks

| Comparison of invitation effects | Approximate ratio of 13-year risk ratios from Figure 3 | Wald p, grouped Kaplan–Meier / Greenwood | Crude count-based Wald p |
| --- | ---: | ---: | ---: |
| Men vs women | 0.886 (95% CI 0.694–1.130) | 0.328 | 0.443 |
| Distal vs proximal | 0.869 (95% CI 0.670–1.127) | 0.290 assuming zero covariance | 0.303 assuming zero covariance |

One check uses the recorded event totals and randomized denominators. A separate check reads all eight Figure 3 risk-set rows and derives events each year as previous risk set minus next risk set minus interval censoring. Each of its eight event sums exactly matches Table S2. Placing censoring at interval midpoints gives a grouped Kaplan–Meier approximation. Taking the extremes of censoring order bounds the product-limit risk and Greenwood variance: all events before censoring gives the smaller risk and variance sum; all censoring before events gives the larger ones. Applying the delta method to the log risk and using the independently observed male and female groups, all such orderings allow Wald p-values in the conservative enclosure **0.042–0.960**. Also enforcing the independently reported rounded 13-year risks gives **0.287–0.429**. These are bounds for this explicit analysis, not for every possible interaction model.

The location outcomes share participants. The zero-covariance results are diagnostics, not a substitute for joint survival modeling. Using the printed intervals as approximate marginal Wald intervals, a location p-value of 0.0001 for the reported effect difference would require about **+0.97 correlation** between its two log-risk-ratio estimates. The public supplement does not give this covariance. A sensitivity analysis based on grouped incidence rates, allowing screening effects to vary across all 13 yearly intervals, likewise does not recover either reported p-value (sex 0.672; location 0.079 in this approximate model).

**What this establishes:** the sex statement contradicts the report's discussion and neither printed value is supported by these public-data reconstructions. The original test definition, code, and individual event times are needed to establish precisely what the printed p-values refer to. The analysis does not prove the subgroup effects are equal, recalculate the primary survival results, or provide individual screening guidance.

## Reproduce

Use Python 3 and Poppler. The optional grouped-rate sensitivity also needs NumPy and SciPy. No participant records or copyrighted PDFs are included in this repository.

```sh
curl -fL https://pure.eur.nl/ws/portalfiles/portal/249421918/Long-term_effects_of_colonoscopy_screening_on_colorectal_cancer_incidence_and_mortality.pdf -o nordicc.pdf
pdftotext -layout nordicc.pdf main.txt
python audit.py
python grouped.py
```

The source PDF used here has SHA-256 `389d9de3465a059731ef9959fe51d09459970301d1c75080a71a6ffe53fc3653`. The scripts use the independently cross-checked Table S2 and Figure 3 aggregates; they do not recover individual records. AI-assisted reproducibility audit; not externally peer reviewed.
