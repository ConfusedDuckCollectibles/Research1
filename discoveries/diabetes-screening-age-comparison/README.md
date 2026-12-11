# A change in who gets tested explains much of a diabetes-screening gain

An independent reanalysis of two U.S. national health surveys found that a risk score detected more people above a prediabetes-or-diabetes lab threshold at the same overall testing budget. But **the entire net gain came from people over 70**, who were outside the comparison rule's age range. Fewer people with elevated results were found at age 70 or younger. When the score and the rule used the same age range, most of the apparent gain went away.

## What we compared

The [December 2026 preprint](https://doi.org/10.64898/2026.12.01.26369456) compared a logistic score using age, BMI, sex, and current smoking with a simplified age-35–70 plus BMI ≥25 rule. The authors noted a shift toward older adults and smaller gains for diabetes-only endpoints. Our added tests isolate the **upper age boundary**, hold it fixed, and compare with a training-free change in age eligibility.

We independently fitted a logistic score on public CDC NHANES 2009–2014 data and froze its ranking before evaluating the 2017–2018 and August 2021–August 2023 cycles. The main evaluation counts HbA1c ≥5.7% in adults reporting neither a diabetes nor a prediabetes diagnosis. In each survey and replicate, each alternative refers exactly the same survey-weighted number as the comparison rule. The reference counts measured-BMI missing values as not eligible; imputing baseline BMI with the development median gives the same conclusions.

## Additional positive lab results per 100,000 adults

All entries are differences versus the rule, not estimates of prevented disease. Parentheses show design-adjusted 95% intervals where given.

| Test allocation | 2017–2018 | 2021–2023 |
|---|---:|---:|
| Four-input model, no age cap | +2,439 (1,403 to 3,475) | +2,130 (1,100 to 3,160) |
| Same model, ages 35–70 only | +445 (−455 to 1,345) | +908 (450 to 1,366) |
| Same model, same testing count in each age band | −76 (−755 to 604) | +253 (−325 to 831) |
| No fitted model: refer over-70s first, then otherwise eligible adults oldest first | +1,909 (862 to 2,956) | +2,078 (999 to 3,157) |

Allowing all ages gave the model **1,994 and 1,222** more positive tests than keeping the same age envelope (paired 95% intervals **915 to 3,074** and **219 to 2,225**). In the unrestricted model, adults over 70 contributed +4,373 and +4,227, while the net contribution at age 70 or younger was −1,934 and −2,097. The training-free comparison recovered 78% and 98% of the unrestricted point-estimate gains; its paired differences from that model were imprecise, so this is not a claim of equivalence. The same direction held in a secondary 2015–2016 check, a cycle used for calibration by the source paper but held out from this reconstruction's fitting.

## What this does not show

The exercise is retrospective, not a trial of screening policies, and a single lab threshold is not a clinical diagnosis. In particular, results using both fasting glucose and HbA1c at diabetes thresholds were too imprecise to establish a gain. The age-reallocation comparison is a diagnostic control, **not** a recommendation to retarget testing away from younger patients. The [actual USPSTF recommendation](https://www.uspreventiveservicestaskforce.org/uspstf/recommendation/screening-for-prediabetes-and-type-2-diabetes) includes clinical context not captured in this benchmark, and the work does not evaluate outcomes, long-term benefits, harms, or other countries. The refit is independent, rather than a bit-for-bit recreation of the authors' model.

## Replay

Run with Python 3 and NumPy, pandas, SciPy, and scikit-learn:

```sh
python -m pip install -r requirements.txt
bash fetch.sh
OPENBLAS_NUM_THREADS=1 python policy.py
OPENBLAS_NUM_THREADS=1 python audit.py
OPENBLAS_NUM_THREADS=1 python decomp.py
```

`fetch.sh` downloads public [CDC NHANES files](https://wwwn.cdc.gov/nchs/nhanes/) and checks their hashes. Only analysis code and aggregate results are included here. The replay uses survey examination, phlebotomy, or fasting weights as appropriate; paired Fay replicates repeat test-budget allocation. Two implementations agree on the unrestricted weighted ranking. AI-assisted; not externally peer reviewed.
