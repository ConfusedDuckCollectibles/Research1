# Checking CORDIOPREV’s crude-rate confidence intervals

**Reporting audit · December 1, 2026 · Not peer reviewed**

The CORDIOPREV trial reported fewer cardiovascular events in the Mediterranean-diet group. Its published confidence intervals for the two crude event rates, however, are about 30 times narrower than the standard count-based intervals reconstructed from the paper's own numbers.

| Trial group | People with the primary outcome | Published crude rate (95% CI) | Reconstructed Poisson rate (95% CI) |
| --- | ---: | ---: | ---: |
| Mediterranean diet | 87 of 502 | 28.1 (27.9–28.3) | 28.1 (22.5–34.7) |
| Low-fat diet | 111 of 500 | 37.7 (37.5–37.9) | 37.7 (31.0–45.4) |

Rates are per 1,000 person-years. The counts, rates and printed intervals appear in the abstract and Results of the [CORDIOPREV report](https://doi.org/10.1016/S0140-6736(22)00122-2); see [the published article PDF](https://eas-society.org/wp-content/uploads/fluentform/ff-4f4088e6e0b082e8c42b990d1712d7a4-ff-CORDIOPREV-LANCET-manuscript.pdf). The primary endpoint combined cardiovascular death, myocardial infarction, ischemic stroke, peripheral artery disease and revascularization.

## How to reproduce the comparison

The two printed counts and rates imply approximately 3,096 and 2,944 person-years. Infer each exposure from its count divided by the rounded rate, then invert Poisson tails using the standard [Garwood method](https://doi.org/10.1093/biomet/28.3-4.437) to get a benchmark interval for that crude rate. Recalculating across all exposures allowed by rounding the rates to one decimal place hardly changes the endpoints. The expected interval widths are 30.4 and 36.0 times the printed widths, respectively.

Run `node replay.cjs` with Node.js. It cross-checks Poisson tail inversion by separately integrating the corresponding gamma densities. See [expected.json](expected.json). These reconstructions are conditional on a conventional count model and inferred person-time, not participant-level estimates or an official correction. The report did not give a dedicated method for computing the printed crude-rate intervals in the sections we checked, so this audit does not identify their source.

**What stays the same:** the paper reports a log-rank p-value of 0.039 and an unadjusted hazard ratio of 0.745 (95% CI 0.563–0.986) for the randomized comparison. Those time-to-event estimates are separate from either arm’s crude-rate uncertainty. Overlap of the reconstructed arm-level intervals does not test the randomized comparison. No participant-level data were used and this audit does not make a treatment or dietary recommendation.

Prepared with AI assistance for Research1.
