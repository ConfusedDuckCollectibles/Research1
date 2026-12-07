# The ACTIVE dementia follow-up gives two different age patterns

Can cognitive training delay dementia? The ACTIVE trial's 20-year
follow-up is useful evidence, but its published estimates by age do
not reconcile with those implied by the released age-interaction
model. The discrepancy matters because a subsequent paper relied on
all 12 published age-specific estimates pointing in the same direction.

## Main table versus released model

[Coe et al.](https://doi.org/10.1002/trc2.70197) describe a Cox model with
interactions between training type and age group. Main Table 3 shows
the estimated treatment hazard ratios within each age band. The
[supplementary material](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12884427/supplementaryFiles)
labels Table S3's Model 8 as the adjusted cause-specific model with
treatment-by-age interactions.

For a standard log-hazard model with treatment and treatment-by-age
terms, an older group's treatment-versus-control ratio is obtained by
multiplying the 65–69 reference treatment ratio by its age interaction
ratio. This holds with the other covariates held fixed. For memory
training at ages 75–79, the supplemental values are 0.71 and 1.65.
Their product is **1.1715**, versus **0.973** in main Table 3.
The sign of the estimated difference from 1 reverses. Rounding
cannot explain it: all values that round to the model coefficients
imply a product between **1.1597 and 1.1834**.

| Training and age | Main Table 3 | From Table S3 Model 8 |
|---|---:|---:|
| Memory, 65–69 | 0.688 | 0.7100 |
| Memory, 70–74 | 0.728 | 0.7171 |
| Memory, 75–79 | 0.973 | 1.1715 |
| Memory, 80+ | 0.998 | 0.8520 |
| Speed, 65–69 | 0.826 | 0.7900 |
| Speed, 70–74 | 0.890 | 0.8216 |
| Speed, 75–79 | 0.864 | 0.9638 |
| Speed, 80+ | 0.907 | 0.8848 |
| Reasoning, 65–69 | 0.770 | 0.8100 |
| Reasoning, 70–74 | 0.896 | 0.8505 |
| Reasoning, 75–79 | 0.862 | 1.0044 |
| Reasoning, 80+ | 0.934 | 0.8748 |

All 12 pairs have disjoint rounding intervals for the two displayed
representations. Model 8 in the supplementary Fine–Gray table (S4) is
a different estimand, but also does not reproduce Table 3. This is a
check of reported quantities, not a refit. If Table 3 uses a separate
fit or a different marginal contrast, the needed clarification is
what fit and contrast generated it. The analysis does not establish
which estimates to use, or that any training harms anyone.

## What this changes

[Dickens's reanalysis](https://doi.org/10.1002/trc2.70280) correctly notes
that the twelve estimates *in Table 3* are below 1. The displayed S3
coefficients instead imply ten values certainly below 1, one certainly
above, and one ambiguous at the available precision. In addition, three
comparisons in each age band share the same no-contact control arm;
independence of the twelve estimates should not be assumed. The original
[author reply](https://doi.org/10.1002/trc2.70290) discusses multiplicity
and interpretation; it does not provide a covariance matrix or reconcile
the age tables.

Holding the Table 3 estimates and standard errors fixed, an illustrative
Gaussian model that assigns half of the smallest effect-estimate variance
in each age band to a common control term changes the all-twelve-below-1
null probability from 0.000244 to 0.00370. It remains unusual under that
specific model. For at least ten or at least eleven below 1, the same
block model gives 0.0575 or 0.0189, respectively. These are sensitivity
calculations, not replacement trial p-values; the actual joint covariance
is unknown. The same assumed covariance changes the reanalysis's four-
degree-of-freedom Wald p-value from 0.044 to 0.284.

The separate **randomized booster comparison** among participants who
finished the initial speed training was 0.81 (0.66–1.00) in the cause-
specific model and 0.78 (0.63–0.96) in the supplementary Fine–Gray
model. Those results should not be conflated with the age-pattern
discrepancy or the selected booster-versus-no-contact comparison.
They do not by themselves show that speed boosters work better than
the other booster types: approximate direct booster contrast intervals
between the training arms still include 1 in both model specifications.
No clinical advice or new treatment-effect estimate follows from this
audit.

## Replay

Download the Europe PMC supplementary ZIP linked above. Run:

```sh
python check_tables.py supplementaryFiles.zip
python covariance.py
OPENBLAS_NUM_THREADS=1 python independent.py
```

The first script uses Python's standard library to extract numeric cells
from the supplemental tables' vector-text records and uses exact rational
rounding bounds. The results were also checked by rendering the
supplemental tables and reading the printed cells. The other replays
use NumPy/SciPy; Gaussian probabilities are cross-checked against
quadrature and simulation. No patient records, supplementary images
or article copies are included. This is AI-assisted and has not been
externally peer reviewed.
