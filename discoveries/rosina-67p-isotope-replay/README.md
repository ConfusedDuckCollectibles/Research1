# Can the published Rosetta isotope table be rebuilt from its supplement?

**No, not by averaging the released rows.** For the 442 distant, post-perihelion observations used in a 2024 paper's estimate of comet 67P's water, the paper's public CSV reproduces all three reported errors of the mean at printed precision, but none of the three reported isotope-ratio means. This is a reproducibility check, not a new measurement of the comet.

| Ratio | Published mean | Mean of the public CSV rows | Published error of the mean | Recomputed error |
|---|---:|---:|---:|---:|
| D/H | 2.59 × 10⁻⁴ | 2.21081 × 10⁻⁴ | 9.73 × 10⁻⁷ | 9.72758 × 10⁻⁷ |
| ¹⁶O/¹⁷O | 2,214 | 2,602.41 | 8 | 8.353 |
| ¹⁶O/¹⁸O | 392 | 516.51 | 2 | 1.708 |

The published values are the **post-perihelion, >120 km** row of Tables S7–S9 in [Mandt et al., *Science Advances* (2024)](https://doi.org/10.1126/sciadv.adp2191); see the [NASA-hosted supplement](https://ntrs.nasa.gov/api/citations/20240014641/downloads/Updated_DtoH_Supplementary_Materials_Oct2024.pdf). These are the values the paper uses to characterize the nucleus, rather than averages over the whole mission. The released [Data S1 archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC11559612.1/sciadv.adp2191_data_s1.zip) contains 4,236 rows. Selecting timestamps from 2015-08-13 onward with cometocentric distance strictly above 120 km gives exactly 442, from August 17 to November 15, 2015. Moving the cutoff from August 8 to August 17 changes none of those rows. The sample's D/H standard deviation is 3.218 × 10⁻⁵, compared with the table's 3.63 × 10⁻⁵; the table uses the spread of observations, not just the smaller propagated error, when characterizing the nucleus.

## Could weighting the same rows explain this?

Not if the row values and their independent errors are used unchanged and the reported uncertainty is the propagated error of the weighted mean. Write the weights as wᵢ, the ratios as xᵢ and their quoted errors as σᵢ. Impose ∑wᵢ = 1 and ∑wᵢxᵢ = μ. Minimize ∑(wᵢσᵢ)² under those two constraints. Allowing **signed** weights, which only makes the bound more permissive, gives:

```text
S0 = sum(1/sigma_i^2)
xc = sum(x_i/sigma_i^2) / S0
C  = sum((x_i-xc)^2/sigma_i^2)
minimum variance = 1/S0 + (mu-xc)^2/C
```

Even choosing μ to be the nearest point in the rounded printed mean's interval, the minimum standard errors are **1.53945 × 10⁻⁶, 10.4278 and 4.0776**, respectively. All exceed the upper rounding bounds of the printed errors. The two implementations compute this bound using different algebra and arithmetic.

## Reproduce

```sh
curl -fL https://pmc-oa-opendata.s3.amazonaws.com/PMC11559612.1/sciadv.adp2191_data_s1.zip -o data-s1.zip
python3 replay.py data-s1.zip
unzip -p data-s1.zip adp2191_data_s1.csv > data-s1.csv
node check.mjs data-s1.csv
```

Both scripts pin the input by SHA-256; neither redistributes the observations. The results were also checked against the byte-identical archive served through Europe PMC and the printed rows in both copies of the supplement.

**Scope.** The paper may have used a different version of the data or applied a transformation not included in Data S1. Without that intermediate data or code, this check cannot establish which numbers represent the nucleus, or how much water comets contributed to Earth. [Müller et al. (2026)](https://doi.org/10.1051/0004-6361/202661244) separately reanalyzed the Rosetta spectra with a different model; this is not a replay of that study. This independent, AI-assisted audit has not been reviewed by the authors or peer reviewed.

