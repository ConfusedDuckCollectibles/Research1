# What drives the apparent orbital decay of WASP-107 b?

**Two Webb transits carry the apparent decay signal.** The published timing table reproduces a period change of about −24 milliseconds per year under the quoted errors. Removing either of the two most precise measurements moves the estimate close to zero. Adding one second of timing uncertainty to the Webb measurements favors a constant period by the same model-selection criterion. These published timings do not settle whether the planet’s orbit supplies its internal heat.

## Timing check

We fit the 12 published primary transit times from [Wu et al. (2026)](https://arxiv.org/html/2601.00640v1#S3), using their [public timing table and model artifacts](https://github.com/bluecloud135/Eccentricity_WASP-107b_paper/tree/1b86939b18d363d718ec371672fa53f527338b34/1-transit%20analysis/TTV). We use centered weighted linear and quadratic fits. The published saved statistics and our independent calculation agree: with quoted time errors, `BIC(quadratic) − BIC(linear) = −2.31`, a **weak preference for the quadratic fit**. The paper describes the models as performing comparably and adopts the linear ephemeris. Its saved Bayesian log evidences are also nearly tied (−23.69 for linear and −23.93 for quadratic).

| Timing treatment | Period change, ms/year (formal 1σ) | BIC difference |
| --- | ---: | ---: |
| All 12, quoted errors | −23.77 ± 10.85 | −2.31 |
| Omit January 19, 2023 Webb transit | +4.27 ± 14.68 | +2.31 |
| Omit June 12, 2023 Webb transit | −1.06 ± 12.15 | +2.39 |
| Omit both of those transits | +5.83 ± 14.69 | +2.14 |
| One-second error floor in quadrature, all Webb visits | −10.85 ± 12.40 | +1.72 |
| Two-second error floor in quadrature, all Webb visits | −0.61 ± 13.87 | +2.48 |

Here “error floor” means extra independent scatter added in quadrature as a sensitivity test, not a finding that the instrument has a one-second bias. The uninflated quadratic residuals have χ² = 22.12 for nine degrees of freedom. Omissions diagnose leverage and are not grounds to discard valid observations. The calculation is a timing-only check, not a new reduction or a test of the transit light-curve shape.

## What this says about heat

With [Monaghan et al.’s updated orbit and masses](https://arxiv.org/html/2612.15650v1) and their adopted 0.8 Jupiter-radius emitting surface, a steady interior flux corresponding to 345 K or 460 K would require period changes of roughly −0.76 or −2.40 ms/year **if all that power currently comes from the planet’s orbit**. This follows from Kepler’s law and orbital energy: \(\dot P/P=-3L/(2|E_{\rm orb}|)\). The temperatures are inferred from atmospheric modeling, not a direct measurement of tidal power. [Sing et al.](https://www.nature.com/articles/s41586-024-07395-z) report 460 ± 40 K, and [Yu and Dai](https://iopscience.iop.org/article/10.3847/1538-4357/ad5ffb) quote the 345 K estimate from [Welbanks et al.](https://www.nature.com/articles/s41586-024-07514-w).

Timing errors in this sample are much larger than either thermal prediction. The orbit could be shrinking slowly at the required rate, or not at all at the current precision. The calculation distinguishes neither stored heat from a past migration nor other present heat sources. Stellar tides, precession, and other timing effects are not estimated here.

## Replay

```sh
curl -fL 'https://raw.githubusercontent.com/bluecloud135/Eccentricity_WASP-107b_paper/1b86939b18d363d718ec371672fa53f527338b34/1-transit%20analysis/TTV/wasp-107b/data.csv' -o timing.csv
python3 replay.py timing.csv
```

The input is pinned by SHA-256 and is not redistributed. Research1 reproducibility note prepared with AI assistance; not externally peer reviewed.
