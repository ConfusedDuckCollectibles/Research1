# Ansky’s eruption clock: keeping the higher-order timing terms

**Finding.** The 23 published Ansky eruption times still favor a positive period drift when fitted with an exact constant-drift clock. But the fitted drift is about **18–19% smaller**, and the fitted clock puts cycle 50 about **17–19 days later**, compared with a quadratic clock fitted to the same times. This difference matters when comparing clock forecasts. It does not identify what drives the eruptions.

## Two descriptions of the same clock

[Chakraborty et al., *The Astrophysical Journal Letters* 1001, L6 (2026)](https://doi.org/10.3847/2041-8213/ae548b) give 23 dated 2025–2026 peaks with assigned cycle numbers in Table 1. Section 3 describes the secular timing term carried to quadratic order. The paper also considers alternatives, including a long oscillation for which the same local curvature can arise. This check asks how much of the extrapolation depends on the quadratic truncation itself.

If the instantaneous period is P(t) = P₀ + d(t−t₀), the continuous cycle coordinate N obeys dt/dN = P(t). Integrating gives

- **Exact constant temporal drift:** t(N) = t₀ + P₀ [exp(dN)−1]/d.
- **Quadratic through second order:** t(N) = t₀ + P₀ [N + dN²/2].

The two agree locally but are not interchangeable over many cycles. In the quadratic clock the implied instantaneous temporal drift is d/(1+dN), rather than a constant d. For example, setting P₀ = 9.50 days and d = 0.0167 days/day as in the paper’s quoted rounded example for model 1, the exact expression puts cycle 30 **13.58 days later** than the quadratic *without* refitting. That is a same-parameter diagnostic, not the difference between best fits.

## Refit both before extrapolating

We fit all 23 Table 1 times with the authors’ reported cycle assignments, including the gap before cycles 27, 28, and 30. We refit t₀, P₀ and d for each clock; in a sensitivity run we add sine and cosine terms with a common free period in cycle number. These are independent fits, not a claim to reconstruct the authors’ optimizer or their quoted reduced chi-square. The primary calculation uses the appropriate side of each printed asymmetric error according to the residual. Equal weights and averaged errors give the same qualitative outcome.

| Fit with asymmetric errors | Quadratic slope (days/day) | Exact slope (days/day) | Timing RMS, quadratic → exact | Exact forecast later at cycle 50 |
|---|---:|---:|---:|---:|
| Secular term only | 0.01643 | 0.01358 | 0.586 → 0.412 days | 17.99 days |
| With a short sinusoid | 0.01704 | 0.01392 | 0.276 → 0.209 days | 18.68 days |

Across the three weighting rules and both model variants, the exact-clock fit lowers the slope by **17–20%** and puts cycle 50 **16.80–18.68 days later**. At the last fitted cycle, 30, the two refitted clocks differ by only 0.42–0.74 days. Thus the large same-parameter discrepancy at cycle 30 is largely absorbed by refitting, while the difference reappears upon moving beyond the last fitted cycle. Neither extrapolation is a verified future eruption date; cycle assignments across gaps and unmodeled changes can shift it.

The positive drift survives this particular change of timing formula. Smaller residuals in this comparison do not establish an exactly constant temporal drift, nor select between a binary black hole, precession, or another physical mechanism. Recent dynamical descriptions such as [arXiv:2612.16799](https://arxiv.org/abs/2612.16799) and [arXiv:2612.07076](https://arxiv.org/abs/2612.07076) were not refitted here. A comparison against such models should state which phase law and cycle assignments are being extrapolated.

## Reproduce

Run `python3 check.py` with NumPy and SciPy. The script checks the simple fits with an independent weighted linear solution profiled over the derivative, and prints all sensitivity fits. Numeric times and uncertainties in the script come from Table 1 of Chakraborty et al., credited above (CC BY 4.0); no figure or observing files are redistributed. This is an AI-assisted reanalysis and has not been independently peer reviewed.
