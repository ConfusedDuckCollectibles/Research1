# A one-step forecast can improve while its response to an intervention gets worse

We reconstructed the two-scale Lorenz-96 system in [Barnes & McKinnon, arXiv:2612.03601](https://arxiv.org/abs/2612.03601) and tested a different, deliberately small surrogate. **Eight sampled states were enough to calibrate its mean intervention response, but the same correction worsened one-step predictions on ordinary coupled trajectories.** This is a test of how to evaluate a surrogate, not a climate projection.

## What we measured

The emulator regresses the next change in each regional fast-variable mean on coarse inputs, regional forcing, and optionally the previous fast state. Both rollout history and natural trajectories come from the stated ODEs. We split 16 separately initialized trajectories into 12 for calibration and four for held-out evaluation. The truth for an intervention is a fresh integration with the focal region's forcing changed but the starting fast state fixed.

In each of three training resamples we added a causal anchor from **eight global states**. Each state contributes eight regional symmetric forcing contrasts at ±0.15: 64 pairs, or 128 one-step integrations. We set only the focal forcing slope to their mean and refit the remaining linear coefficients (equivalently, keep the forcing residual after projecting out the other regressors). We tested using larger changes of ±2, on different trajectories.

| Coarse features | Passive slope as fraction of true mean | Held-out intervention RMSE, passive → anchored | Held-out natural-input MSE cost of anchoring |
|---|---:|---:|---:|
| Current state | 21.4–22.2% | 0.01508–0.01523 → 0.000148 | +36.7–37.5% |
| Current and previous state | 14.0–14.9% | 0.01650–0.01667 → 0.000148 | +193–196% |

Reported ranges are resamples, not confidence intervals; they reuse the same held-out trajectories. The passive history model forecasts ordinary one-step changes better but responds even less realistically when forced. The same tradeoff persists if the forcing is held fixed in both the ordinary training and ordinary test targets (about +38% and +201% MSE with the anchor). All comparisons describe this surrogate and its input set, not an intrinsic price of causal accuracy in a better-specified model.

## Checks and limits

- Integrated tangent equations, centered perturbations, and a separate adaptive ODE solver agree on the sampled physical mean, about **0.004846 fast units per forcing unit**, consistent with the preprint. The true slope varies across states. A fixed anchor largely fixes the **mean**, not every response.
- A simple state-dependent slope fit using three coarse boundary features and eight calibration states lowered held-out slope RMSE only modestly relative to an oracle constant: **3–6%**. The label source here is the physical perturbation, not the paper's neural model.
- For a region beginning at fast cell (a), the expansion of the mean local derivative through second order is (Delta+Delta^2[-10-(100/32)(y_{a+30}-y_{a-1}-y_a)]/2). The nonlinear interior contributions cancel in the region mean at this order. A separate calculation from the full Jacobian matches that edge formula to numerical precision; higher-order terms remain relevant at the chosen step.
- No paper model weights were used or reproduced. No coupled rollout, realistic weather or climate skill, or transfer to another model class is established.

## Reproduce

Requires Python, NumPy and SciPy. Run `python cases.py` to generate the toy trajectories locally, then `python verify.py`, `python sparse_audit.py`, `python clamp-audit.py`, and `python heterogeneity.py`. Setting `OPENBLAS_NUM_THREADS=1` is sufficient for the regression replay. No source datasets or model weights are needed.
