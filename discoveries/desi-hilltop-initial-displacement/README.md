# A reproducibility check on a DESI dark-energy example

**The starting field value printed for the best-fit example is too small to produce the field motion also printed for that example.** This is a check of the paper's stated equations and numbers, not a reanalysis of the data or a determination of the fate of the universe.

## What we checked

[Gialamas, November 2026, §4](https://arxiv.org/html/2611.40843v1#S4) reports a canonical scalar starting at rest at a displacement of about 10^(-46.1) in reduced Planck units. The [underlying paper, Table 1 and §III.2](https://arxiv.org/html/2506.21542v2#S3.SS2), gives the same initial displacement, a matter fraction of 0.320 and squared mass magnitude 2,950 in Hubble units. The potential height is 2.27 and its present value is 1.21 in the stated potential units. The two accounts describe the field as having crossed its minimum by today. Those numbers cannot all describe the same solution of the stated flat, expanding model.

## A bound that doesn't require reconstructing the fit

Use dimensionless time τ = H₀t, field x = φ/Mₚ, potential u = V/(H₀²Mₚ²), and M = |m²|/H₀². The paper's force is Mx − Lx³ with L positive. Before the first crossing of its positive minimum location v, x is positive and nondecreasing: its equation can be written as d(a³x′)/dτ = a³(Mx − Lx³) ≥ 0. Here primes denote derivatives in τ and a is the scale factor. Expansion gives nonnegative Hubble friction, so x″ ≤ Mx. With zero initial velocity, comparison with the frictionless linear equation gives x(τ) ≤ xᵢ cosh(√M(τ−τᵢ)). For example, apply the positive Green function sinh(√M(τ−s))/√M to the difference of the two equations.

Even using only a conservative pressureless matter fraction 0.31, the equation for H gives H/H₀ ≥ √0.31·a⁻³⁄² before any attempted crossing of u = 1.21, while all other energy terms are nonnegative. It follows by integrating dτ/da = 1/(aH/H₀) that the time available from any starting scale factor to a ≤ 1 is less than 1.2 Hubble times. The 0.31 floor leaves room below the reported 0.320 for the neutrino contribution; the numerical integration uses a simple matter-plus-radiation budget rather than a neutrino fit.

Using M ≤ 3,000 and xᵢ ≤ 10⁻⁴⁶, one obtains x < 10⁻¹⁷, since √M < 55 and exp(66) < 10²⁹. This is also a bound on any attempted first passage of x = 0.02, safely below the reported minimum location near 0.039 and above the bound. Thus the field stays in the regime used for the comparison, and u(0)−u(x) ≤ Mx²/2 < 1.5×10⁻³¹. The printed change is about 1.06. Using the central rather than widened matter and mass values gives a looser-than-dynamical upper bound of 2.51×10⁻¹⁹ on the field today; reaching a potential of 1.21 would require a field of at least 0.0268, over 17 orders of magnitude larger.

The positive quartic contribution and Hubble friction can only decrease the initial descent relative to our upper bound. No choice of start time within the stated expanding history makes its age exceed the limit used here. The bound does not assume which oscillation branch or shooting method was intended.

## Replay and scope

- `python bound.py` checks the conservative bound with exact integer/rational comparisons and prints its tighter numerical versions.
- With NumPy and SciPy installed, `python integrate.py` independently integrates the printed starting value in scale-factor and proper-time variables. The two solvers give a field near 5.8×10⁻²⁷ at present for the example matter and radiation budget. The potential stays at 2.27 to floating-point precision. This is a forward check of the printed input, not a normalized fit or a claim that the example reproduces the original likelihood.
- The paper's 93.8% result is a posterior under its model and priors. This check does not recalculate or invalidate that posterior, identify a corrected starting value, or determine whether the discrepancy is a reporting, unit-convention or numerical issue. Releasing the precise best-fit inputs and shooting code would let readers distinguish those explanations.

Original AI-assisted audit, not externally peer reviewed. No third-party code, data, or figures are included.
