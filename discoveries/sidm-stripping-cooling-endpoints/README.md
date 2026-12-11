# Tidal stripping can reverse a dark-matter cooling approximation

**Using a subhalo's present-day velocity does not always make predicted dark-matter cooling weaker.** In the fixed-energy-loss model used by Roy and Nadler, using today's velocity gives a *larger* predicted collapsed fraction than using the velocity at accretion in one test mass decade. For their dark-fermion cooling model, the effect goes the other way in the same catalogue. Neither endpoint by itself supplies the actual collapse history.

## What was tested

[Roy and Nadler, arXiv:2612.15647v1](https://arxiv.org/html/2612.15647v1), §VI, use the subhalo's current maximum circular speed when applying the dissipative correction. The paper's rationale for treating this as conservative is that stripping typically lowers this speed, increasing the effective elastic cross section and decreasing the ratio of dissipative to elastic scattering. That sign is correct **if the velocity argument of the cooling function is held fixed**. The [released analysis, cells 16–17 and 35](https://github.com/sandipmroy/dissipative_sidm_analysis_scripts/blob/939b502567790a81a222619a2944cc138528286b/dissipative_sashimi_analysis.ipynb), however, evaluates **both** arguments at the current speed. The cooling argument can move in the opposite direction.

We kept each subhalo's present-day mass, elastic collapse clock and abundance weight fixed. Only the two velocity-dependent inputs to the dissipative correction were changed together, first to the current speed, then to the accretion speed from the same [SASHIMI-SIDM method](https://arxiv.org/abs/2403.16633). This does not recompute tidal survival or dynamical evolution.

## Why the sign can change

In the fixed-energy-loss model the cooling factor has the form `g=u(1+u)exp(-u)`, with `u=(v_loss/v_core)^2`. Because it has a peak rather than rising monotonically, stripping can move a halo **closer** to the more efficient cooling range even while its elastic cross section rises.

For the Figure 6 fixed-energy-loss parameters, an illustrative 45 → 30 km/s speed change increases the effective elastic cross section by a factor of 1.458, but **lowers** the dissipative-to-elastic collapse-time ratio from 0.40659 to 0.34911. A lower ratio means stronger acceleration. At 20 → 12 km/s, the same parameters instead raise the ratio from 0.37906 to 0.84197. These examples agree with independent integrations of the thermal cross section and collapse-time integral. They remain in the fitted weak-dissipation parameter range. This is not a claim that either pair describes a particular observed subhalo.

For dark-fermion cooling, with the same velocity-dependent elastic cross section and a fixed positive energy-loss scale, the cooling factor increases monotonically with speed while the elastic cross section decreases. Thus on objects with smaller present-day speed, both changes consistently weaken the present-day correction in this framework.

## Catalogue sensitivity

We keep both endpoints inside the quoted parameter cuts relevant here: dissipative-to-elastic ratio (including the conductivity factor) between 0.00167 and 0.5, and threshold ratio `v_loss/v_s` no greater than 1.5. The check concerns present-day masses between 10⁹ and 10¹⁰ solar masses and a Milky Way-mass host, not all galaxies. Fractions are abundance-weighted outputs of the semi-analytic grid, not observational frequencies or binomial samples. The release includes sensitivity to grid resolution, which matters for rare collapsed subhalos. No circular speed history is inferred from these two endpoint calculations.

| Cooling model (Figure 6 parameters) | Current speed | Accretion speed | Current / accretion |
|---|---:|---:|---:|
| Fixed energy loss, full grid | 0.431% | 0.334% | 1.29 |
| Fixed energy loss, reduced grid | 0.488% | 0.295% | 1.65 |
| Dark fermion, full grid | 0.680% | 2.619% | 0.26 |
| Dark fermion, reduced grid | 0.714% | 2.647% | 0.27 |

In the full grid (500 initial mass samples, 20 Hermite nodes and redshift spacing 0.01), all included weighted rows in this mass decade pass the endpoint cuts, for both parameter sets. Approximately 71.4% by weight have a lower present-day speed and stronger fixed-energy-loss correction. The change in the weighted fraction classified as collapsed is only **0.097 percentage points** for fixed energy loss but goes in the opposite direction to the claim; for dark fermion the change is **−1.940 percentage points**. Grid refinement changes the sizes but not these signs. The same fixed-energy-loss model gives the conservative direction at lower masses, so neither sign applies across the population. See `check.out` for coverage and additional mass bins; the lowest bin includes only the part within the specified cuts.

This removes a one-sided interpretation of the endpoint approximation, not the underlying evidence that adding cooling can shorten collapse for fixed halo conditions. It does not identify any dark-matter particle, recalculate the paper's hydrodynamic simulations, or establish the bias of a full orbit-dependent calculation. The next test is to apply a time-dependent cooling correction along the same surviving halos' histories and compare with independently simulated stripped halos.

## Replay

The no-data test `python3 check.py` uses NumPy and SciPy. It cross-checks the elastic average computed as a positive one-dimensional integral against the published exponential-integral expression and a separate angle-and-speed integration; the collapse-time ratio is checked by two integration variables. For the monotonicity check, the elastic average is proportional to the integral of `u exp(-u)/(1+(1.28 V/w)^2 u)^2` for `u>0`; it decreases pointwise with speed. The catalogue is generated from the published notebook's class definitions without redistributing its code or simulation data. To reproduce it, download the pinned file and verify its checksum before executing `catalog.py` (the script also checks it). The catalogue command loads that exact public model cell and uses equivalent NumPy expressions for two optional NumExpr evaluations.

```sh
curl -fLsS https://raw.githubusercontent.com/sandipmroy/dissipative_sidm_analysis_scripts/939b502567790a81a222619a2944cc138528286b/dissipative_sashimi_analysis.ipynb -o dissipative_sashimi_analysis.ipynb
echo '6ef29e19c787daef8815960fd2588e8ed159e649c8262f5e18e0557886c03b07  dissipative_sashimi_analysis.ipynb' | sha256sum -c
OPENBLAS_NUM_THREADS=1 python3 catalog.py 12 300 0.022 refined.npz
OPENBLAS_NUM_THREADS=1 python3 catalog.py 20 500 0.01 full.npz
OPENBLAS_NUM_THREADS=1 python3 check.py refined.npz full.npz
```

Prepared with AI assistance. Independent model sensitivity check; not externally peer reviewed.
