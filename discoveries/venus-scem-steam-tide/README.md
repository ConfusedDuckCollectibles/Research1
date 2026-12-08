# The released Venus model does not vary the steam tide

**Two sensitivity tests in the paper cannot be regenerated from the released inputs and solver as written.** This is a source-level reproducibility finding, not a retraction of the baseline result or a claim about whether Venus once had oceans.

In [Salazar and Wordsworth, Nature Astronomy (2026)](https://doi.org/10.1038/s41550-026-03020-3), atmospheric tides interact with spin and cloud cover. [Supplementary Section 5.5, Figure 8 and Table 1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41550-026-03020-3/MediaObjects/41550_2026_3020_MOESM1_ESM.pdf) describe two extra scenarios, with steam-stage tide amplitudes of 500 and 4,000 Pa. The supplement reports latest modeled habitable times of approximately 3.5 and 4.5 billion years ago, respectively, for cases ending with modern Venus-like spin. Table 1 also reports different final-spin distributions.

## What the released code does

At [the pinned public release](https://github.com/andreamsalazar/Venus_SCEM/tree/ded764d32ee12936e36af0c422cd8e3d3c2cf63e), the [baseline input](https://github.com/andreamsalazar/Venus_SCEM/blob/ded764d32ee12936e36af0c422cd8e3d3c2cf63e/model/venus_run_input) and both sensitivity inputs ([500 Pa](https://github.com/andreamsalazar/Venus_SCEM/tree/ded764d32ee12936e36af0c422cd8e3d3c2cf63e/sensitivity_tests/qsteam_500), [4,000 Pa](https://github.com/andreamsalazar/Venus_SCEM/tree/ded764d32ee12936e36af0c422cd8e3d3c2cf63e/sensitivity_tests/qsteam_4000)) differ only in the lower and upper bounds for the steam shortwave optical depth. Both bounds are set to the same value within a case: 10 (baseline), 1.8 (500-Pa directory), and 0.95 (4,000-Pa directory). Neither sensitivity directory supplies a replacement evolution solver.

The [shared solver’s steam derivative](https://github.com/andreamsalazar/Venus_SCEM/blob/ded764d32ee12936e36af0c422cd8e3d3c2cf63e/model/run_Venus_evolution.py#L235-L299) accepts the steam optical-depth argument but never reads it; it integrates gravitational and core–mantle torques, with no steam thermal-tide term. The argument is passed through to that derivative and separately saved in the output metadata. Changing it alone cannot change the trajectory.

The independent checks were:
1. Parse the solver's Python syntax tree to trace each load of the argument, and compare the three input vectors field by field.
2. Run the released evolution function for **12 matched initial states**, once at each optical depth. All **36 runs** completed. For each matched trio, the full 4,600-sample rotation, obliquity, habitability and pressure arrays were exactly equal across settings.

These results are consistent with the released baseline treating the steam tide as negligible. They do not establish which source revision or private configuration produced the [archived outputs](https://doi.org/10.5281/zenodo.22646405); we did not independently authenticate or replay the archived sensitivity trajectories. The result identifies a specific missing piece for reproducing the published sensitivity claims: the implementation that actually applies the nonzero steam-stage torque, with the corresponding parameter mapping. We make no inference about whether the reported differences would hold with that code.

## Replay

With Python, NumPy, SciPy and pandas:

```sh
git clone https://github.com/andreamsalazar/Venus_SCEM.git
git -C Venus_SCEM checkout ded764d32ee12936e36af0c422cd8e3d3c2cf63e
OPENBLAS_NUM_THREADS=1 python audit.py Venus_SCEM
```

The harness checks the source signature and changes only one-element-array extraction for NumPy compatibility, skips unused plotting imports and the batch loop, and executes only the evolution functions with fixed inputs. It does not launch the authors’ cluster scripts or query private data. The supplement file checked has SHA-256 `a1656f3f2c69ce73fbf701f31457315ffa702201dd1f4b713a64a834415b8681`. This independent check has not been externally peer reviewed.
