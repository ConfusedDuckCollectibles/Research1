# Two velocity-frame inconsistencies in the Radcliffe Wave data release

**Scope:** Reproducibility audit of Wang et al., [*Superbubble breakout shapes the Milky Way and the Radcliffe Wave*](https://doi.org/10.1038/s41586-026-11364-z), using the authors' [V1.0 code and data](https://github.com/Grapeknight/milky-way-open-superbubbles/releases/tag/V1.0). This is not a new model of the Wave or a verdict on whether stellar feedback formed it.

## What changed

1. **Figure 3b combines velocities corrected for two different estimates of the Sun's motion.** [Konietzka et al.](https://arxiv.org/abs/2402.12596) define their published Cartesian velocities as heliocentric velocities plus `(10.0, 15.4, 7.8)` km/s. Wang et al. add `(11.1, 12.24, 7.25)` to the Hunt velocities but copy all 125 Konietzka objects' positions and velocities unchanged into the released combined table. To put the two inputs on one convention, add `(1.10, -3.16, -0.55)` km/s to the Konietzka rows. Of the 111 objects plotted, that moves 93; six along-slice, one normal, and six vertical components strictly reverse sign, with one additional vertical component moving from zero. The pooled mean along-slice velocity moves from +1.80 to −0.03 km/s, but the descriptive normal-velocity slope barely changes (−25.40 to −25.22 km/s per kpc). The visually prominent gradient is not explained away by this correction.

2. **The released G1 traceback ran with the opposite sign for the Sun's radial peculiar motion from the one used to correct the Hunt catalog.** In [galpy's Orbit convention](https://docs.galpy.org/en/latest/reference/orbitinit.html), the first `solarmotion` entry is `-U`. The authors' standard heliocentric-to-LSR conversion adds +11.1 km/s to U, so the matching galpy value is −11.1. Instead, scripts 14, 15 and 17 pass +11.1. For G1, two checks show this is not just a source-code discrepancy: a fresh integration reproduces archived positions within 0.00049 pc at all seven sampled times, and differentiating the archived positions without galpy gives an initial X velocity near catalog U minus 11.1, not U plus 11.1 (with a small Galactocentric axis-tilt effect).
   
   At 20 Myr, among the 400 clusters at least that old, changing only the sign moves positions by **481 pc RMS** in the fixed frame. Most of that is a shared translation: remove the mean shift, and the residual is **11.9 pc RMS**. Fixing the catalog conversion as well gives **16.2 pc RMS** after the mean shift is removed. At 10 Myr the corresponding centered numbers are 1.4 and 11.1 pc. Centering by the mean provides a descriptive measure of changes in relative geometry, not a rerun of how the study finds groups. Treating the full 481 pc shift as a change in cluster separations would be wrong.

We held object membership and the Galactic potential fixed. We did not refit the gas geometry, rerun the clustering, or measure a change to the paper's main physical conclusion. Numerical G1 results do not establish equivalent sensitivity for G2 or the auxiliary traceback.

## Replay

No third-party data are redistributed. Python 3.12 with NumPy is enough for Figure 3 and the independent derivative check. The full integration additionally uses galpy 1.12.2 and Astropy 8.0.3. From the [release](https://github.com/Grapeknight/milky-way-open-superbubbles/releases/tag/V1.0), download results 1 and 2 (about 2 GB combined); call them `results1.zip` and `results2.zip`. Extract:

```sh
mkdir -p inputs
curl -fL https://dataverse.harvard.edu/api/access/datafile/7211931 -o inputs/clusters.tab
unzip -p results1.zip '*/Hunt_Konietzka_master_table_compact_columns.csv' > inputs/master.csv
unzip -p results1.zip '*/14_g1_traceback_clustering/G1_family_labels.csv' > inputs/labels.csv
unzip -p results2.zip '*/14_g1_traceback_clustering/G1_orbits_55Myr.npz' > inputs/orbits.npz
python replay.py inputs --orbits
python check_initial_velocity.py inputs
```

Use `python replay.py inputs` to skip orbit integration. [Expected output](results.txt). Source comparison and orbit integrator reproduce the released read-only inputs; neither runs upstream scripts.

| Input | SHA-256 |
| --- | --- |
| Harvard `clusters.tab` | `6f980cc9ea64b3e4ed7f77514f3ef1940d2660941db940ff8a939a7d0c2bf522` |
| `master.csv` | `16565e62a3c547d7ae9d34dd829c5d965ac10edb7b0d4201bf706f5f217d6b16` |
| `labels.csv` | `80a6ccf3b9bc38844400e7156e0912558d2f29d374be8f59dd2ce74c88d05228` |
| `orbits.npz` | `f1d5a49a34b550a91d98922c599cd117387ee566c77f920e3bbef007305b318e` |

Source checkpoints: [Konietzka catalog and paper](https://doi.org/10.7910/DVN/XSCB9N); Wang v1.0 [catalog conversion](https://github.com/Grapeknight/milky-way-open-superbubbles/blob/4650464f10c5062efa421c0fd4a39d9392aa7690/13_YSO_traceback_inputs.py), [Figure 3 slice](https://github.com/Grapeknight/milky-way-open-superbubbles/blob/4650464f10c5062efa421c0fd4a39d9392aa7690/23_RW_cross_sections.py), and [G1 traceback](https://github.com/Grapeknight/milky-way-open-superbubbles/blob/4650464f10c5062efa421c0fd4a39d9392aa7690/14_G1_YSO_traceback.py).
