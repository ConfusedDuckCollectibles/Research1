# A matched test of the two Gaia DR4 Andromeda forecasts

**Reproducible conditional result, not externally peer reviewed.** The same four-galaxy model produces a close MW–M31 encounter in **9,441 of 10,000** runs with Wu et al.'s astrometry, and **zero of 10,000** with the Gaia Collaboration's all-star estimates. Swapping just the north–south component of Andromeda's motion reproduces the zero-event result. The latest Gaia release does not, by itself, choose between these analyses.

## Inputs and result

[Wu et al.](https://arxiv.org/abs/2612.10982v1) inferred Andromeda's proper motion from a cleaned sample of supergiants. The [Gaia Collaboration](https://arxiv.org/abs/2612.04025v1) fitted a broader stellar sample and reported a very different motion. [Sawala et al.](https://arxiv.org/abs/2612.07969v1) already showed that the broader-sample estimate makes it difficult to bind the Local Group with independently estimated galaxy masses. The contribution here is a paired four-body replay and isolation of the input that flips the model outcome, not the first recognition of the tension.

We held the Milky Way, LMC, halo priors, distance and radial-velocity draws, and force law fixed, and changed only the specified proper-motion inputs. A merger is the published model's close-encounter flag at 20 kpc. In these runs it was always an actual MW–M31 flag, not one galaxy disappearing into another galaxy. The default horizon is 10 physical Gyr (10.22712 code time units), with the published 10-code-unit convention tested separately. Reported counts are conditional on this dynamics model and these choices; they are not probabilities that a given stellar selection is right.

| Astrometry used | Close encounters in 10,000 | Median minimum separation over all trajectories |
|---|---:|---:|
| Wu M31, Wu DR4+VLBA M33 | 9,441 | 19.5 kpc |
| Change only M31 east–west mean | 6,046 | 19.9 kpc |
| Change only M31 north–south mean | 0 | 679.9 kpc |
| Gaia Collaboration all-star M31, Wu M33 | 0 | 703.0 kpc |
| Gaia Collaboration all-star M31 and M33 | 0 | 702.0 kpc |
| Change only M33 to Collaboration central means | 9,290 | 19.5 kpc |

Mean-only swaps retain the narrow Wu errors, isolating one coordinate without implying it is a complete fit. The full input comparisons approximate the Collaboration's asymmetric statistical and systematic intervals by adding their widths in quadrature separately on each side and scaling the corresponding half of a standard normal, truncated at two standard deviations. Covariances and stellar-selection uncertainty are not modeled. M31's declination motion changes from −24.93 to −68 microarcseconds per year, corresponding to about 160 km/s in the transverse direction at 784 kpc. This is a difference between analyses of related Gaia measurements, not two independent measurements that can be averaged simply.

As a control, substitute just the Collaboration blue-sample central M31 motion and retain the Wu uncertainties: 9,231 arrivals at 20 kpc. Substitute the Collaboration red-sample central motion in the same control: 2 arrivals. These are **central-value perturbations**, not forecasts for those subgroups; their published errors are much wider and asymmetric. The comparison points to selection or modeling as an issue to resolve, without deciding which selection gives the true motion.

## What did not flip it in these checks

With the Wu motions, using M31 mass and concentration proxies for the three NFW alternatives in [Wu et al.'s rotation-curve analysis](https://arxiv.org/html/2609.25758v1#S5.T8) yielded **92.20% to 94.83%**. We use the quoted total enclosed mass as the model's gravitating mass and simple marginal proxies, not the original posterior or a refit. The supplemental low-mass rows named `ein_mass` insert estimates inspired by alternative-profile masses **into the existing NFW calculation**. They are sensitivity cases, not Einasto orbit models.

Using the same 0.001 time step and 10 physical Gyr, the Wu result was **94.44%** with the released friction prescription and **97.43%** after clamping the negative Coulomb logarithm to zero. The negative log can turn a drag term into acceleration inside the encounter, as already noted in the [Python port's documentation](https://github.com/PSadasivam/andromeda-research/blob/b39e80f8eef0fb52e6f4c1bd91ed970045fb9ecb/docs/reproduction-log.md). The clamp is a diagnostic, not a calibrated replacement for the drag force. The release-style run reproduces exactly 9,431 events with a 0.001 step and 10 code time units (about 9.78 Gyr); the Collaboration-input run remains at zero under the same convention. Thus neither the tested mass choices nor this numerical/model sensitivity is comparable to the swap of the M31 declination estimate.

## Reproduce

Our independently written C++ integrator follows the [Sawala et al. model](https://doi.org/10.1038/s41550-025-02563-1), with the same halo prescription and background units as the released notebook. It uses time-centered kicks and drift, softened pair forces, and momentum-conserving recentering for mergers. The unmodified cases preserve frozen halo scale parameters after an absorption as in the notebook; an extra diagnostic recomputes their mass scaling. In this script 1 time unit = 0.977792221 Gyr; the 10.22712-unit run has step discretization at the boundary.

Install Python 3.12 with NumPy 2.5.5, SciPy 1.17.0, Astropy 8.0.3, Colossus 1.4.0 and six 1.17.0 in a writable environment, and run `bash run.sh` with a C++17 compiler supporting OpenMP. [Reference results](results.txt) record all tested scenarios. Numeric output files are generated locally, not downloaded.

A second reconstruction used the [public Python port](https://github.com/PSadasivam/andromeda-research/tree/b39e80f8eef0fb52e6f4c1bd91ed970045fb9ecb) of the [original notebook](https://github.com/TillSawala/MW-M31/tree/e04820ec366c57a9f03ac3af14bcf62b5467eb2e). To cross-check the first 512 trajectories in each of four cases, point `PORT_REPO` at a separate checkout of that port when running the script. All flagged trajectories agreed, and times of flagged encounters matched to floating point precision; see [the replay log](crosscheck.txt). The separately implemented input generator also reproduced the classification and event times for all 10,000 draws in six selected cases. Neither external repository's code is included here.

The key unresolved measurement is Andromeda's transverse motion under matched sky coverage, tracer selection and zero-point treatment. This calculation does not rerun either reduction of the Gaia catalog or establish the actual fate of the Milky Way. AI-assisted analysis and code; no external review.
