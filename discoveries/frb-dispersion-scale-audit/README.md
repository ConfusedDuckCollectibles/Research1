# Two reproducibility checks on a fast-radio-burst cosmology analysis

**The published equations put the average cosmic dispersion in the median slot.** In the model as printed, that is an 18.3% difference at the paper's fitted scatter. At least nine bursts also meet the stated rules for both input samples. These are checks on [Liu et al. v1](https://arxiv.org/html/2612.03079v1), not a new measurement of cosmic expansion or a claim about what the authors' unpublished code did.

## The distinction matters for the baryon comparison

In eqs. (2)–(3), the average cosmic dispersion at redshift z is proportional to physical diffuse baryon density divided by h. The log-normal probability density in eq. (20), read literally, has a normal distribution of log(dispersion) centered on the logarithm of that same scale. The scale is therefore the **median**, not the arithmetic mean. For log scatter s, completing the square in the normal integral gives mean = median × exp(s²/2). The mean-normalized version of a draw with printed scale D is D × exp(s²/2).

At the two printed central values, D = 0.038 and s = 0.58, this gives about 0.04496 instead of 0.038. The paper's physical comparison value, calculated from 0.022398 × 0.94 / 0.6719, is about 0.03134. A comparison needs both figures to use the same mean convention. The calculation above uses a pair of rounded marginal central values, **not** a reconstructed posterior or its interval. If the code already centers the log-normal differently, the problem can be confined to how the equation was written. The paper's illustrated Hubble constant still assumes an energy scale; a change of units for the same likelihood cannot provide that calibration.

## An exact-name overlap under the printed rules

The [official CHIME Catalog 2 release](https://chime-frb.ca/catalogs/catalog2) yields 2,044 component rows and 1,893 distinct burst IDs before the Galactic-dispersion cut. Joining exact names to the 115 bursts in [Gao et al., Table A.1](https://arxiv.org/html/2410.03994v2#A1), inherited through [Liu et al.'s 124-event catalog](https://arxiv.org/abs/2506.03536), finds nine matches after the redshift and host-ambiguity criteria. The observed dispersion measurements agree to within 1 pc cm⁻³ for each match. All nine pass direct [NE2025](https://arxiv.org/abs/2602.11838) estimates at both 50 and 100 kpc along the catalog sightlines. No shorter aliases or date-only matches were accepted.

Eq. (16) multiplies a fluence-and-dispersion likelihood for the CHIME sample by a fixed-redshift dispersion likelihood. If a shared burst enters both terms, independent measurement noise does not make its underlying cosmic and host dispersion independent. A joint likelihood sharing the same latent burst, or an explicitly disjoint input list, would address this. The manuscript's actual event lists, implementation and fit were not obtained. The overlap above follows the printed selection rules; it does not establish the fit double-counted the bursts or measure the effect on the fit.

## Replay

Download the [20251231 CSV](https://assets.chime-frb.ca/catalogs/catalog2/releases/20251231/data/chimefrbcat2.csv) and the [Gao v2 HTML](https://arxiv.org/html/2410.03994v2). With Python and lxml installed, run:

```sh
python replay.py chimefrbcat2.csv gao.html
```

Add `--ne2025` with [MWPROP at commit b16e7ea](https://github.com/stella-ocker/mwprop/tree/b16e7ea62a97fe263441e80fe6cd08ca2e4e12e0) on the Python import path to recompute the Galactic correction. A separate parser of the Gao PDF verified all 115 source entries and an independent numerical quadrature checked the normalization. Only original audit code is included, not third-party catalogs or articles.

*Scope: AI-assisted manuscript reproducibility audit, not externally peer reviewed.*
