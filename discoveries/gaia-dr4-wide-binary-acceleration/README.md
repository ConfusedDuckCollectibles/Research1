# Gaia DR4 detects unexpected motion in a wide-binary gravity test

One of the two star pairs driving a reported departure from Newtonian gravity contains a star whose position is measurably curving over the Gaia mission. The visible wide companion is too far away to cause that curvature. This makes the pair a poor clean two-body test unless the extra motion is modeled. It does **not** show that Newtonian gravity explains the study's full sample.

## What we checked

[Chae et al., version 4](https://arxiv.org/html/2601.21728v4#S3.T3) identify pair **#59** (HD 189739 / HD 189760) as one of the two systems dominating their result. Their Table 3 gives a projected separation of **5,786 AU**, an observed speed of **0.945 ± 0.039 km/s**, and a Newtonian escape-speed ceiling of about **0.818 km/s**. The study used Gaia DR3 astrometry. We matched its two listed stars through the official DR3-to-DR4 crossmatch and read the new catalog and the underlying [Gaia DR4 acceleration table](https://doi.org/10.17876/gaia/dr.4/50).

| Quantity | Result |
|---|---:|
| Star B, Gaia DR4 source ID | `4235731867269159680` |
| Astrometric model selected in the main catalog | `nss_acceleration_astro` |
| Model in the underlying table | `JerkColour`, flags 0 |
| Sky acceleration, RA and Dec | −0.16948 ± 0.00843, +0.00453 ± 0.00598 mas/yr² |
| Gaia's model significance field | 20.31 |
| Largest Newtonian sky acceleration the visible wide star could supply | 0.0000129 mas/yr² |
| Measured acceleration divided by that upper bound | about **13,100** |

The acceleration ceiling uses the study's 1.10-solar-mass estimate for the *other* star, the **projected** separation as the minimum possible separation, and the DR4 distance. We checked the same ratio independently by converting the measured angular acceleration to linear acceleration in SI units and comparing it with (GM/r^2). Neither a modest stellar mass error nor a gravity boost of order 1.6 can account for a difference of this size. The [Gaia model documentation](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_models.html) describes these solutions as fitting nonlinear astrometric motion. The usual single-source fit has RUWE 1.22, below a common 1.4 screening cut; that cut is not a substitute for checking the newer acceleration solution.

## What it does not establish

A closer unseen companion is one explanation, but the acceleration fit does not itself identify a companion or supply a unique orbit or center-of-mass velocity. Gaia DR4's radial-velocity difference is **−1.084 ± 0.229 km/s** (wide A minus B, without a stellar line-shift correction); it does **not** remove the velocity discrepancy. The new observation calls into question the clean two-body interpretation, not the existence of the published speed measurement. No revised gravity fit was run; the other dominant pair is not excluded by this check. New orbit-constrained astrometry and spectroscopy are needed to determine how much of the apparent wide-pair velocity is due to the extra motion.

## Reproduce

Install `pyarrow` and run `python replay.py`. The script fetches the public ESA bulk-data shard, selects the exact source, checks its catalog identity, and reproduces the acceleration ceiling and velocity difference. The retrieved shard's SHA-256 is `fade73025a4cd2134396226bf45835c7c6d4359bdad0e28add790d59a0d6ada8`. The observations are linked, not redistributed. This Research1 note and replay were prepared with AI assistance and have not been externally peer reviewed.

This work made use of data from the European Space Agency mission [Gaia](https://www.cosmos.esa.int/gaia), processed by the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium). DPAC funding was provided by national institutions, particularly those participating in the Gaia Multilateral Agreement.
