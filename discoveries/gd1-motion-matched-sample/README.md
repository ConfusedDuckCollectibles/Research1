# The two GD-1 proper-motion panels use different stars

The GD-1 stream has a broad group of stars around its thin central track.
Their motions can help distinguish a compact dark-object encounter
from other explanations, including a former host galaxy. This check
isolates an issue with the observational evidence; it does not identify
the cause of the stream's features.

## What the released figure samples show

In §5.2 and Figure 13, [Jarvis et al.](https://arxiv.org/abs/2604.20958v1)
compare motion along the stream with motion across it after discussing
a relaxed cut on the along-stream motion. The two associated FITS tables
in the [version 3 data release](https://doi.org/10.5281/zenodo.19889980)
contain **1,303** along-stream rows and **696** across-stream rows.
Only **609** objects are in both, matched by their exact coordinate keys.

| Figure sample | Shared | Only in that sample | Exclusive offsets below −2 / above +2 mas/yr |
|---|---:|---:|---:|
| Along-stream motion | 609 | 694 | 32 / 662 |
| Across-stream motion | 609 | 87 | 68 / 19 |

Interpolating the supplied tracks, all shared rows are within ±2 mas/yr
in both components, and every exclusive row lies beyond ±2 in the
component shown. This is the pattern expected from relaxing only the
displayed component's cut in each panel. It is not a comparison of both
components for the same set of stars. In particular, **none of the 24
objects outside the negative along-stream cut in the region described
in the text appears in the across-stream panel's table**. Here that
region is implemented as −50 < phi1 < 0 degrees and −10 < mu1 < −7
mas/yr.

## Measuring the omitted component on the same stars

We restored the sky latitude by adding the supplied stream track to the
Figure 13 phi2 column (it contains the residual, shown by 588 exact
matches to Table 7). The separately archived
[Gaia DR3 catalog](https://cdsarc.cds.unistra.fr/viz-bin/cat/I/355)
via VizieR returns a usable nearest counterpart for all **28** negative
outliers with −60 < phi1 < 0, including all 24 in the narrower region
above, and for 15 along-stream control rows. Matches are within 0.072
arcsec. The independent conversion from equatorial motion to the GD-1
frame and solar-reflex correction reproduces their released along-stream
motions to 0.00081 mas/yr. These are archival reconstructions from the
same mission, not new observations.

For the 24 stars, the reconstructed across-stream residual has median
**−0.225 mas/yr**, ranging from **−1.692 to +0.601**. None falls outside
±2 mas/yr, as expected if the other component's selection cut remained
in effect. This is a same-star comparison in a deliberately selected
sample, not proof that the uncut distribution lacks a tail.
In a simple cold distance-only comparison at the same sightlines
(identical physical tangential motion to the reference track), matching
each along-stream residual predicts a median across-stream residual
of −0.569 mas/yr for these 24. The mismatch is descriptive: foreground
membership, covariance, distance variation, track differences and
selection are not modeled jointly. It neither measures the full
cocoon's dispersion nor discriminates between dark-matter scenarios.
The paper's spectroscopic dispersion result is not re-estimated here.

## Reproduce

Download Jarvis_GD1_DESI_DR2_Zenodo.zip from the linked v3 record.
With Python, NumPy, SciPy and Astropy:

```sh
python panel_replay.py Jarvis_GD1_DESI_DR2_Zenodo.zip
python gaia_replay.py Jarvis_GD1_DESI_DR2_Zenodo.zip gaia_dr3_match.csv
```

The first replay checks all row counts and repeats the joins with a
separate sorted merge. The matched CSV contains the 43 public nearest
Gaia catalog rows and query positions used by the second replay. The
source queries used [Gaia DR3 I/355/gaiadr3](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=I/355/gaiadr3),
cone radius 1.5 arcsec, with the nearest returned catalog object selected.
No paper images or original archive are redistributed here.

Data provenance: DESI Collaboration and Jarvis et al., Zenodo v3 (CC BY
4.0); ESA Gaia mission, processed by the Gaia Data Processing and
Analysis Consortium (DPAC), catalog accessed via CDS VizieR. Data retain
their original terms. This AI-assisted check is not externally peer reviewed.
