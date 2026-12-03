# The GW170817 Hubble estimate: when a figure and its data disagree

A reproducibility check of Amsellem et al. (2026), [*Probing the Environment around GW170817 with DESI*](https://doi.org/10.3847/1538-4357/ae4b37), using the published journal PDF and the authors' [machine-readable figure archive](https://zenodo.org/records/17728251), which the paper links as the source of its figure data. This is an audit of the published artifacts, not a new measurement of cosmic expansion.

## What the files show

The paper compares ways to account for the galaxy that hosted the GW170817 neutron-star merger. One check lets that galaxy sit at a different distance from the center of its galaxy group. The published Figure 5 labels it **dL Perturbation**.

| Figure 5 model | Journal figure: lower, median, upper | Linked CSV: lower, median, upper |
|---|---:|---:|
| Fiducial | 64.476, 70.871, 79.411 | 64.476, 70.871, 79.411 |
| dL Perturbation | 63.720, 71.115, 78.781 | 55.439, 63.442, 70.350 |

All numbers are in km/s/Mpc. The median for the distance-offset test differs by **7.673 km/s/Mpc** across the artifacts. In the figure it is 0.244 above the baseline, whereas in the CSV it is 7.429 below it. This changes the impression a reader gets when rerunning the paper's sensitivity check. The figure agrees with the prose that the distance-offset test changes the result little; the CSV supplied for reuse does not reproduce that figure. The baseline agreement is a control against an axis or unit conversion error. It does not tell us which analysis inputs generated either version.

A second, smaller mismatch concerns the baseline interval. Table 1 prints 70.9 with a lower error of 8.5 and upper error of 6.4. Figure 5 and the linked baseline row both give the opposite: **70.9 −6.4 / +8.5** after rounding. This leaves the central estimate unchanged.

## Verify

Requires Python 3 and Poppler's `pdftocairo`. No inference code, fitted parameter samples, or third-party files are redistributed here.

```sh
curl -fL 'https://upcommons.upc.edu/bitstreams/f50bb5cc-cb6e-475d-a2ed-ead00e800d68/download' -o paper.pdf
curl -fL 'https://zenodo.org/api/records/17728251/files/plot_data.zip/content' -o plot_data.zip
python3 replay.py paper.pdf plot_data.zip
```

The replay pins the downloaded bytes, reads the numerical archive, and converts the vector coordinates of the two labeled sets of error bars to the units of the axis using its nine ticks. The graphic was also checked visually against the published labels and Table 1. A different PDF wrapper may prepend a cover page; the replay is pinned to the linked 19-page copy. The study and data are credited to Amsellem et al. and the DESI Collaboration. This independent Research1 note was prepared with AI assistance and has not been externally peer reviewed.

This check does not establish a bug in the original inference, identify why the published files differ, rule out either physical model, or settle the Hubble tension. Do not substitute the archived distance-offset row for the published Figure 5 result without resolving the mismatch.
