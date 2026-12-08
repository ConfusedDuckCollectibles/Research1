# Reweighting the eccentricity evidence for GW191204_171526

**Changing just the eccentricity prior on the released posterior gives a log₁₀ Bayes factor of 0.835, versus 0.50 in the paper’s separate run with the nominally same prior.** The difference is not confined to rare draws near the zero-eccentricity boundary. The two central results favor eccentricity, but they do not give the same strength of evidence.

## What we compared

[Maurya et al., arXiv:2612.06852v1, §III.3.2 and Figure 14](https://arxiv.org/html/2612.06852v1#S3.F14) report multiple runs for GW191204_171526. We compare only their aligned-spin runs with **uniform spin priors**, changing the eccentricity prior from uniform on $[0,0.45]$ to log-uniform on $[0.0006,0.45]$. The uniform-prior run and its circular comparison are available in the [author data release](https://doi.org/10.5281/zenodo.24746753). Their stored evidences recover the figure’s uniform-prior result: $\log_{10} B=1.064618$ from 6,783 eccentric posterior draws.

If the likelihood, circular reference and all other priors are kept fixed, the new Bayes factor obeys

$$B_{\rm new}=B_{\rm old}\,\mathbb E_{\rm old\ posterior}\!\left[\frac{\pi_{\rm new}(e)}{\pi_{\rm old}(e)}\right].$$

This follows by substituting the new prior into the evidence integral. The weight is $0.45/[e\ln(0.45/0.0006)]$ on the new support and zero below it. Applying it to the released samples yields $\log_{10}B_{\rm new}=0.834863$. The paper's separate log-uniform, uniform-spin run gives $0.50\pm0.14$.

## Check away from zero

We also compare just the contributions from eccentricity above two thresholds to the **same full log-uniform evidence integral**. These contributions are not Bayes factors under a separately renormalized, high-eccentricity prior. For the separate run, we multiply its full Bayes factor by the high-eccentricity posterior mass from the corresponding green histogram in Figure 14.

| Band at 10 Hz | Posterior mass by reweighting | Posterior mass in direct-run histogram | log₁₀ contribution, reweighting | log₁₀ contribution, direct run | Ratio of contributions |
|---|---:|---:|---:|---:|---:|
| e ≥ 0.05 | 84.9% | 72.1% | 0.764 | 0.358 | 2.55 |
| e ≥ 0.10 | 72.2% | 54.5% | 0.693 | 0.237 | 2.86 |

The histogram extraction integrates the published vector paths, not raster pixels. For the uniform-prior histogram, the recovered tail above 0.05 is 98.05%, versus 98.10% directly from the release. Counting the whole threshold-crossing histogram bin on either side still gives ratios of 2.51–2.55 for the first band and 2.73–2.89 for the second. Independent integration of the arXiv-source PDF and displayed SVG agrees to the reported precision. In the reweighted calculation the band above 0.05 has a weight-based effective count of about 6,167; that diagnostic is **not** a count of independent nested-sampling draws.

Even discarding all lower-eccentricity weights, the reweighted partial contribution alone has central log₁₀ value 0.764, greater than the separate run’s full central value 0.50. Merely missing more low-eccentricity contributions in the reweighting would add positive evidence, not remove this central difference. This does not rule out other sampling errors, prior or likelihood settings that differ between runs, or a different baseline evidence. The direct-run samples and exact configuration were not in the two files used here. We do not treat the difference as a statistically established bug, recalculate the signal from strain, or infer a population rate.

## Reproduce

Run **python score.py** with NumPy, h5py and curl. It retrieves the two needed HDF5 members with bounded HTTP range requests and checks their ZIP CRCs and SHA-256 hashes. It also retrieves the versioned arXiv Figure 14 SVG. If the server does not support range requests, extract the two GW191204 HDF5 members from the linked release and run the script with those files in its working directory. No manuscript figures or posterior samples are redistributed here. Not externally peer reviewed.
