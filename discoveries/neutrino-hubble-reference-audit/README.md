# A reference expansion rate enters the neutrino distance ladder

The first proposed high-energy neutrino measurement of the Hubble constant uses a known distance to the galaxy NGC 1068. Its published velocity correction also uses direct distances to **three other galaxies and an assumed reference expansion rate of 70 km/s/Mpc**. Those three galaxies are treated as part of the Hubble-flow sample in the main fit. Changing the reference rate changes their predictions even if all observations stay the same.

This is an audit of the published method and a reconstruction using the published count summaries, not a replacement estimate of the Hubble constant. It does not challenge the IceCube event detections. The preprint reports a broad interval, 19–89 km/s/Mpc, with median 49.

## 1. Where the reference rate enters

[Herrera, Kamp and Argüelles, arXiv:2608.00923v1](https://arxiv.org/abs/2608.00923), main text and Appendix XVI.B–D, uses NGC 1068 as the only galaxy whose distance is fit as an external prior. It computes individual peculiar velocities for NGC 1068, NGC 4151, NGC 7469 and NGC 3079 using direct distances and the reference expansion rate. NGC 1068 already has a fixed distance prescription, so its recession velocity is not needed for this inference. For the other three, the stated recipe implies, by substitution:

```text
v_pec = v_CMB − H_ref × measured_distance
v_corrected = v_CMB − v_pec = H_ref × measured_distance
```

Their observed CMB-frame velocities cancel. In the low-redshift limit their modeled distances are therefore $d_{\rm measured}(H_{\rm ref}/H_0)$, rather than distances from independently measured flow velocities. The reconstruction uses the printed full luminosity-distance integral on the corrected redshifts. The formula does **not** force the answer to be 70: the other Hubble-flow galaxies still carry information, and the inferred distance scale also depends on the luminosity relation. The distinction is between an explicitly modeled external distance and a fixed correction that implicitly imports it along with an assumed expansion rate.

For a single well-specified comparison, fix the published median slope $\beta=0.67$, anchor distance 10.93 Mpc, and a 1 TeV–1 PeV integration band. Using the published 12-source summary and the exact stated Gaussian objective, changing only $H_{\rm ref}$ from 67.4 to 73.0 moves the conditional best-fit $H_0$ from **23.93 to 26.74**. These are fixed-slope maxima, not the paper's estimate or a posterior median. Two implementations agree to better than 0.0001 km/s/Mpc. When the slope and anchor distance vary under the published priors, the reconstructed median moves from **49.3 to 53.3** over the same reference-rate change ([grid results](posterior-grid.jsonl)). Both reconstructions still have broad, overlapping intervals. A future analysis could instead infer the galaxy distances and peculiar velocities jointly, or use velocity information that does not reconstruct these corrections from the same assumed expansion rate.

## 2. What the detector response depends on

Equation S7 converts event counts to energy flux by integrating the response and the adopted power law between two endpoints. The v1 paper and its public TeX source describe the band in broad terms but do not give the numerical endpoints for the main fit; Table SV does not give the $C_i$ values promised by its surrounding text. The public IceCube response files do not alone resolve that choice.

Using the official response tables and the slopes and counts printed in the paper, the response for Cygnus A relative to NGC 1068 is **1.781** over 1 TeV–1 PeV, but **1.079** over 3 TeV–1 PeV. This is not removable by the single common normalization. The same two-band change moves the fixed-slope, fixed-anchor maximum at $H_{\rm ref}=70$ from **25.23 to 37.77**. These are deliberately different definitions of the integrated luminosity, not alternate claims about which band the authors used. Energy-dependent detector sensitivity and different source spectra make reporting the chosen band and per-source responses important.

## 3. What is and is not reproducible

- The algebraic cancellation follows from the printed velocity prescription; it does not depend on the detector response or optimization method.
- The reconstruction uses the Table SV Gaussian count summaries and the IceCube effective-area and uptime files. It does not rerun SkyLLH on the individual events, model selection of the 12 high-significance targets, or recover the authors' undisclosed energy band, exact detector interpolator, all unrounded velocities or posterior chains. Eight other Hubble-flow sources use the paper's 250 km/s residual uncertainty; the three with individual estimates are treated by the stated plug-in correction.
- Eqs. S29–S32 also distinguish weighted least squares at fixed variance from maximizing the full Gaussian likelihood. The variance depends on the predicted counts. Reweighting at the fixed point omits the derivative of that variance and need not maximize the likelihood the paper writes down. The replay searches the full stated objective for the maximizing normalization; the [score comparison](score-output.txt) independently verifies the mismatch at the published central slope and anchor distance. This does not establish what the authors' unavailable code actually did or a correction to their headline.
- No conclusion about which published expansion rate is correct follows from this audit.

## Replay

Sources: [paper and appendix](https://arxiv.org/html/2608.00923v1), [13-year IceCube source table D.4 for sky coordinates](https://arxiv.org/abs/2510.13403), and [official IceCube release, Dataverse version 3.1](https://doi.org/10.7910/DVN/MMIIZA). No event-list download is required. The fetcher verifies the publisher's checksums on the original tables. The archive originals and tabular downloads agree numerically on all 18 files.

```sh
python fetch.py
node check.mjs inputs
python score.py
python profile.py 1000 1000000
python profile.py 3000 1000000
python profile.py 10000 1000000
```

The fetcher uses curl. Python requires NumPy and SciPy. JavaScript uses Node's standard library. The Python profile scans scalar likelihood extrema instead of assuming the profile has only one maximum. Results are numerical grid reconstructions conditional on the listed inputs, not independent event-likelihood measurements.
