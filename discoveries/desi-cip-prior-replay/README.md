# Two released DESI chains disagree under the same prior

A DESI DR1 analysis asks whether baryons and dark matter can be distributed differently without changing the total mass. The paper correctly warns that an unknown galaxy response makes a stand-alone amplitude bound prior-sensitive. We found a narrower reproducibility problem: **the two public sampling runs also give different answers for the paper's preferred, response-weighted constraint when translated to the same prior.** Separately, direct optimization finds predictions with a better fit than the paper's tabulated sample minimum. Neither observation is a detection.

## Same data and prior, different answer

We test the W1 corrected luminosity sample of [Sabiu, Yoo & Paudel, §5.3 and Table 2](https://arxiv.org/abs/2612.07674v1), using their [pinned public release](https://github.com/csabiu/cip/tree/231695120042ace74b37b7e10d36fa260631dbba). Denote the nonnegative CIP power parameter by B and the two galaxy responses by dN and dL. Put Q = dN² + dL² and V = B Q. The quoted limit is on X = B dL²; it is not on V or B alone.

The first run takes B uniform on [0, 0.30]; the second takes V uniform on [0, 0.05] and rejects B > 0.30. The released code applies the same Gaussian likelihood to the resulting physical parameters. On the common support, changing the flat-B posterior into the flat-V posterior therefore multiplies the weights by Q, with weights set to zero for V > 0.05. This is the Jacobian dV/dB at fixed galaxy responses; the unknown overall normalizing constant cancels. The reverse transformation uses 1/Q and recovers the flat-B posterior restricted to the shared support.

| Estimate | Flat-V chain as released | Flat-B chain transformed to flat V |
|---|---:|---:|
| Probability of B > 0.01 | 2.46% | 7.78% |
| 95% upper quantile of B | 0.00422 | 0.03208 |
| Raw 95% upper quantile of X | 0.01102 | 0.00711 |
| Upper endpoint of X with the paper's interval expansion | **0.01274** | **0.00744** |

The direct replay rounds to the published 0.013. Reweighting does **not** give a corrected 0.00744 limit: it exposes imperfect agreement between two released approximations. Kish effective weights are about 11,760 and 2,454 respectively; these diagnose weight concentration, not independent Monte Carlo error. The reverse calculation is more concentrated (about 379 effective weights). The evidence-ratio identity gives another check. For the released implementation, Z(V)/Z(B) equals (0.30/0.05) times the flat-B expectation of Q on shared support. Its log is **1.566** from that expectation versus **3.759** from the archived evidence values. The reverse overlap identity gives **3.183**. This may reflect sampling, the actual settings used for the saved files, or both. The archives do not identify the cause. See [numbers](overlap.txt) and the [calculator](overlap.py).

## Explicit fit witnesses and the large-amplitude tail

Using the archived W1 correlation multipoles, 400 jackknife replicates, and model templates, a multi-start least-squares search at B = 0.01 finds chi-squared **97.218**. Table 2 reports **100.7** as the best sampled value for its positive-CIP W1 chain. The new point has X = 0.01070 and V = 0.01724, inside both prior boxes and all shared nuisance bounds. A separately written interpolator and covariance calculation reproduces the improvement (97.2185). Numerical profiles are feasible upper bounds on minimum chi-squared, not guaranteed global minima. The better fit on its own supplies neither a significance level nor a revised credible interval.

A useful check is to write aN = sqrt(B) dN and aL = sqrt(B) dL. At fixed aN,aL, growing B suppresses the terms linear in dN,dL but leaves the CIP powers aN²,aL² unchanged. This is how very large B can still fit. The limiting model admits an explicit witness at chi-squared about **100.98**, and B = 100,000 gives a nearby fit. This is an extrapolation of the *released likelihood* to illustrate its mathematical degeneracy, not a physical assertion that such large perturbations are allowed.

With the published finite nuisance boxes, a nonzero CIP template in each tracer's monopole, and positive-definite Gaussian covariance, marginalizing over the two independently free responses yields a likelihood proportional to 1/B at large B. To see it, rescale both responses by sqrt(B): the integration Jacobian is 1/B, and the transformed response box grows to the plane. The limiting residual's added CIP template is linear in (aN²,aL²). Its two block-supported columns are independent, while the rest of the model uniformly stays bounded in the original nuisance boxes. The resulting exponential in aN⁴+aL⁴ supplies an integrable envelope, and the limiting integral is strictly positive. Thus an unbounded flat prior on *power* B gives a logarithmically divergent posterior normalization. A flat prior on physical amplitude |A| proportional to sqrt(B) is instead proper in this two-response likelihood but has a 1/|A|² probability density tail and no finite mean. In a one-response model (fixed ratio) the Jacobian differs; this argument is not a claim about that model or about any physical prior.

## Replay

Run with Python, NumPy and SciPy. Copy or check out the pinned upstream package as `cip/` beside this note. The inputs are pinned in [inputs.sha256](inputs.sha256); no upstream code or data are redistributed here.

~~~sh
sha256sum -c inputs.sha256
python overlap.py
python chains.py
python check_witnesses.py
python profile.py --fast --witnesses fresh-witnesses.jsonl
~~~

The last command reruns discovery and may give slightly different local minima across numeric libraries. The earlier independent checker reads the **stored** candidates in [witnesses.jsonl](witnesses.jsonl) and uses float64 interpolation and covariance; differences under 0.002 in chi-squared are consistent with float precision of the published arrays. The archived measurements are taken as given; this replay does not rebuild the galaxy catalog, test a different covariance, or establish a new CIP limit. An independent tuned sampling run with settings and diagnostics recorded would be the right next check. Not externally peer reviewed.
