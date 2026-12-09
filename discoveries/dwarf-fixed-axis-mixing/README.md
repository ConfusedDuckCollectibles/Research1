# Can a flattened galaxy look radially anisotropic even when its velocity axes stay fixed?

The new [Gaia DR4 dwarf-galaxy study](https://arxiv.org/html/2612.13680v1) found that stars move with a larger spread in velocity along the long axes of Fornax, Sculptor, and Ursa Minor. A flattened stellar distribution can make that same fixed-axis effect look partly like a preference for motion toward or away from the galaxy center. We tested how large that geometric contribution could be using the paper’s own ellipticities and velocity ratios.

**Result:** In a complete, uniformly angle-weighted elliptical sample, the fixed-axis effect gives a radial anisotropy of **0.127 in Fornax**, compared with the reported **0.39**. It gives **0.295 in Ursa Minor**, close to that galaxy’s reported **0.33**. Matching Fornax’s central estimate with a fixed covariance and the reported galaxy shape would require the most-weighted viewing angles to count at least **6.45 times** as much as the least-weighted. That is a diagnostic to check against the actual star weights, not a refit or a detection of a new dynamical component.

| Galaxy | Short-to-long axis ratio | Radial anisotropy from fixed-axis projection | Reported radial anisotropy | Minimum angular weighting ratio to match reported center |
| --- | ---: | ---: | ---: | ---: |
| Fornax | 0.69 | 0.127 | 0.39 | 6.45 |
| Sculptor | 0.71 | 0.086 | 0.22 | 2.82 |
| Ursa Minor | 0.48 | 0.295 | 0.33 | 1.20 |

## Why the geometry matters

Write `q=b/a` and let `theta` be a star’s ordinary position angle measured from the major axis. For an elliptical ring parameterized as `x=cos(u), y=q*sin(u)` with `u` uniform, the angular average `g = E[cos(2 theta)]` equals `(1-q)/(1+q)`. Let `A` and `B` be the major- and minor-axis velocity variances. Project the fixed velocity covariance onto each star’s radial and tangential directions and average: the variances are `(A+B)/2 ± (A-B)*g/2`. The resulting radial anisotropy is `2*d*g/(1+d*g)`, where `d=(A-B)/(A+B)`. This also applies to complete similar ellipses when the two fixed-axis variances vary with elliptical radius, provided the weights factor into a radial part and the same angular weighting. Direct numerical projection reproduces the closed form.

With the reported shape, the fixed-axis model cannot generate a radial anisotropy above the galaxy’s ellipticity `1-q` under uniform ring-angle weighting, even at the limit `B=0`. Keeping Fornax’s fixed-axis anisotropy anywhere within its printed marginal 68% interval raises the geometric contribution only to about **0.162**, below the printed lower endpoint **0.27** for the radial value. This comparison of marginal ranges is **not** a joint confidence test.

The angular weighting result allows the weights to concentrate on the most favorable angles. If the needed average of `Z=cos(2 theta)` is `h`, and positive weights are bounded between 1 and `K`, the best choice places `K` wherever `Z>h` and 1 elsewhere. Thus the exact minimum is `K = E[(h-Z)_+] / E[(Z-h)_+]`. A different radial dependence, changing covariance orientation, a strongly selected set of stars, or the full error-weighted likelihood can break the simple benchmark.

The paper’s radial estimates are from an information-weighted per-star fit, not our uniformly weighted moments. We did not fit the member-star catalog or infer a dark-matter profile. The key next check is whether the actual angular information weights and their coupling to radius are sufficient to explain the gap. The authors describe a future member-catalog release in their data-availability section.

Sources: [del Pino et al., Tables 1–2 and §6.3](https://arxiv.org/html/2612.13680v1). Run `python3 verify.py` (standard library only). The replay checks the formula with explicit tensor rotation and independently integrates the extremal weights. AI-assisted independent check; not peer reviewed.
