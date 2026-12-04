# Can one year of CASTOR observations rule out asteroid-mass black holes as dark matter?

**Not with the single source and the event-rate model specified in the preprint.** The preprint's projected 35% limit requires **6.58 detectable events per year** if these black holes make up all the dark matter. Its own model permits **fewer than 0.073 qualifying transits per year** at that benchmark, even before losses from photon noise or time sampling. The missing factor is at least 91 in the expected count using the calculated ceiling below.

A telescope can only catch a flash if a black hole passes close enough to the star's line of sight. Here, even a perfect telescope that spots every qualifying passage would usually see none. Better detectors cannot by themselves supply the missing passages.

## Scope and inputs

This is an independent consistency check of [Choheili, Ray and Bramante, arXiv:2611.38983v1](https://arxiv.org/html/2611.38983v1), chiefly Sections II, V and VI.3. We take its benchmark literally: one compact source at 1 kpc, 13 km Gaussian emission radius, photons between 4.1 and 8.3 eV, mean magnification threshold 1.7, one full year, black hole mass $M=3.5\times10^{-12}M_\odot$, and the paper's Einasto halo and Maxwellian transverse speed parameter of 240 km/s. The band matches the proposed [CASTOR UV channel](https://www.castormission.org/mission). We allow the most favorable Galactic direction, 100% recovery within the allowed impact radius, and an uninterrupted year.

In the paper's zero-count 90% prescription, $N(f)=fN(1)$ and $N(f_{90})=-\log(0.1)=2.302585$. The advertised $f_{90}=0.35$ therefore needs $N(1)=6.578815$. The ceiling below instead implies $f_{90}\ge 31.85$ in the same calculation. A value above one excludes no physical dark matter fraction; this is a feasibility bound, not a new observed constraint.

| One-source count if all dark matter is made of these objects | Transits/year at the benchmark mass |
| --- | ---: |
| Count required by the projected 35% limit | 6.578815 |
| Analytic upper bound (any direction, perfect recovery, no duration cut) | 0.072284 |
| Integrate along the most favorable sightline (same generous cuts) | 0.064806 |
| Same favorable sightline, also requiring at least 10 seconds above threshold, using the longest chord for every transit | at most 0.034525 |

## 1. Bound the largest impact parameter that could qualify

Let $k=w/2$, $z=i k y^2$ and $M(a,b,z)={}_1F_1(a;b;z)$, with $y$ the dimensionless impact parameter. The band edge gives $0<k\le 0.434784$. In the point-source formula, the square root of magnification is $A_k|M(ik,1,i k y^2)|$, where $A_k^2=2\pi k/(1-e^{-2\pi k})$.

An analytic bound, without an impact-parameter grid or a geometric-optics approximation, is
$$
\sqrt{\mu_\mathrm{point}(k,y)}
\le 1+\frac{1+k}{|\Gamma(1-ik)|\,y^2}.
$$
To get it, put $a=ik$ and $t=k y^2$. Apply [NIST DLMF 13.2.41](https://dlmf.nist.gov/13.2.E41) with the lower sign to split $M(a,1,it)$ into $e^{i\pi a}U(a,1,it)/\Gamma(1-a)$ and $e^{-i\pi(1-a)+it}U(1-a,1,-it)/\Gamma(a)$. With [the Laplace representation](https://dlmf.nist.gov/13.4.E4) and analytic continuation in its argument $q$, $q^a U(a,1,q)$ integrates $e^{-s}s^{a-1}(1+s/q)^{-a}/\Gamma(a)$ along real positive $s$. For the first term subtract the integral for 1 before extending to $\Re(a)=0$; the subtraction makes it convergent at zero. For $q=it$ the derivative bound along $0\le v\le s$ gives $|(1+s/q)^{-ik}-1|\le k s/t$. Thus $|(it)^{ik}U(ik,1,it)-1|\le k/(t|\Gamma(ik)|)$. For the second term, $|(1+s/(-it))^{-(1-ik)}|\le1$, so $|(-it)^{1-ik}U(1-ik,1,-it)|\le1/|\Gamma(1-ik)|$. With the normalization $A_k$, the leading amplitude of the first term is 1 and the prefactor of the normalized second is $k/t$, by [the gamma modulus identity](https://dlmf.nist.gov/5.4.E3). The triangle inequality gives the bound.

Across the band the coefficient $(1+k)/|\Gamma(1-ik)|$ is at most 1.662 (it increases in $k$). At $y\ge3$ the point magnification is at most 1.404. Globally it is below 7.085: use the same bound for $y\ge1$, and for $y\le1$ use $|(ik)_n|/n!\le1$ in the power series, giving $|M|\le e^{k y^2}$. These numbers apply to each photon energy, so a nonnegative band average obeys the same bounds.

The paper's finite-source formula is a two-dimensional Gaussian average of this point-source magnification with per-axis standard deviation $a_S$. We split the average into points within and outside three Einstein radii of the lens. For $a_S\le0.25$ and source-center impact $y\ge4$, the first region requires a source offset of at least 1; its probability is at most $e^{-8}$. The average is then below 1.406. For any Gaussian width and $y\ge13$, its probability in the radius-3 disk is at most $9/[e(y-3)^2]$: bound the density in that disk by maximizing $(2\pi a_S^2)^{-1}\exp(-(y-3)^2/(2a_S^2))$ over $a_S$. Even there the average is below 1.592. Both bounds are below 1.7, so let $u_\mathrm{max}=4$ when $a_S\le0.25$ and 13 otherwise. These cutoffs are deliberately generous and do not assume magnification is monotonic in impact parameter.

## 2. Count every eligible passage

The all-duration, perfect-recovery form of the preprint's Eq. (15) follows independently from the area swept per time by a transverse trajectory, $2u_\mathrm{max}R_E v_\perp$, times the lens number density. With the stated Maxwellian, $\langle v_\perp\rangle=\sqrt{\pi}v_0/2$. Per year, at $f=1$:
$$
N \le \frac{\sqrt{\pi}v_0\,T\,D_S}{M}\int_0^1
  \rho(x)\,u_\mathrm{max}(x)\,R_E(x)\,dx,\qquad
R_E(x)=\sqrt{4GM D_S/c^2}\sqrt{x(1-x)}.
$$
One can also integrate Eq. (11) directly across all durations with its efficiency set to 1: substitute $v=2R_E\sqrt{u^2-y^2}/t$ inside the $y$ integral. The chord factor cancels and the Gaussian speed moment gives the same coefficient. Every real cadence or recovery loss can only reduce this hard-threshold count.

A 1 kpc source in any direction has $r(x)\ge 8.33\ {\rm kpc}-x(1\ {\rm kpc})$. Hence the paper's halo density is everywhere no higher than $0.014288\,M_\odot/{\rm pc}^3$. Using that density along the entire path gives 0.018052 transits per year per unit cutoff. Since $a_S=x R_S/R_E(x)$, $a_S\le0.25$ until $x=0.995779$. We use $u=4$ everywhere and add 9 in that last segment, with its contribution bounded by $\int_{x_*}^1\sqrt{1-x}\,dx$. The result is at most 0.072284. A fixed cutoff would need to extend beyond **364 Einstein radii** even with the maximum density and perfect recovery to supply the projected 6.58 events.

## Replay and limitations

- Run [replay.mjs](replay.mjs) with Node.js. It checks the analytic bound and uses a separate units and quadrature calculation of the rate. It also checks 5,635 point-source cases using the direct complex power series.
- Run [crosscheck.py](crosscheck.py) with Python 3 and mpmath for 32 higher-precision Tricomi checks, an independent rate integral, and an optional duration check. The analytic envelope, not the numerical grid, is what bounds all impacts.
- This tests the **one-source, one-year, hard-threshold projection** under the stated model. It does not determine whether an unpublished calculation used additional sources, other inputs or another definition. Counts from noise alone are not qualifying transits. Alternative searches for smaller magnifications, other populations, or different halo models need their own calculations. We do not reanalyze EUVE or NICER exposures or infer whether primordial black holes are dark matter.
- Original AI-assisted derivation and reproducibility code, checked two ways as described above. No independent human or journal peer review. Only new text and code are included; neither the preprint nor its figures or data are redistributed.
