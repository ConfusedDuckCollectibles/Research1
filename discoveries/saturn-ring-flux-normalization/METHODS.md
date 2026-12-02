# Methods: disk cross section and local first-hit flux

## Boundary convention

For a monoenergetic isotropic population of number density (n_infty), the per-solid-angle mass intensity is (mn_infty u/(4pi)). Integrating the positive normal cosine over one hemisphere gives (pi), so a stationary flat plate receives (F_infty=mn_infty u/4) on one face. This matches Eq. S43 in the supplement to [Kempf et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10181170/). In a parallel beam from any one direction the capture rate uses the capture cross section in the plane orthogonal to that beam. Averaging this cross section over the entire sphere gives (sigma); the intensity integrates to (4F_infty). The integrated rate is (4F_inftysigma), with no extra side selection. Straight lines incident on the plane annulus have (sigma=A/2), hence the known two-sided rate. The accepted and typeset [Ricerchi & Crida article](https://doi.org/10.1016/j.icarus.2026.117029) use the sphere-normalized plane cross section in Eq. 6 and call (F_infty) a one-sided flat-plate flux in Eq. 11.

## Fixed annulus

At radius (r), conservation of phase-space density for isotropic encounter speed (u) gives speed (v=sqrt{u^2+2GM/r}) and focused density (n=n_infty v/u) without shadowing. Local two-sided flux without shadows normalized to (2F_infty) is (v^2/u^2). Let (mu=v_r/v), with outward radial velocities being positive, and (a=GM/u^2). Azimuth integration about the radial direction gives weight (2sqrt{1-mu^2}/pi) on ([-1,1]) for crossing either face. Only the outgoing directions can already have encountered Saturn or the annulus upstream.

The outgoing planet cutoff is (b^2=(r^2+2ar)(1-mu^2)<R_p^2+2aR_p), from (b^2=q^2+2aq) for periapsis (q). When an earlier plane crossing exists, its radius is (r'=p/(2-p/r)), where (p) is the semilatus rectum and (p/r=(2+r/a)(1-mu^2)). This follows by replacing the current true anomaly (
u) with (
u-pi) on an outgoing trajectory. The earlier crossing exists on the physical hyperbola precisely when the denominator is positive. If (R_{
m in}le r'le R_{
m out}) and the orbit has not already been excluded by Saturn, an opaque ring blocks the second hit. Removing both intervals and integrating the remaining angular weight gives the local first-hit rate. The radial area-weighted average uses (2r,dr/(R_{
m out}^2-R_{
m in}^2)). The analytic script also shows the derivative of the total capture rate for a growing disk, which is not the same definition as first-hit flux in a fixed disk.

## Independent orbit-tracing integration

The ray calculation draws an isotropic direction and a uniform azimuth of the far-field impact parameter. It draws the squared impact parameter uniformly up to (R_{
m out}^2+2aR_{
m out}), which includes every orbit that can enter the ring's outer sphere. It constructs the angular momentum direction and eccentricity vector independently of the local calculation. It computes the two potential plane crossings using polar orbit coordinates, discards nonphysical crossings and those behind an opaque planet, and assigns an orbit to its first remaining ring hit. For each annulus the hit fraction is multiplied by the sampled cross section and by (4F_infty). The reported rate is divided by the annulus area and (2F_infty). Four scrambled Sobol sequences of (2^{18}) points were used per speed. The differences between numerical methods are verification tolerances, not observational confidence intervals.

The model treats the main ring system as a continuous opaque annulus with a central gap, ignores Saturn's oblateness and motion, and does not fit the real instrument or infer an age. Neither the false normalization limit nor the independent idealized models require redistribution of any observation.
