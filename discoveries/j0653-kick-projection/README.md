# The same apparent pulsar motion can hide quite different supernova kicks

**Result.** In one standard Milky Way model, three constructed birth histories for the exceptionally elongated binary PSR J0653+0443 reproduce the same present-day sky position, nominal proper-motion vector, distance and binary orbit. The inferred kicks in these histories are **326, 431 and 558 km/s**. Their present line-of-sight velocities differ; those values are model inputs, not measurements. This is a reproducible non-uniqueness example, not a ranking of formation channels or a claim that better astrometry would be uninformative.

A recent [formation study](https://doi.org/10.1038/s41550-026-02978-4) relates the second neutron star's kick to the binary's **three-dimensional** recoil at birth and highlights precision proper motion as a test. Proper motion supplies two components of present motion. The question here is whether the unseen component still admits quite different kicks after accounting for Galactic motion, a near-disk birth and the binary's measured inclination.

## Constructed examples

All rows use a birth 1 Gyr ago, proper motion (-10, -4) mas/yr and one of the two dispersion-model distances listed in [Yang et al., Table 1](https://arxiv.org/abs/2610.29838). The present orbital inclination is 83.39 degrees from the adopted 1.414 and 1.400 solar masses and the measured mass function. The pre-explosion orbit is circular. The first three rows are a matched-distance comparison.

| Kinematic example | Distance (kpc) | Present line-of-sight velocity (km/s) | Height at birth (pc) | Pre-explosion period (d) | Kick (km/s) |
|---|---:|---:|---:|---:|---:|
| Tight | 0.2 | -118 | +89.9 | 0.04869 | 326.08 |
| Wide | 0.2 | -226 | +10.3 | 2.44677 | 431.15 |
| Large kick | 0.2 | +259 | -85.2 | 0.05972 | 557.67 |
| Wide | 1.3 | -143 | +55.2 | 1.44986 | 381.26 |
| Large kick | 1.3 | -201 | -75.6 | 0.06380 | 525.33 |

For each row, a backward integration in [Bovy's MWPotential2014](https://doi.org/10.1088/0067-0049/216/2/29) gives the velocity relative to circular rotation at a birth several kiloparsecs from the Galactic center and within 100 pc of the midplane. The Sun's modeled circular velocity is offset by the [Schönrich et al. peculiar velocity](https://doi.org/10.1111/j.1365-2966.2010.16253.x). Independently, the impulse calculation adds a velocity kick to the second star and computes the pair's recoil by linear momentum. Equating the recoil norm and line-of-sight component suffices because the orientation of the orbital node in the sky plane is free. The present argument of periastron is propagated backward using leading relativistic precession; the observed pulsar position is opposite the relative separation used in the impulse calculation. The orbit after the explosion is recovered from energy and angular momentum and then evolved forward using [Peters' radiation equations](https://doi.org/10.1103/PhysRev.136.B1224).

Run `python verify.py` with NumPy and SciPy. It checks the matched recoil components, narrow birth heights, forward recovery of the measured orbital elements, and agreement between two numerical orbit integrators and two parameterizations of the binary evolution. The displayed decimal values describe numerical examples, not observational precision. [Expected output](replay.txt) is included.

## Limits

These are existence examples in one smooth, axisymmetric potential, with a circular pre-supernova Galactic orbit and point-mass binary mechanics. They are not a likelihood calculation or independent verification of stellar evolution, mass transfer, kick occurrence rates, local star formation, or a precise birth age. One selected 0.2 kpc solution does not validate that distance. The higher-distance rows show two allowed examples, not the exclusion of others. The nominal accumulated precession is a modeling convention, not a prediction of the actual orientation at birth. A reliable distance, radial-velocity information, spin geometry and population priors could change the balance. The general problem of unmeasured radial velocity is [well established](https://arxiv.org/abs/1008.2397); the new contribution here is the explicit, system-specific matched examples. AI-assisted, not peer reviewed.
