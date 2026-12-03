# Same galaxies, different estimates of central dark matter

**Two archived models that use the same stellar-motion observations can agree on a galaxy's total mass and disagree dramatically on how much of it is dark matter.** In galaxy 9866-12702, for example, two published DynPop models put the dark-matter share inside 5 kiloparsecs at **3.8% and 66.6%**. Their total masses differ by 11.8%, and their catalog fit-quality numbers differ by less than 1%. A separate model that also uses the galaxy's radio spectrum gives **20.9%**. None of these figures directly measures the dark matter alone.

## What we checked

Lei et al.'s [PROMISE study](https://doi.org/10.1038/s41550-026-03017-y) compares inferred dark matter in 136 nearby galaxies with cosmological simulations. Its Figure 5 also gives an aggregate comparison with earlier stellar-motion estimates. We instead matched individual galaxies by MaNGA plate–IFU identifier to the [public DynPop archive](https://zenodo.org/records/17512860), then reconstructed the enclosed stellar and halo masses in **the same physical radius** for each of four published model variants.

The main sample is the 18 galaxies with a matched catalog quality flag of at least 2, published PROMISE dynamical log stellar mass above 10.5, and DynPop stellar data extending to at least 5 kpc. All 18 happen to have quality flag 3. We compare ordinary NFW halos, which fix the inner density slope, with generalized NFW halos, which fit it. Both sets use DynPop's assumption of a spatially constant stellar mass-to-light ratio. Comparisons are made separately for the two velocity-anisotropy prescriptions, not across prescriptions.

| Same-galaxy check at 5 kpc | Cylindrical model | Spherical model |
|---|---:|---:|
| Higher dark-matter fraction with the generalized halo | 18 of 18 | 18 of 18 |
| Median increase | 30.3 percentage points | 48.2 percentage points |
| Subset with total masses within 0.1 dex and catalog fit-quality values within 5% | 13 galaxies | 11 galaxies |
| Median increase in that subset | 23.0 percentage points | 22.5 percentage points |

For 9866-12702, the cylindrical fits yield catalog fit-quality values of about 0.0272 and 0.0270. In a second case, 11761-12703, the cylindrical fits differ in total mass by only 0.8%, while their dark-matter fractions are near zero and 84.3%; their fit-quality values are not as close, about 0.0180 versus 0.0152. The 5% filter is a descriptive robustness check, not a test of statistical equivalence or a confidence interval.

## Why it matters

The stellar data constrain the total gravitational mass better than its split between stars and a halo. In this matched subset, that split changes substantially even when the stellar mass-to-light prescription is held fixed. This identifies a source of model sensitivity in a stellar-motion-only benchmark that matching galaxies by mass and size cannot remove. It also illustrates why the radio data used by PROMISE matter.

It does **not** show which dark-matter fraction is correct, whether using the radio spectrum resolves the ambiguity for these individual galaxies, or whether the reported gap with cosmological simulations disappears. DynPop and PROMISE use some of the same stellar measurements, and the compared fits differ in more than the treatment of radio data. This is not an independent observational replication or a revision of the simulation comparison.

## Reproduce

With Python 3, NumPy, pandas, SciPy, curl, and sha256sum, run `sh reproduce.sh`. It downloads the authors' data from Nature and Zenodo, verifies the four input hashes, reconstructs spherical aperture masses, and prints the matching and sensitivity results. For the primary analysis use the rows with fit indices 4/8 and 5/9, radius 5, and quality ≥2, together with the stellar coverage filter in `robust.py`.

We check the reconstruction against the archived values at each galaxy's effective radius. An independent spherical quadrature agrees with the analytic reconstruction for all 72 model-and-galaxy combinations in the 5 kpc subset. No new fit is performed. This AI-assisted audit has not been externally peer reviewed.
