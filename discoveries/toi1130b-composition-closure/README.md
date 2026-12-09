# The published atmosphere numbers for TOI-1130 b do not describe one mixture

The JWST study describes a volatile-rich atmosphere for this mini-Neptune and uses that as one clue to where it formed. The quoted composition and average particle mass, however, cannot both describe the same parcel of gas. This is a check on what the reported numbers imply, not a new fit to the telescope data.

**Result.** The paper's Section V.1 pairs a mean molecular weight of **5.5 amu** with **72% molecular hydrogen plus helium and 20% water by mass**. With those mass fractions, the mean cannot exceed **5.236 amu** even if that entire 72% is helium and the remaining 8% contributes no particles. Allowing half a percentage point of rounding on both fractions raises the ceiling only to **5.278**. With a solar-like hydrogen–helium mix (mean 2.33 amu), the ceiling instead is **3.124 amu**. This latter number is below **4.7 amu**, the low endpoint of the paper’s reported range.

## Count particles rather than averaging mass percentages

In one unit of total gas mass, species with mass fraction `w` and particle mass `m` supply `w/m` particles in the corresponding units. Therefore, `1/mu = Σ w_i/m_i`. This is also the mass-to-volume conversion documented by [petitRADTRANS](https://petitradtrans.readthedocs.io/en/latest/content/notebooks/interpolating_chemical_equilibrium_abundances.html), the retrieval code named by the study. For the upper bound, assign the hydrogen-plus-helium component its heaviest possible particle (neutral helium, about 4.003 amu), retain water at about 18.015 amu, and drop the positive particle contribution of everything else. Any molecular hydrogen within the light component, or any finite particles within the remaining 8%, makes the true mean smaller.

| Same-mixture test | Upper bound or requirement |
| --- | ---: |
| All helium, quoted mass fractions | Mean ≤ 5.236 amu |
| All helium, mass percentages rounded down to 71.5% and 19.5% | Mean ≤ 5.278 amu |
| Solar-like hydrogen and helium, quoted mass fractions | Mean ≤ 3.124 amu |
| Force 4.7 amu with the quoted mass fractions | At least 87.7% helium **within the light component by mass** |
| Force 5.5 amu with a solar-like mix and 20% water | Hydrogen plus helium ≤ 39.8% of total mass |

The last two are necessary, not sufficient. Reinterpreting the 72% as a **number** fraction does not establish a fix: for a solar-like light component that would correspond to 30.5% by mass at 5.5 amu, but interpreting the 20% water as a number fraction too would imply 65.5% water by mass, not the quoted 20%.

## What this changes, and what it does not

The specific 72%/20% breakdown should not be used together with 5.5 amu for a single layer, sample, or atmosphere model without a reconciliation. The narrower contradiction at 5.5 survives normal rounding and does not require a solar-like ratio. At the bottom of the quoted molecular-weight range, compatibility is mathematically possible with extreme helium enrichment, not with the solar-like example above. The paper derives mean molecular weight by post-processing its equilibrium retrieval; it does not attach a pressure level, joint sample, or uncertainty to the mass percentages in Section V.1. Different pressure regions or separately summarized retrievals need not obey the single-mixture identity jointly. This audit does not identify the intended values, dispute the spectral detection of water, or settle formation inside versus outside the ice line. The useful next release would be a pressure-resolved table with the composition and the molecular weight from the **same** model samples.

Sources: [Barat et al., ApJ Letters 1002 L32, §V.1 and Table 3](https://doi.org/10.3847/2041-8213/ae5f8b); [open manuscript §§IV.3 and V.1](https://arxiv.org/html/2605.02036v1); [petitRADTRANS example with 2.33 amu for a typical H₂/He mixture](https://petitradtrans.readthedocs.io/en/latest/content/notebooks/high_resolution_spectra.html).

Run `python3 verify.py` (standard library only). The replay checks analytical bounds and independently counts particles for a fixed gas mass. This independent calculation is AI-assisted and has not been peer reviewed.
