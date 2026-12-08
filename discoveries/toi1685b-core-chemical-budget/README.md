# TOI-1685b: separating metallicity, oxidation, and density reference

**Result.** The host star's high Fe/H estimate cannot by itself rule out a smaller iron core. A calculation using measured Fe/Mg and Mg/Si gives a 22% metallic core at a mantle iron fraction of about **0.140** with one published abundance set and **0.256** with another, holding the same simplified mineral inventory. Thus even the chemical plausibility of that core fraction under a 0.20 mantle-iron cutoff changes with the stellar measurements used. This is a chemical-budget check, not a fit to the planet radius or a detection of mantle oxidation. We also show that two different density normalizations in the JWST study give different numbers for the same mass and radius.

## What is being tested?

[Adamski et al., arXiv:2611.35331v1](https://arxiv.org/abs/2611.35331v1), §§6.1–6.2, find a pure-Fe-core model with core mass fraction (CMF) up to 0.22 is within their nominal one-sigma radius region, **assuming an iron-free silicate mantle**. Their preferred interpretation allows a larger, light-element-bearing core and draws on a host-star [Fe/H] estimate of +0.30 ±0.10. The star's relative inventory matters here: increasing Fe, Mg and Si together at fixed hydrogen raises [Fe/H] while leaving their ratios and the refractory-only mass budget unchanged.

[Gromek et al.](https://arxiv.org/abs/2609.24970), Tables 3–4, give [Fe/H]=−0.078±0.138, Fe/Mg=0.68 (+0.28/−0.24), and Mg/Si=1.19 (+1.10/−0.57). Their own interior comparison already says the stellar and planetary core fractions do not differ significantly for this system. For a separate central composition, [Melo et al., ApJ 973, 90](https://arxiv.org/abs/2406.00111), Table 2, report [Fe/H]=+0.06±0.178, [Mg/Fe]=−0.05±0.172 and [Si/Fe]=−0.11±0.235. Using the solar ratios in Gromek Table 4 puts the latter study at Fe/Mg ≈0.886 and Mg/Si ≈1.412. Do not combine absolute Fe from one study with the refractory concentrations of another as though they were a common calibration.

## Refractory-budget calculation

Normalize to one mole of Mg, with f moles of Fe and 1/g moles of Si, where f=Fe/Mg and g=Mg/Si. Put all Mg and Si in mantle oxides, leave the core pure metallic Fe, and allow y moles of Fe to form FeO in the mantle. Counting oxide constituents rather than distinct mineral phases gives:

```
CMF = (f−y)·55.845 / [f·55.845 + 40.304 + 60.083/g + y·15.999]
x_Fe = y/(1+y)
```

With no FeO this is the standard simplified [stellar iron/core proxy](https://doi.org/10.3847/PSJ/abcaa8). We solve for x_Fe at an illustrative 22% core, and evaluate a 0.20 mantle cation fraction benchmark. [Weisserman et al.](https://doi.org/10.1051/0004-6361/202558011) explored mantle iron fractions up to 0.20 in a fuller interior model; here it is a sensitivity setting, not an observational cutoff or an exact reproduction of that model.

| Stellar central composition | CMF with all Fe in core | Share of all Fe moved to mantle for CMF=.22 | Required mantle x_Fe | CMF at x_Fe=.20 |
|---|---:|---:|---:|---:|
| Gromek | .295 | .239 | .140 | .181 |
| Melo | .374 | .387 | .256 | .261 |
| Solar reference | .331 | .316 | .200 | .220 |

At Gromek's central Mg/Si, the maximum Fe/Mg compatible with CMF≤.22 and x_Fe≤.20 in this model is about **.800**. Their published marginal Fe/Mg range extends on both sides of that boundary, even without varying Mg/Si. These are deterministic tests of compositions, not probabilities. Oxidation also changes mantle density; the 22%-core radius bound in Adamski et al. cannot simply be carried over to these FeO-bearing mantles. A joint equation-of-state and chemistry fit is needed to say whether such a planet also matches the observed mass and radius. None of the calculations disproves the proposed core hydrogen/oxygen mechanism.

## Three density quantities, not one

With Adamski Table 1's mass 3.03 Earth masses and radius 1.427 Earth radii, the **measured bulk-density ratio** to Earth is 1.043 (5.75 g/cm³). Section 6's ratio relative to its Earth-composition model **at the planet's mass** is about .844–.847: use the stated densities 5.74/6.80, or use its 1.35-Earth-radius prediction in (1.35/1.427)³. Separately, the paper's catalog-comparison formula M^(.75)/R³ gives **0.790** (4.36 g/cm³ on an Earth-density scale). The second and third numbers use different compression references. The catalog formula should not be expected to reproduce the headline 84% model-relative comparison. Both are estimates of relative composition under assumptions, not direct readings of core density.

## Reproduce and interpret

Run `python3 verify.py` with no extra dependencies; it cross-checks the algebraic oxidation solution against bisection on independently summed core and mantle masses, and checks the density ratios by two paths. See `results.txt`. Sources include the stellar abundances, published mass/radius and the paper's Earth-composition reference; no new reduction of the transit spectra was attempted. The primary-atmosphere analysis is unchanged. This note is not externally peer reviewed.
