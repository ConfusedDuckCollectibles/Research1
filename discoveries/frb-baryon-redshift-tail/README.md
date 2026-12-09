# A redshift-tail ambiguity in the fast-radio-burst baryon measurement

**In the published foreground-only model, more nearby burst probability and more diffuse baryons can give exactly the same predicted signal.** This ambiguity can leave the mean source redshift unchanged, so moving every source-redshift distribution together does not test it. This is an identifiability check on the conditional model, not evidence that the nearby tail is large or that the reported baryon estimate is wrong.

## Where the ambiguity comes from

[Zhai, Wang and Dai, arXiv:2612.08590v1](https://arxiv.org/abs/2612.08590v1), fit the cross-correlation of fast radio burst (FRB) dispersion with foreground galaxies, together with galaxy clustering and lensing. For a foreground redshift z, Eq. (6) uses the fraction \(S_i(z)\) of the selected bursts in sample \(i\) behind that foreground, obtained by integrating their normalized stacked redshift distribution \(p_i\) from z upwards. Equation (7) makes the diffuse electron column proportional to the diffuse fraction \(f\). At fixed other parameters the complete foreground-only template therefore depends on \(fS_i(z)\).

Keep the measured catalogs, burst membership, centering, all non-FRB terms and the fitted covariance fixed, as in a conditional template test. Replace every selected source distribution by a mixture of its old distribution with a fraction \(\varepsilon\) below *all* foreground support. Mixing individual probability distributions with the same fraction also gives the stated mixture for every stack, so nested samples do not break the argument. Over all foreground redshifts,

    S′ᵢ(z) = (1−ε) Sᵢ(z)
    f′ = f/(1−ε)
    f′ S′ᵢ(z) = f Sᵢ(z).

Thus every predicted angular bandpower and the entire conditional likelihood are unchanged along that direction in the published fiducial model; galaxy clustering, lensing, BAO and BBN have no dependence on this burst-redshift reweighting. At \(\varepsilon=0\) the derivatives in f and ε are proportional, so these two parameters alone have only one identifiable direction in this likelihood.

## Check against the calibrated foreground window

The [Zhou et al. spectroscopic distributions](https://arxiv.org/abs/2309.06443) are published in the [DESI release](https://data.desi.lbl.gov/public/papers/c3/lrg_xcorr_2023/v1/redshift_dist/). The checker pins the released combined extended-galaxy table by SHA-256 and computes its support using linear interpolation of the bin centers. Its first three bins lie within **0.03 to 1.43**, including the small low-redshift tails; the fourth, used in a supplementary test, spans 0.07 to 1.45. This is the support of the tabulated input under the stated interpolation convention, not a statement that the real galaxy population has absolutely no tails outside it.

To show that even fixing the source mean is insufficient, the checker supplies three constructed distributions with mass above the foreground window. A fraction of mass is moved into a nearby component at z=0.01; part of the remaining far-side probability is moved farther back to keep each mean exactly fixed. That far-side move cannot affect survival over the foreground window because it stays above it and within the source integration range. For ε=0.20, increasing f from **0.614 to 0.7675** leaves the template identical throughout the foreground window. The construction also checks nine rational integrals using the actual foreground distributions and three illustrative smooth weighting functions. The identity itself holds for any weights in the model. The example uses point masses for easy checking; compact smooth components wholly inside the same outside-window ranges can have the same effect.

Holding the template amplitude at the authors' nominal wide-prior median simply as a benchmark, the invisible fraction in this construction would have to be about **23.25%** to exchange 0.614 for 0.8, or **38.6%** to exchange it for 1. Those are scale illustrations, not estimates, forecasts, or revised credible intervals. A physical f≤1 prior cuts off part of this direction rather than measuring the nearby fraction.

## Limits and what would test it

The paper itself notes that its ±0.2 joint shift does not span all shape or tail errors. This calculation identifies a specific direction outside that shift model. The construction does **not** say that such reweighting is compatible with the team's pseudo-redshift calibration, localized hosts, event distance measurements or direct limits on nearby bursts. The optional source-host correlation term in the paper is a different model and is not invariant in general. A direct calibration of the low-redshift tail for the same burst selection, or an explicitly constrained tail-mixture parameter propagated in the forward model, would test this ambiguity. No burst redshifts or new cosmological parameters were fitted here.

Run the replay script to fetch the pinned foreground table and reproduce the exact arithmetic using the Python standard library. A local copy of the table can also be supplied as the script's first argument.
