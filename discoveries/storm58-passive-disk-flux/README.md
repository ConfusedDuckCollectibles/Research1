# Can a flat inner ring supply the extra light around STORM 58?

**Finding:** At the reported central parameters, a passive, opaque, flat disk in the same plane as candidate moon iii provides at most **9.13 μJy** at 2.5 μm, even if it extends from the planet's surface to arbitrarily large radii. The fitted warm component is **18.7 μJy**. Requiring the model also to match the warm component's central infrared color lowers the conditional ceiling to about **3.9 μJy**. The measured dips are separate evidence; this calculation tests a proposed explanation for their different depths in two filters.

## From transit geometry to projected disk area

[Vanderburg et al.](https://doi.org/10.3847/2041-8213/aec1da) fitted an infrared excess of 18.7 μJy at 2.5 μm with a 1,027 K warm blackbody (Table 1), and proposed a compact ring or circumplanetary disk (Section 7.6). They estimate a characteristic radius of roughly 1.7 planet radii for a passive opaque disk. Their general discussion favors a compact moon system; the disk orientation has not been measured. We test alignment as a concrete, falsifiable model, not a premise established by their fit.

Table 2 places candidate iii at a semimajor axis of 0.0080 au with radius ratio 0.34. For a circular transiting orbit at the central host radius of 2.30 Jupiter radii, even a grazing transit requires `|cos i| ≤ (Rplanet + Rmoon)/a = 0.1841`. This is the most favorable shared inclination for an aligned flat disk. The reported central impact parameter 0.81 gives `|cos i| = 0.1113`. The distance is 390 pc, as adopted by the [STORM overview](https://doi.org/10.3847/2041-8213/aec003).

## Thermal flux bound

We integrate the blackbody specific intensity of one visible disk face over projected area, using the published passive temperature profile (Equation 12) and also the [full finite-source illumination formula](https://arxiv.org/abs/astro-ph/0106325) of Lodato and Bertin (Equation 21). The latter treats the central host as a uniformly bright sphere and gives more heating near the surface. Setting the inner edge at the planet's surface, extending the disk indefinitely, and ignoring extinction, self-obscuration and occultation by the planet all favor the disk flux.

| Temperature prescription, 2.5 μm | Face on | Aligned, nominal impact | Aligned, grazing ceiling |
| --- | ---: | ---: | ---: |
| Published passive profile | 37.35 μJy | 4.16 μJy | 6.88 μJy |
| Including the full finite host | 49.56 μJy | 5.52 μJy | 9.13 μJy |

In this favorable finite-host model, reproducing 18.7 μJy without matching color would already require the disk plane to differ from candidate iii's by at least about **12°** at the nominal geometry. This is a conditional requirement, not a measured tilt.

## Adding the infrared color

The nominal warm blackbody fixes a monochromatic reference ratio `Fν(1.62 μm)/Fν(2.5 μm) = 0.1745`. Even allowing an arbitrary grey emitting fraction from zero to one in each annulus, a passive disk no bluer than that ratio can emit at most **21.04 μJy face on** or **3.88 μJy** at the aligned grazing ceiling for the nominal parameters. The radial mixture that maximizes the long-wavelength flux removes the hottest annuli inside about 1.39 planet radii. A separate bound obtained by weighting the short-wavelength flux and integrating the positive part gives the same result. This secondary check uses monochromatic reference values, not a re-fit to the full filter responses.

## What remains open

A favorable combination of the quoted marginal ranges for the host temperature and radius, moon-to-host radius ratio, semimajor axis and warm color can raise the aligned color-matched model to about **13.7 μJy**, comparable to the fitted 16th-percentile flux of 13.5 μJy. That corner is not a joint posterior sample, so this check cannot assign a significance or rule out an aligned flat disk throughout parameter space. A tilted or flared disk, additional heating, non-grey or optically thin emission, or another source of excess light can also change the calculation. This note neither verifies nor rules out the candidate moons.

Run `python check.py` (Python 3 standard library). It brackets the single-band integral with equal-area radial sums, bounds the outer tail analytically, and checks the color-constrained integral at two resolutions. An independent adaptive quadrature and radial-cutoff solution reproduced the central numbers. Inputs are published summary values; no data files or figures are redistributed. AI-assisted research audit, not externally peer reviewed.
