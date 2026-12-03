# How much of the 20 GeV gamma-ray excess could dwarf-compatible dark matter produce?

At the nominal Milky Way halo density, the published dwarf-galaxy limits cap three standard dark-matter channels at **39.5%, 48.2%, and 65.5%** of the reported excess, respectively, even for the most permissive of 30 included foreground fits. Those are ceilings on the central reported flux, not estimates of the dark-matter fraction. The calculation lets the rest of the emission come from anything else.

## Matched comparison

We use the three energy bins centered at 12.3, 20.8, and 35.1 GeV (the signal band in [Stenhouse, Ghag, and Deppisch v2](https://arxiv.org/html/2607.08552v2)). The denominator is the sum of their central, pole-normalized halo fluxes, expressed as E² dN/dE, rather than a new fit to photon counts. For each particle mass, the numerator is the same sum predicted for the largest annihilation rate on the [Hoof, Geringer-Sameth, and Trotta dwarf-galaxy limit curve](https://zenodo.org/records/2612268). Predictions use the [PPPC4DMID prompt photon yields](https://arxiv.org/abs/1012.4515) and the halo density normalization in the gamma-ray study. There is no requirement that the dark-matter spectrum match the shape of the full excess or account for its residual spatial structure.

| One final state at a time | Mass that maximizes the allowed flux | Baseline foreground, original bubbles | Baseline foreground, alternative bubbles (largest among 30 included fits) |
| --- | ---: | ---: | ---: |
| Bottom quark and antiquark | 674 GeV | 20.2% | 39.5% |
| Pair of W bosons | 483 GeV | 24.6% | 48.2% |
| Pair of tau leptons | 77 GeV | 33.5% | 65.5% |

The maxima stay the same if the mass range is expanded from the paper's 20–2,000 GeV scan to the last mass with a supplied dwarf limit (about 8.4–9.1 TeV, depending on the channel). The W-boson table starts at 91.6 GeV; we do not extrapolate below it. The 30 fits are those flagged as in range and not inadmissible in the release's DM_FITS file. A separate case using the Fermi interstellar-emission model plus alternative bubbles is flagged inadmissible in the release because its components can already include emission fitted to the residual. In that case even the nominal tau ceiling exceeds the fitted central flux, which shows why the foreground choice matters.

## What the ceilings do and don't say

- The dwarf curves are pointwise 95% upper limits in the original analysis. This comparison to a central fitted gamma-ray flux is **not a new 95% confidence bound** on the physical dark-matter fraction.
- The numbers scale directly with the Milky Way's halo density-squared integral. Raise that integral by 48%, as a sensitivity check, and the most permissive included fit moves to **58%, 71%, and 97%**. The result also depends on how the dwarf densities are modeled. Stenhouse et al. note that other published dwarf-density assumptions can significantly weaken the limits.
- This only tests a single prompt, velocity-independent channel at a time. It does not rule out dark matter, test arbitrary channel mixtures, or establish that the Fermi bubbles caused the excess.

## Reproduce

Extract the authors' [Round 2 archive](https://zenodo.org/records/24626882) (SHA-256 `ddd926ea922eaebdb5af13afe80d11ef671cb706c24ab460cd026996e84563f5`). Then run:

```sh
python3 verify.py /path/to/extracted/Totani_reanalysis
```

The script uses NumPy and SciPy. It locates maxima between all interpolation knots using the analytic stationary points of a quadratic times an exponential, and verifies each result on a separate 150,000-point mass grid. Under the interpolants, the photon yield in a bin is quadratic in log mass between knots; the rate limit and the inverse mass-squared normalization supply the exponential. No archived data are redistributed here.

This is an independent conditional calculation prepared with AI assistance and computationally verified. It has not undergone external peer review.
