# Corrected NANOGrav spectra weaken a phase-transition template comparison

**The evidence ratio for one published early-universe phase-transition template over a fixed black-hole binary spectrum fell from about 136 to 2.64 when we used NANOGrav's corrected public spectrum with its documented edge rule.** For a second spectrum that allows extra sources of correlated or common noise, the corrected ratio was 0.42. This is a matched reanalysis of a published compressed comparison, not a new gravitational-wave detection or an identification of what produced the background.

## What was compared

Xu, Zhang and Guo's [published analysis](https://doi.org/10.3390/sym18071169) and [released code](https://github.com/HKUST-AARON/nanohertz-gwb-model-comparison-repro/blob/f16c848a9f4aad914d918b99479883987ed6d539/analysis/spectrum_kde_model_comparison.py) used NANOGrav's 30-bin free-spectrum kernel-density estimates (KDEs). We held their five template shapes and priors fixed and compared the [v1.1.0 release](https://doi.org/10.5281/zenodo.10344086) with the [v2.0.0 release](https://doi.org/10.5281/zenodo.21844115). The latter addresses a known sampler bug, described by the collaboration in its [erratum](https://doi.org/10.3847/2041-8213/ae8764). The sampler fix is not our discovery.

Below are natural-log evidence ratios versus the fixed-slope, GW-driven binary model. Positive numbers favor the named template. The HD-only series selects the correlation expected for a tensor background. The multi-component series additionally fits monopole, dipole and common uncorrelated processes; the ratio uses only the returned HD component.

| Product | Free slope | Environmental turnover | Effective strings | Phase transition |
|---|---:|---:|---:|---:|
| v1.1, HD-only | 5.71 | 3.87 | 0.40 | 4.91 |
| v2, HD-only | 2.58 | 2.59 | 0.16 | 0.97 |
| v1.1, multi-component HD | 2.13 | 1.72 | −0.11 | 0.89 |
| v2, multi-component HD | −0.64 | 0.42 | −0.18 | −0.88 |

The turnover and free-slope models are effectively tied in corrected HD-only data. The environmental result drops to a ratio of about 1.52 in the multi-component product. In corrected HD-only data, deleting just the first bin reduces both preferences (log ratios 0.09 and 0.49); the phase-transition log ratio becomes −1.69. These conditional results do not rule out other early-universe spectra or astrophysical–cosmological mixtures.

## Two implementation checks

1. **The edge rule matters.** The corrected grids cover log10 residual-mode amplitude from −9 to −4. [Ceffyl's implementation](https://github.com/astrolamb/ceffyl/blob/main/ceffyl/Ceffyl.py) evaluates a below-grid prediction at the lowest grid value **for that bin** and rejects above-grid predictions. The published comparison's helper instead uses one global floor for both sides. That difference is negligible for the old full-band comparison, but swapping in the shorter v2 grid without adapting the helper would produce a spurious log ratio of about 46 for the phase-transition template. We checked the documented nearest-grid convention and a lower-edge-clipped linear interpolation: corrected full-fit log ratios agree to about 0.001.
2. **Deleting a bin must not redefine the time span.** The published helper computes Fourier spacing by taking the minimum of the frequencies it receives. After removing the lowest bin, that doubles the spacing even though observation duration is unchanged. The predicted log10 residual amplitude shifts by 0.1505; dropping the lowest two bins shifts it by 0.2386. Retaining the original spacing in the v1.1 HD-only replay reduces the free-slope log ratio after removing the first bin from 3.64 to 2.47. The analogous changes for the environmental and phase-transition templates were below 0.01 in that check. Full, unmasked fits do not have this spacing problem.

## Reproduce

Run with Python 3 and NumPy/SciPy. The two archives are official inputs and are not redistributed here.

```bash
curl -fLsS 'https://zenodo.org/records/10344086/files/NANOGrav15yr_KDE-FreeSpectra_v1.1.0.zip?download=1' -o old.zip
curl -fLsS 'https://zenodo.org/api/records/21844115/files/ceffyl_data.zip/content' -o new.zip
printf '%s\n' 'e6f1630bdd85da9f942e014846f0706c  old.zip' 'b18bfd6fcfa310b7b9f9f0b4293eaefe  new.zip' | md5sum -c
unzip -q old.zip
unzip -q new.zip -d v2
# The v2 ZIP's HD-only directory has a trailing space.
ln -s '30f_fs{hd}_ceffyl ' 'v2/ceffyl_data/30f_fs{hd}_ceffyl'
curl -fLsS 'https://raw.githubusercontent.com/HKUST-AARON/nanohertz-gwb-model-comparison-repro/f16c848a9f4aad914d918b99479883987ed6d539/analysis/spectrum_kde_model_comparison.py' -o released.py
python check-sobol.py
python check-quadrature.py 100
python check-legacy.py  # optional: reproduce the legacy edge and masking diagnostics
```

The first path integrates with 131,072 scrambled Sobol points using the published templates. The second independently builds characteristic strain, converts it to timing residuals, and integrates using tensor Gauss–Legendre quadrature. Across the six corrected product/ablation combinations checked at order 100, the maximum absolute difference in log ratios was below 0.01. Saved outputs: [Sobol](sobol-results.json), [quadrature](quadrature-results.json), [legacy comparison](legacy-results.json).

## Limits and related work

These are ratios under the specified priors and an approximation that multiplies the marginal bin KDEs. They do not incorporate the joint timing-residual likelihood or inter-bin dependence. [Lamb et al.](https://doi.org/10.1103/PhysRevD.108.103019) describe the compressed method. [Seeing Through the Fog](https://arxiv.org/abs/2611.23371) already compares older and corrected NANOGrav spectra in a different population-plus-new-physics profile analysis. This note isolates the data release, edge and ablation effects for Xu, Zhang and Guo's specific evidence comparison; it does not claim that release sensitivity is new in general.

Prepared with AI assistance; independently checked by two computational paths within the stated approximation, not externally peer reviewed.
