# Dome A: which height is actually above the bedrock?

The published Antarctic ice model suggests where a core might preserve one million years of climate history. Its public archive contains a useful but easy-to-misread height field: `height1Myr` measures the distance from the model's **mechanical thickness**, not from the physical bedrock. For the archived profile matching Kunlun Station, the model puts the million-year horizon **164.5 m above rock**, not **416.4 m**. This reproduces the published finding that at 200 m above rock the modeled ice is still only about 909,000 years old.

## What changed when we used the physical bed

We interpolated the million-year horizon from published depth and age grids, then subtracted its depth from the physical thickness. We restricted the test to rows where the archive's maximum age reaches one million years, not rows that reach that age only by extrapolating below the physical ice or resolution limit.

| Released transect | All model rows | Reach 1 Ma | Archived mechanical height ≥200 m | Physical height ≥200 m | Physical ≥200 m and misfit ≤2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| C21KL | 546 | 169 | 130 | 5 | 0 |
| C21DomeA | 1,646 | 125 | 124 | 8 | 0 |
| Total | 2,192 | 294 | 254 | 13 | 0 |

The 13 physical-height rows all have normalized radar-age misfit greater than 2; the smallest is 2.3007. Li et al. explain that above 2 the model does not accurately reproduce the observations under this diagnostic. Filtering also by melt below 1 mm/year and age density below 20,000 years/m at the million-year horizon does not produce a site that passes both the conservative clearance and fit screen. These are model rows along survey lines, not independent field sites or area estimates. Some rows lie in more than one of the paper's candidate circles.

This is a **joint screen**, not a claim that the authors required the conjunction or that no local million-year ice exists. The paper used higher margins at Kunlun as a conservative recoverability guide because bed disturbance is not well known. Shallower clearance or an independent model constrained by additional deep radar could change the screening result.

## How to check the coordinates and numbers

The code evaluates `height1Myr = mechanical thickness − depth at 1 Ma`. For the physical height, replace the first term with `real_thickness` in the last column of `agebottom.txt`. We recomputed the depth independently (NumPy interpolation and scalar binary search) and verified that the physical-height condition agrees with the archive's separate `age200m` field for every million-year row. In the relevant text tables the first two fields are numeric **latitude, longitude**, although their header says the reverse.

At 26.7 km on C21KL the archived bottom age, age 200 m above the bed and melt rate reproduce the paper's 1737 ka, 909 ka and 0.14 mm/year. The same row's archived radar misfit is 2.4137; final Table 1 prints 2.95 and different fitted isochrone ages (e.g., 169.6 ka for its deepest horizon versus approximately 172.8 ka in that row's archived modeled isochrone output). The release predates the final article; the archive-wide joint count above is for the released arrays, not an assertion about an unreleased final misfit grid. Neither value passes the threshold.

### Replay

1. Download the two-transect ZIP from [Zenodo record 17383904](https://doi.org/10.5281/zenodo.17383904). SHA-256: `f5e4170dadeac016ff22d87966392feb8d7cedadf7a45bdfda15c4de53ee81f5`.
2. Run `python3 audit.py "isoinv1D output at Dome A.zip"` with NumPy.
3. Compare with [Li et al., The Cryosphere, section 4 and table 1](https://doi.org/10.5194/tc-20-7283-2026) and the [IsoInv1D source](https://github.com/ailsachung/IsoInv1D/blob/HEAD/age_model.py), particularly the calculation of `height1Myr` and the separately computed `age200m`.

This archive audit was AI-assisted. No new drill-core dates, physical ice-flow solutions or site clearance recommendations are claimed. This note has not been externally peer reviewed.
