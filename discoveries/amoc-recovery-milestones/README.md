# AMOC freshwater experiments: resilience depends on which milestone counts

Across all five matched experiment pairs in [Liu et al.](https://doi.org/10.1029/2026JD047978), the warmer run takes longer to lose half of its own initial overturning strength. But in the **North Atlantic forcing pair**, it rebounds past **8 Sv roughly 1,000 model years earlier** and past **12 Sv roughly 600–1,200 model years later**. The ordering survives every tested smoothing and persistence choice at both milestones. A statement about the start of a rebound is therefore not interchangeable with one about regaining a strong current.

## Design and results

We use the archived annual AMOC series in [Zenodo 24529845](https://doi.org/10.5281/zenodo.24529845), not digitized figures. GIN is the Greenland–Iceland–Norwegian Seas. The pairs, forcing regions and protocol knots are those specified by the released Figure 2 script; for FW03/04 we check the knots directly against the archive's freshwater forcing file. Each row compares pre-industrial and warmer background simulations under its own matched forcing schedule. 1 Sv is 10⁶ m³/s. No quotient of starting strengths is needed for the fixed-Sv milestones.

A loss is the first sustained window below the threshold before forcing starts to fall (including the high-forcing hold in FW07/08). A recovery is the first sustained window above the threshold after forcing starts to fall, provided the series was below that threshold at the turn. We report elapsed model year at the beginning of each sustained spell. We vary centered averaging windows (11, 31, 51, 101 years) and required persistence (10, 25, 50 years). Fractional thresholds also vary the early reference average (first 20, 50, or 100 annual records). That reference is near the start of weak forcing, not an independent unforced control climatology.

| Matched pair | First half-strength loss | First recovery above 8 Sv | First recovery above 12 Sv |
|---|---:|---:|---:|
| GIN fast FW01/02 | +126 to +143 | +9 to +13 | +9 to +12 |
| GIN slow FW03/04 | +282 to +295 | +142 to +145 | +138 to +144 |
| Arctic FW05/06 | +69 to +128 | +11 to +21 | +19 to +26 |
| GIN hold FW07/08 | +71 to +85 | +7 to +12 | +7 to +14 |
| North Atlantic FW09/10 | +592 to +955 | **−1029 to −993** | **+592 to +1199** |

All entries are warmer minus pre-industrial elapsed model years. For example, at 31-year smoothing and 25-year persistence the North Atlantic pair crosses 8 Sv in years 16083 (pre-industrial) and 15090 (warm), when nominal forcing has fallen to 0.19585 and 0.24550 Sv respectively. It crosses 12 Sv in years 16952 and 17665, under 0.15240 and 0.11675 Sv. Even recovery to **80% of each run's own early baseline** is earlier in the North Atlantic warm run for all 36 sensitivity settings; the Arctic ordering at 80% is unresolved across settings.

Likewise, the loss side depends on the threshold used. At a fixed 4 Sv the warmer GIN fast, GIN slow, and Arctic runs cross **earlier** under every smoothing/persistence combination, despite crossing their own half-strength points later. At 2 Sv the fast GIN and Arctic runs reverse again, reaching that severe state later in the warmer configuration. No comparable 2 Sv downcrossing appears in the warm GIN slow and hold simulations for the tested settings. These are first sustained crossings in finite experiments, not locations of mathematical bifurcations.

## What this changes

The check supports one matched-experiment interpretation of improved resistance, namely later loss of half of initial flow. It does not support a single unqualified ordering for all absolute weakening or recovery metrics. It does not test the paper's proposed sea-ice or freshwater-convergence mechanisms, estimate when a real-world collapse might happen, or treat time samples as independent replicates. Forcing schedules are prescribed experiments, and sensitivity ranges here are not confidence intervals.

## Replay

Run `python3 verify.py [data-directory]` with Python, NumPy, SciPy, and the shared NetCDF C library installed. The script retrieves the eleven small archived inputs if absent and checks the author's archive MD5 values. It compares native NetCDF reads with SciPy on the classic-format inputs and independently checks crossings with both convolution/consecutive counts and sliding-window means/flags on all ten runs. The exact table calculations are in `results.txt`. No simulation reruns were required; original simulations remain the authors' work.
