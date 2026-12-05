# Two viable clocks for the white dwarf HS 0209+0832

The TESS light curve reproduces the published **4.399-day** signal, but its formal fit does not isolate a single period. In a replay of the four public two-minute light curves, a second narrow solution at **4.374 days** is nearly as good. The data strongly favor a modulation over a flat light curve in this fitting setup; the ambiguity is about its timing, not whether the two periods are two objects. This is relevant to scheduling follow-up at a predicted phase: the two frequencies differ by roughly **0.48 cycles over one year**.

## What we checked

Williams et al. report a 4.399 ± 0.026-day periodicity and describe the one-sigma interval as a contiguous region with profile χ² within one of its minimum. We downloaded TESS/SPOC sectors 42, 43, 70 and 71 for TIC 337075714. We selected finite PDCSAP data with positive errors and QUALITY=0, clipped at five standard deviations around each sector's median, normalized by sector medians, and fit an error-weighted sinusoid with a common phase/amplitude and per-sector baselines. A coarse period search uses half-hour bins only to locate maxima; quoted fits and intervals use all 57,052 included two-minute cadences. A separate FITS reader and implementation using sector-wise normal equations obtained the same solutions.

| Two-minute data, shared sinusoid | Period (days) | χ² above the best fit | Local portions of the common Δχ² ≤ 1 set |
|---|---:|---:|---|
| Best period | 4.399118 | 0 | 4.398266–4.399966 |
| Lower-period alias | 4.374027 | 0.739 | 4.373593–4.374459 |
| Higher-period alias | 4.424540 | 1.923 | Outside the set |

An alternative run with a single global baseline after normalization still places the 4.374-day solution within one unit of the best fit (Δχ² about 0.92). The alternate solution is therefore inside the nominal one-unit set under both baseline choices, but the set has separated segments, not one continuous interval between the peaks. The published ±0.026-day number spans the lower alias and is not understated on that side in this comparison. The exact authors’ code and other implementation choices were not available; this is an independent replay, not a claim about their exact calculation. The ~0.025-day alias spacing is consistent with cycle-count ambiguity across the gap between the 2021 and 2023 observations.

## Reproduce and interpret

From this directory, run:

```sh
python fetch.py
OPENBLAS_NUM_THREADS=1 python replay.py
OPENBLAS_NUM_THREADS=1 python crosscheck.py
```

Python with NumPy and SciPy is required; the second implementation additionally uses CFITSIO (Linux `libcfitsio.so.10`). [MAST's archive](https://stdatu.stsci.edu/tess/bulk_downloads.html) hosts the source files. The script pins the exact FITS paths and checksums. This repository does not redistribute observations or paper figures. See [the primary article](https://www.nature.com/articles/s41550-026-02983-7), especially its photometric-period method, for the purpose and scope of the original analysis.

These χ² numbers use the tabulated uncertainties and do not account for every possible time correlation or uncertainty in the light-curve reduction. The alternative periods are timing alternatives for the same light curve; this does not distinguish a planet from another source or challenge the separate abundance measurements. New independent observations, not a choice of alias from this replay alone, are needed to anchor a longer-baseline ephemeris. AI-assisted analysis, independently replayed in two implementations; not externally peer reviewed.
