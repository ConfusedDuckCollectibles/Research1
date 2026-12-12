# Which summers support Greenland’s 60% melt attribution?

**The published slope pair reproduces exactly from the authors’ archive, but that archive stops in 2023, not 2024.** In a separate public comparison, adding 2024 makes the summer surface-mass-balance trend 14–18% less negative across three regional climate model series. That shows why the endpoint matters; it does not recalculate the paper’s 60% estimate.

## What we checked

[Li et al. (Nature Geoscience, 2026)](https://www.nature.com/articles/s41561-026-02134-7) attribute about 60% of the modeled summer surface-mass-balance decline to diagnosed warm–wet and warm–dry event contributions. The [published peer-review file](https://static-content.springer.com/esm/art%3A10.1038%2Fs41561-026-02134-7/MediaObjects/41561_2026_2134_MOESM2_ESM.pdf), lines 63–70, explicitly links the reported slopes to 1979–2024. Figure 1's caption also names that range.

The [authors’ source archive](https://zenodo.org/records/21299754) contains 45 consecutive Figure 4 rows, from 1979 to 2023. Its Figure 1 year array also ends in 2023. The final bars match the 2023 record. Two implementations, using separate workbook readers and ordinary least-squares calculations, give:

| Quantity | Reproduced value |
| --- | ---: |
| Full summer trend | −5.936202 Gt/yr |
| Trend after removing the diagnosed event contributions | −2.434483 Gt/yr |
| Share of full slope removed | 58.9892% |

This reproduces the printed −5.94 and −2.43. It does not reproduce a fit that includes the 2024 summer. The authors describe the event-removed line as a diagnostic reconstruction, not a separate simulation or a causal experiment.

## Is the extra summer negligible?

We summed June–August daily surface mass balance, then fitted year on year in three columns of the separate [GEUS public daily product](https://doi.org/10.22008/FK2/OHI23Z). Each summer has 92 entries. Both fits start in 1986, the first year with full daily coverage for all three columns in this file. These are simulated series and share some climate inputs; they are not three independent observations.

| Model | 1986–2023 | 1986–2024 | Reduction in decline magnitude |
| --- | ---: | ---: | ---: |
| MAR | −4.6516 | −3.9880 | 14.27% |
| RACMO | −4.3078 | −3.6659 | 14.90% |
| HIRHAM | −2.2725 | −1.8631 | 18.02% |

Slopes are in Gt/yr. This comparison is for total summer mass balance, not the dated event contribution. A corrected 1979–2024 percentage would require both the actual 2024 inputs used by Li et al. and the associated event totals. The comparisons do not overturn the evidence for Greenland’s surface-mass-balance decline.

## Replay

```sh
curl -fL 'https://zenodo.org/records/21299754/files/main_data.zip?download=1' -o main_data.zip
curl -fL 'https://dataverse.geus.dk/api/access/datafile/110412' -o MB_SMB_D_BMB.csv
python3 replay.py main_data.zip MB_SMB_D_BMB.csv
```

The checker pins both inputs by SHA-256 and does not bundle or redistribute the source data. Research1 reproducibility note prepared with AI assistance; not externally peer reviewed.
