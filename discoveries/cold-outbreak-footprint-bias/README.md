# Cold-grid rankings can count one outbreak several times

**Independent reanalysis; not peer reviewed.** [Tachibana et al.](https://doi.org/10.1038/s41598-026-72677-7) observed an exceptionally cold layer over the Sea of Japan on 24 January 2023. We checked that the raw ship data support the magnitude of the event. We also tested a distinct claim about frequency: treating the coldest values at different longitudes as different outbreaks can change which decades appear in an extremes ranking.

## Count outbreaks separately from grid footprints

The paper's Methods describe selecting the coldest daily 500-hPa temperature at each point on the 36°N parallel, then ranking the grid-point minima. A spatially extensive outbreak can contribute several points to such a list. The tally therefore does not on its own estimate how often outbreaks happen. Without the exact dates and grid identifiers of the paper's bars, this note does not identify repetitions in its Figure 1d.

We applied the written grid rule to the public [NOAA Physical Sciences Laboratory NCEP–NCAR Reanalysis 1 daily pressure data](https://psl.noaa.gov/data/gridded/data.ncep.reanalysis.html), an independent processing product on a 2.5° grid, not the paper's ERA5. We interpolated the 35°N and 37.5°N latitude rows to 36°N. To match the three 14-year periods and avoid the truncated 2023 months, the primary comparison uses January in all 42 years. We ranked the coldest ten entries three ways:

| Unit being ranked | 1982–1995 | 1996–2009 | 2010–2023 |
|---|---:|---:|---:|
| One record per longitude, multiple longitudes may share the date | 0 | 6 | 4 |
| One coldest grid point per day | 2 | 3 | 5 |
| Days selected from coldest to warmest, more than seven days apart | 3 | 2 | 5 |

The ten longitude records represented just **four dates**. The January 23, 2016 event supplied four records; five more came from January 23–24, 2004. An independent scalar calculation reproduces the seven-day result. With the other available months included (1982 through January 2023) the 36°N longitude rule gave **0/7/3** versus **2/5/3** with seven-day separation. The 35°N and 37.5°N native rows and three- and fourteen-day windows are in the replay. Separation is a transparent sensitivity rule, not a full meteorological classifier. The most recent period still has five of the ten January candidates in the seven-day analysis, so this does not show there is no trend. It shows that the absence of early years in the longitude list is not robust to counting the events differently.

## Keep the direct measurement separate

The [Mie University ship archive](https://atm.bio.mie-u.ac.jp/JPCZ2023/data.html) includes a near-500-hPa observation bracketed by readings of **−45.5 °C** at 500.4 and 499.9 hPa, and the corresponding standard-pressure report gives **−45.3 °C**. These independently replayed values are close to the paper's −45.4 °C. They describe a local, short-lived observation, not a whole-day gridded mean. Greater smoothing in the coarse NOAA product makes its event ranking unsuitable for judging the ship's record claim. Nothing here estimates snowfall trends, attributes them to warming, or overturns the observed cold event.

## Replay

Run `python3 fetch-noaa.py`, then `python3 test-sampling.py` with NumPy and SciPy installed. The downloader retrieves only two latitude rows at 500 hPa, around 40 MB. Optionally download the archive's `SONDE.zip` and run `python3 verify-ship.py SONDE.zip`. Both original datasets are retrieved from their custodians, not redistributed. NCEP–NCAR Reanalysis 1 data provided by NOAA PSL, Boulder, Colorado, USA.

Prepared with OpenAI assistance. No author confirmation or independent peer review.
