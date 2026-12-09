# The simulated hothouse rainfall contrast survives matching the clock

**Finding.** The two runs that bracket the reported transition end on different simulated days: day 100.229 at weaker rotation and day 43.3125 at stronger rotation. The study's analysis notebook takes the last 40 days of each file, comparing disjoint dates for this pair. On a common clock the weaker-rotation simulation still rains in substantially more uneven bursts. The gap's size, unlike its direction, depends on the analysis window.

Source: [Cmiel, Seeley and Wordsworth (2026), *Cyclones in Hothouse Climates*](https://doi.org/10.1029/2026JE009902); [versioned Zenodo data and notebook](https://doi.org/10.5281/zenodo.18684971). This is an audit of three archived simulated series at 325 K, not a new climate simulation.

## Comparison

The notebook takes the population standard deviation of domain-mean surface precipitation divided by its mean (CV) on the 40 days ending at each run's last output. Larger values mean rain is more uneven in time. The tests below retain hourly data, include both window endpoints, and use no smoothing.

| Window (simulation days) | CV, f = 5×10⁻⁵ s⁻¹ | CV, f = 7.5×10⁻⁵ s⁻¹ | CV, f = 10⁻⁴ s⁻¹ | First / second |
|---|---:|---:|---:|---:|
| Each run's last 40 days | 3.2822 | 0.7426 | 0.6135 | 4.42× |
| Common 40 days: 3.3125–43.3125 | 1.8259 | 0.7426 | 0.6538 | 2.46× |
| Common interval after day 20: 20–43.3125 | 2.4881 | 0.4393 | 0.4264 | 5.66× |
| Common late 20 days: 23.3125–43.3125 | 2.4266 | 0.4557 | 0.4515 | 5.32× |

Day 20 is the start of the author's separate time-series display, not a proven equilibrium criterion. Moving equal-length windows across the common day-20-to-43.3125 interval, the first run has higher CV in all 19 five-day, 14 ten-day, nine fifteen-day, and four twenty-day windows. Across the ten-day windows the ratio is 4.00–10.23×. In contrast, the CV ordering of the two faster runs flips: the middle run has higher CV in just five of the 14 matched ten-day windows. These windows overlap; the counts describe sensitivity, not independent replications or significance tests.

This supports a rainfall contrast between the two sampled rotation settings without needing disjoint run ages. It does not locate a critical spin rate between them, show what would happen if the shorter runs continued to day 100, or prove that a persistent cyclone rather than another mechanism caused the lower CV. The archive README says spatial 2D and 3D fields were omitted; this diagnostic does not independently verify storm size or morphology.

## Replay

Download `Hurricanes_SI.zip` from the pinned Zenodo record above (2.10 GB). Run:

```sh
python analyze.py /path/to/Hurricanes_SI.zip
```

Use Python 3.11+, NumPy and SciPy. The script verifies the archive's published MD5, extracts only three files to temporary storage, and checks the CV by two formulas. Alternatively, pass a directory containing the three extracted source netCDF files. An independent system NetCDF reader plus Python's standard-library statistics checks the hourly series and principal CVs:

```sh
python independent.py /path/to/extracted/netcdf-directory
```

The source-member CRCs are `f8324781`, `b6a81db9` and `f5035d55`, respectively. Source files are not mirrored here. See `results.txt` for the exact replay from those three members.
