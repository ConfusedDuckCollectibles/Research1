# Is 2010 WD81 really in Neptune’s 3:1 resonance?

**Yes in the integrations tested here, not merely close in period.** The nominal orbit and ten tested orbit variants stayed on the same asymmetric part of the 3:1 resonance over 10 million simulated years. The nominal resonant angle stayed between **30.6° and 142.2°** in the main run, with a circular mean of **94.9°**. An intentionally displaced control circulated instead.

2010 WD81, also called TESS TNO-2, is the possible dwarf planet independently found in archived images. This note is about its orbit, not its size, shape, official dwarf-planet status, or discovery priority. Han et al. plotted it near the 3:1 marker. A position on that plot cannot tell whether an object actually stays in step with Neptune.

![The object’s resonant angle oscillates rather than traversing the full circle. The chart shows the first 100,000 years of the 10-million-year run.](angle.svg)

## What was tested

The resonance diagnostic was the eccentricity-type angle **3λ − λₙ − 2ϖ**, where λ is the object's mean longitude, λₙ is Neptune’s, and ϖ is the object's longitude of perihelion. A near match in orbital periods can still let this angle sweep around the full circle. Here it oscillated on the positive side. The plotted curve is simulated, not measured.

| Run | Tested orbits | Angle result |
|---|---:|---|
| Four giant planets, 10 Myr, 0.5-year step | Nominal + 8 fixed-seed draws from the JPL covariance | All confined to about 30–144° across the stored samples |
| Four giant planets, 10 Myr, 0.4-year step | Nominal + upper and lower semimajor-axis variants at approximately 3σ | All confined to about 28–158°; the displaced control circulated thousands of times |
| Four giant planets, 2 Myr, 0.25-year step | Nominal + the same 8 covariance draws | Same asymmetric region |
| Eight planetary barycenters, 75 kyr, ~5.5-day step | Nominal + 2 covariance draws | Same asymmetric region |
| Independent numerical scheme, four giant planets, 50 kyr | Nominal, adaptive IAS15 | About 34–134°; direct Cartesian-element check agrees with the REBOUND angle |

The nominal initial state rebuilt from the covariance-epoch heliocentric elements agreed with the separately queried Horizons Cartesian state to better than one metre. Outer-planet runs fold the inner-planet masses and momentum into the central body, treat WD81 as a test particle, and omit dwarf planets and minor bodies. There is also a one-million-year backwards check. Neither the sampled covariance nor these Newtonian integrations establish stability on all possible orbits or over the age of the Solar System. No new astrometry, albedo, or size was measured. This is an independent computational note, not peer-reviewed work or an official catalogue classification.

## Reproduce

Install Python 3.10+ and the packages in `requirements.txt`. The small `initial.json` file pins the data, including the separate JPL covariance epoch (JD 2456341.5 TDB). The commands save local `.npz` time series. The two 10-Myr runs take longer than the checks.

```sh
python -m pip install -r requirements.txt
python resonance.py forward10m giants .5 10000000 8 --sample 200
python resonance.py extrema10m giants .4 10000000 -2 --sample 200
python resonance.py forward2fine giants .25 2000000 8 --sample 100
python resonance.py backward1m giants .35 1000000 4 --sample 100 --sign -1
python resonance.py all-pilot all .015 75000 2 --sample 100
python angle_check.py
python summarize.py forward10m extrema10m forward2fine backward1m all-pilot
```

Here `-2` selects the two approximate covariance extrema and a control whose nominal heliocentric semimajor axis is increased by 2.5 au at the initial epoch. The linearized extrema are sensitivity probes, not a uniform sample of a confidence region.

**Sources:** [Minor Planet Center designation and astrometry](https://minorplanetcenter.net/mpec/K26/K26XG2.html) · [Han et al., discovery preprint](https://arxiv.org/abs/2611.18452) · [NASA/JPL small-body solution](https://ssd-api.jpl.nasa.gov/sbdb.api?sstr=2010%20WD81&full-prec=true&cov=mat) · [JPL Horizons documentation](https://ssd.jpl.nasa.gov/horizons/manual.html) · [JPL planetary masses](https://ssd.jpl.nasa.gov/astro_par.html) · [Gladman et al., dynamical classification](https://web.gps.caltech.edu/~mbrown/out/kbbook/Chapters/Gladman_Nomenclature.pdf) · [Rein & Liu, REBOUND](https://doi.org/10.1051/0004-6361/201118085).

Analysis and write-up prepared with ChatGPT. Only the numerical input fields needed for the replay are included; the original provider material is not relicensed.
