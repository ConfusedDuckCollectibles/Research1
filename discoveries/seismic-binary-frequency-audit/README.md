# Do the reported seismic lines match the binaries?

A December 2026 preprint identifies four peaks in seismic recordings as gravitational waves from known compact binaries. An independent ephemeris check finds that **two of the reported lines are too far from the frequencies of the named binaries to be explained by Earth’s Doppler motion**. This is a reproducibility check on those identifications, not a search of the seismometer data.

## The frequency test

[Abma, arXiv:2612.08514v1](https://arxiv.org/abs/2612.08514v1), Tables 3–4, gives 2017 orbital periods of **6.90851 minutes** for ZTF J1539+5027 and **8.79521 minutes** for ZTF J2243+5242. The leading gravitational-wave frequency of a nearly circular binary is twice its orbital frequency, so those periods imply seismic lines near **4.82497 mHz** and **3.78994 mHz**, respectively.

We propagated the optically measured orbital periods across the whole of 2017, allowing for their measured orbital decay and for rounding of the reported seismic periods. We then allowed an Earth-to-barycentre speed of up to **32 km/s in either direction**, even along the line of sight. This exceeds [NASA’s maximum Earth orbital speed](https://nssdc.gsfc.nasa.gov/planetary/factsheet/earthfact.html) plus the speed of Earth’s equatorial rotation. The calculation uses source periods from [Burdge et al., Nature](https://doi.org/10.1038/s41586-019-1403-0) and its [reference epoch](https://doi.org/10.3847/1538-4357/abc261), and [Burdge et al., ApJL](https://arxiv.org/abs/2010.03555) for J2243. For J2243 the decay interval was deliberately widened to allow either sign.

| Binary | Expected range at Earth in 2017 | Line implied by seismic period | Minimum remaining gap |
|---|---:|---:|---:|
| J1539 | 4.82117–4.82221 mHz | 4.82497 mHz | 2.75 μHz, over 86 nominal Fourier steps |
| J2243 | 3.78792–3.78877 mHz | 3.78994 mHz | 1.17 μHz, over 36 nominal Fourier steps |

The J1539 2017 Figure 11 label corroborates the Table 3 period to the given precision. The J2243 2017 Figure 12 panel instead prints an orbital period of **8.797489 minutes**, not the **8.79521** in Table 4 and the main text. Taken literally, that figure label implies **3.78896 mHz**, still about **0.19 μHz** beyond the generous expected band (about six nominal steps), but much closer. The 1.17 μHz result refers specifically to the table and text, not to the figure.

For the table periods, bridging the gap by Doppler motion alone would require radial speeds of at least **203 km/s** and **125 km/s**, respectively, rather than the generous 32 km/s allowance.

The Fourier step is the preprint’s roughly 32 nHz plotting interval, **not** an estimate of statistical significance. The gaps are calculated between the closest edges of the optical-plus-Doppler range and the printed period’s rounding range.

There is a separate harmonic check: the same preprint reports a 320.35-second seismic signal for HM Cancri and infers an orbit twice that long. [Phase-resolved Keck spectroscopy](https://doi.org/10.1088/2041-8205/711/2/L138) identifies the orbit itself as about **321.5 seconds**. Its leading quadrupole wave should therefore have a period near **160.8 seconds**, not 320.35 seconds. This check concerns that leading harmonic, not every possible emission mechanism.

## Limits

The frequency comparison does not identify what generated the reported peaks. In particular, the window from gaps and data cleaning can produce spectral leakage outside the instantaneous Doppler range. A claim based on such a sidelobe or another mechanism would need to show that mechanism using the actual window and an independent source-phase model. The result is that the **reported periods themselves do not match** the named systems under the preprint’s interpretation. It does not test the M31 object or rule out a future seismic detection with a calibrated response and independent controls.

Run `python3 check.py` to replay the calculation using the Python standard library. The script separately checks the figure labels and calculates the radial speed required to bring the closest band edges together. This AI-assisted note is not peer reviewed.
