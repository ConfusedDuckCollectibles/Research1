# Dome C winter convection: a pressure check on the Rayleigh number

**Result.** The air density used in a December 2026 Antarctic firn preprint is too high to represent the local air at the pressure and temperatures in its own figures. Replacing it with a pressure-consistent density lowers the estimated 2022 peak Rayleigh number from 7.28 to 4.32 in the plotted series, and from 7.80 to 4.63 when rebuilding the printed equation using the same shallow-layer temperature estimate. That removes the crossing of the paper's illustrative threshold of 5 in these replays. It does **not** rule out convection or invalidate the observed isotope profiles.

Air moves through porous packed snow before being trapped in ice. If cold winter air sinks far enough into that snow, that could affect how some ice-core gas measurements are interpreted. [Harris Stuart et al.](https://doi.org/10.5194/egusphere-2026-7447) fit winter isotope profiles better by adding downward air motion, and use the Rayleigh number in Section 5.2.3 and Figure 6 as independent physical support for interpreting that motion as buoyancy-driven convection. They describe the calculation as qualitative. The fit and the threshold check are separate pieces of evidence.

## Reproducible check

Equation 7 uses density both in the buoyancy term and in the heat diffusivity denominator, making the result proportional to density squared when its other inputs are held fixed. The printed density is 1.36 kg/m³. For comparison, at the depicted 619–667 hPa and the paper's 219 K site mean, dry-air density from p/(R T) is about 0.99–1.06 kg/m³. At that pressure, 1.36 kg/m³ would imply 159–171 K. The 2022 temperature curves are not that cold.

We extracted the vector paths in the public preprint's Figure 6 (station pressure, modeled surface-to-6 m temperature difference and plotted Rayleigh number) and Figure B1 (modeled 0.3 m temperature). The re-extracted pressure track agrees closely with the [AMRDC Dome C II three-hour archive](https://amrdcdata.ssec.wisc.edu/api/3/action/package_show?id=dome-c-ii-automatic-weather-station-2022-quality-controlled-observational-data), aggregated by day: about 0.061 hPa RMS across all 365 days. That agreement checks the pressure units and axis extraction; we do not treat the archive as an independent weather station or independent pressure record. For a representative layer temperature, we used the near-surface temperature plus half the modeled temperature difference. This is a proxy, not an exact conductivity-weighted mean.

| 2022 calculation | Approximate peak | Days at or above 5 |
|---|---:|---:|
| Figure 6, as drawn | 7.28 | 52 |
| Printed Eq. 7 and its fixed density | 7.80 | 62 |
| Figure 6 rescaled by measured pressure and layer-temperature density | 4.32 | 0 |
| Printed Eq. 7 with measured pressure and layer-temperature density | 4.63 | 0 |

The two original routes differ by about 6–7% in amplitude. We preserve both rather than assuming the exact plotting constants. Using 219 K instead gives peaks 3.99 and 4.27. Allowing thermal expansion and viscosity to vary with the same layer-temperature proxy gives about 4.61 and 4.94, respectively. Taking the colder near-surface temperature as representative of the whole 6 m layer is less physically representative: the density-only rescaled figure stays below 5, but the density-only Eq. 7 replay reaches about 5.03 on one day. This sensitivity is one reason the narrow claim here concerns the stated local-density rationale, not an absolute convection threshold.

## Limits

The threshold of 5 is an illustrative value from a heterogeneous snow simulation by [Jafari and Lehning](https://doi.org/10.3389/feart.2023.1167760), not a universal cutoff measured for Dome C. Holding the other printed inputs fixed, increasing permeability by about 8–16% would restore a crossing in the two layer-temperature cases. Spatial variability, local geometry, alternative mixing and the return flow are not determined by this replay. The paper itself discusses those limitations. We did not rerun its isotope-transport model, re-estimate the deeper ice-core signal, or infer a new paleoclimate correction.

## Replay

With Python 3, NumPy and PyMuPDF, run these from this directory:

    python fetch_inputs.py
    python station.py

The manifest pins the open source inputs by SHA-256. The scripts extract all values used directly from the source paths. No source PDFs or weather files are redistributed. See `results.txt` for the numeric replay. This is an AI-assisted research audit, not externally peer reviewed.
