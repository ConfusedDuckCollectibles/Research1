# Recent permafrost change agrees across model combinations, but the crossing year does not

The public archive for Su et al.'s [cryosphere planetary-boundary assessment](https://doi.org/10.1126/science.aef5636) gives a 2000–2014 ensemble mean ground temperature of **−5.76 °C**, or **0.79 °C above** the archive's modeled preindustrial upper reference. The comparison remains positive when any one of the five models is removed. The year after which the model average stays above its reference through 2014 is much less stable: dropping one model moves it anywhere from **1925 to 2000**.

The paper's first-release Table 1 prints the current temperature as `−5.`, with bounds of −6.0 to −5.3 °C. Reading the archived 2000–2014 annual series gives **−5.76 °C** (−5.8 °C to one decimal). Averaging the published lower and upper envelope series over those same years gives −6.04 and −5.30 °C, consistent with the two printed limits after rounding. The table's incomplete central value is not needed to establish the direction of the departure.

| Archived diagnostic | Preindustrial reference | 2000–2014 mean | Difference |
| --- | ---: | ---: | ---: |
| Mean annual ground temperature | −6.553 °C | −5.764 °C | +0.789 °C |
| Permafrost area | 14.808 million km² | 13.726 million km² | −1.081 million km² |

### What varies with the model choice

- In the five-model average, the first annual temperature exceedance after 1899 is 1926, but it is intermittent. All annual values from **1991 through 2014** are above the reference. A trailing 10-year comparison against a like-smoothed baseline gives **1995** as its first continuously above-reference endpoint.
- The temperature difference remains **+0.54 to +0.99 °C** in every leave-one-model-out average for 2000–2014. The corresponding area difference remains **−1.33 to −0.75 million km²**.
- Comparing each model with its **own** preindustrial reference, four of five are beyond it in 2000–2014 for both temperature and area. The same model, GFDL-ESM4, is the exception on both measures: its recent mean is 0.068 °C cooler and its area 0.122 million km² larger than its respective limits. This model nevertheless crosses both limits in its later annual values within the record.

### Method and scope

The baseline uses the 95th percentile of 1850–1899 for temperature and the 5th percentile for area, read from the corresponding annual series. For the leave-one-out test, the mean annual series and baseline percentile are recomputed together; no model is compared against another model's absolute baseline. A crossing here refers to this empirical benchmark and this finite record, **not a physical tipping point, a permanent departure beyond 2014, or a probability**. The models are not independent observations. The paper describes a clear departure emerging in the 1980s; that description need not be identical to this stricter continuous-exceedance rule.

### Reproduce

Download `HP-FF/SOS-Cryo-v1.0.0.zip` from the authors' [Zenodo archive](https://doi.org/10.5281/zenodo.22992170), then run `python3 replay.py SOS-Cryo-v1.0.0.zip`. The standard-library checker verifies the archive hash and reads saved spreadsheet cell values, without running the authors' spreadsheet or plotting code. A separate dataframe replay matched the values and dates. This AI-assisted sensitivity check has not been externally reviewed.
