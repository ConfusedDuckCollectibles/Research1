# Thwaites Glacier: when the paper and its figures disagree

**The published text rules out one ridge-crossing scenario that the paper's own figure and data show occurring in the model.** This is a reproducibility finding, not a new projection of sea-level rise.

## Ridge crossing

[The study](https://doi.org/10.1038/s41467-026-77976-1) models how far warm seawater reaches underneath grounded ice at Antarctica's Thwaites Glacier. Mouginot Ridge is a bump in the sea floor that helps hold back the glacier's retreat. In “Simulating the future of Thwaites Glacier,” the paper says no run with a 1 km grounding zone crosses the ridge by 2100, irrespective of melt rate.

[Figure 5b](https://www.nature.com/articles/s41467-026-77976-1/figures/5) instead shows the 1 km curve (dark blue) rise above zero. In the [publisher's source workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-77976-1/MediaObjects/41467_2026_77976_MOESM3_ESM.xlsx), sheet `Figure 5`, column `L=1 km probability` first becomes positive in 2032 and reaches 0.4666666666666667 in 2100. That is 46.7% in the reported ensemble, consistent with 7 out of 15 melt-rate settings. At zero grounding-zone length the workbook stays at zero. At 2 km, the 2100 value is also 46.7%. Figure 5a instead tracks average position across melt rates. An average position short of a ridge is compatible with some individual runs crossing it.

## Sea-level percentage

The paper describes its 19.4 mm estimate for the 3 km case as a 130% increase over the ISMIP6 ensemble mean. At 2100, the workbook's `Figure 4b` sheet gives 19.425645 mm and a mean of 15.199349 mm. The first number is **127.8% of** the second, or **27.8% higher**. The separate 5 km scenario is 30.153669 mm, about 1.98 times the same mean. This arithmetic does not contradict the paper's approximately twofold comparison for that scenario at a fixed melt rate of 110 m/year.

## Reproduce

Download the linked source workbook and run `python verify.py path/to/workbook.xlsx` with Python 3 and `openpyxl`. The script checks the workbook hash, reads the exact rows by label, tests the probability grid, and recomputes the percentage using decimal arithmetic. The plotted rise of the dark-blue curve is a separate visual cross-check, not an independent model run; exact values here are from the workbook.

We did not rerun the ice-sheet model or identify which individual trajectories crossed. The figure's fraction of simulated cases is not a measured probability for the real glacier. This AI-assisted public-source check has not been externally peer reviewed.
