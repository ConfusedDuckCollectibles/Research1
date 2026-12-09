# Venus-SCEM albedo audit: an impossible input outside the published Venus run

**One cell of the released albedo table is 30.1677, but it cannot affect the published Venus baseline.** The fixed Venus orbit in the model never receives enough sunlight for the interpolation to touch that cell. The issue matters if the same table is reused at higher incident flux.

Salazar and Wordsworth’s [Nature Astronomy study](https://www.nature.com/articles/s41550-026-03020-3) couples atmospheric tides, rotation, and cloud reflectivity. This is an input-table and interpolation audit, not an independent reconstruction of Venus’s past.

### Where the file goes wrong

At [the public source revision audited](https://github.com/andreamsalazar/Venus_SCEM/tree/ded764d32ee12936e36af0c422cd8e3d3c2cf63e), the [loaded 6 × 14 albedo table](https://github.com/andreamsalazar/Venus_SCEM/blob/ded764d32ee12936e36af0c422cd8e3d3c2cf63e/model/input_data/albedo_Yang_matrix.npy) has 83 entries in [0, 1] and one outside that range. Zero-indexed cell `[5,11]` is **30.1676970082**, at the one-day grid row and a stellar flux of **2,993.429 W/m²**. The other tracked copy of the table is byte-identical. Reading the underlying doubles directly and loading them with NumPy give the same result.

For the baseline model’s [bilinear interpolation](https://github.com/andreamsalazar/Venus_SCEM/blob/ded764d32ee12936e36af0c422cd8e3d3c2cf63e/model/run_Venus_evolution.py#L41-L50), this entry can only contribute between its neighboring flux knots, **2,695.817 and 3,282.221 W/m²**, and above the adjacent spin-frequency knot. The released solar evolution and fixed semimajor axis give a maximum **2,624.901 W/m²** even at the nominal present, about **70.916 W/m²** below the affected interval. The modeled habitable phase ends at or before 4 Gyr, when the flux is only **2,494.741 W/m²**. Changing this entry alone cannot change the model interpolation anywhere in the published Venus flux range.

### A brighter-orbit stress test

For a hypothetical **2,800 W/m²** and **8-day solar day**, as read by the model’s frequency axis, the table returns an albedo of **1.08086**. The code’s global absorbed energy calculation, `S × (1 − albedo) / 4`, then gives **−56.6 W/m²**. Substituting *any* physically admissible value from 0 to 1 at this one cell gives **+440.8 to +457.8 W/m²**, all above the baseline 300 W/m² runaway threshold. The spurious below-threshold result is therefore attributable to this one cell, not to the choice of replacement. This is a stress test of the input and the threshold, **not** a simulated planet or a result about exoplanet habitability. The intended value is unknown.

### What the 130-million-year average represents

The [released baseline summary](https://github.com/andreamsalazar/Venus_SCEM/blob/ded764d32ee12936e36af0c422cd8e3d3c2cf63e/baseline/concatenate_all.out) implies **5,475** of 50,000 runs reached the code’s modern-spin class, and **1,099** of those also entered the modeled habitable state. The **1,099-run subset** is the one used for the reported mean of about **135 million years** and maximum of **286 million years**, rounded in public summaries. The fraction **2.198%** is a property of the simulation design, not an estimate that Venus had a 2.198% chance of being habitable. For instance, sampling uniformly in rotation rate across the baseline’s 1–400 day period range gives periods longer than four days only **24.812%** of the proposal weight.

### Reproduce

Fetch the pinned public [source archive](https://github.com/andreamsalazar/Venus_SCEM/archive/ded764d32ee12936e36af0c422cd8e3d3c2cf63e.tar.gz) and run `python3 audit.py path/to/unpacked/source` with NumPy and SciPy. [Expected output](results.txt) compares independent bilinear interpolation against SciPy and tests the baseline flux envelope. The audit does not execute the model, unpickle simulation files, or depend on downloading the separate [simulation archive](https://doi.org/10.5281/zenodo.22646405).
