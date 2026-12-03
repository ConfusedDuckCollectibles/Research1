# Reading the Thwaites sea-level projection from its published calibration

**The paper's 30 mm result is a higher-melt scenario, not the centre of the distribution shown in its calibration figure.** We traced that figure's probability bands and mapped them through the paper's own 105 sea-level simulations. The resulting average is about **19.2 mm by 2100**. In a wider sensitivity test, it stayed below **22.7 mm** over the plotted area. This is a replay of one model under its stated constant-forcing scenario, not a new forecast for Thwaites or Antarctica.

## What the picture and the model runs show

The [Poinelli et al. paper](https://doi.org/10.1038/s41467-026-77976-1) varies the rate of basal melting and the inland length over which seawater melts the ice. Its Figure 4a shows contours of the parameters that fit past observations. Supplementary Table 5 gives 2100 sea-level contributions for each tested pair. Figure 4b instead illustrates selected lengths at a fixed melt rate of 110 m/year. These are different ways to summarize the model.

| Replay of Figure 4a and Supplementary Table 5 | Sea-level contribution |
|---|---:|
| Average weighted by the midpoints of the visible contour bands | 19.2 mm |
| Average when each pixel can take any density within its displayed band | 17.7–20.8 mm |
| Highest average after also shifting axes and widening the permitted density bands | 22.7 mm |
| Average within the figure's highest probability band | 16.4 mm |
| Share at or above 30 mm with midpoint weighting | about 8% |
| Largest share at or above 30 mm in the wider stress test | about 20% |

We obtained nearly identical results from the publisher's 685-pixel and 2,002-pixel versions of Figure 4. They are two renderings of the same data, not independent observations. The analysis covers the visible plotted prior domain. The legend masks some low-melt/small-zone combinations, and the figure crops melt rates below 50 m/year. In Supplementary Table 5 those combinations have lower sea-level contributions, not a hidden 30 mm peak. The stress-tested figures are sensitivity results, not confidence bounds on real sea-level rise. The replay assumes the colors are linear probability-density bands as indicated by the legend and uses bilinear interpolation within the simulation grid.

## An independent check against the supplement

The 110 m/year, 3 km simulation yields 19.4 mm, while 110 m/year and 5 km yields 30.2 mm in Table 5. Tables 1–4 list a main-trunk retreat error of 258.5 km² and a speed-up error of 134 m/year at the former setting, versus listed observational scales of 25 km² and 18.3 m/year. Combining the four available diagnostics with independent Gaussian errors is one explicit sensitivity test, not a reconstruction of the authors' full likelihood. It gives an average of about 15–16 mm, depending on how the tabulated absolute errors are interpolated. The full discharge grid and final likelihood aggregation are not specified in the figure workbook, so we do not infer how the authors combined their five diagnostics. The 2026 [coupled ice–ocean study](https://doi.org/10.5194/tc-20-7209-2026) also supports a role for shelf damage, which is not independently varied in this calibration.

A [prior public critique](https://teapaw.org/pbrown4348/status/2115499954470875432) already noted the conditional 30 mm scenario, the ambiguity of the likelihood, and the table discrepancies. The added result here is the numerical integration of the **published probability figure itself**, including the sensitivity to reading the contour bands. The paper's illustrative 30 mm scenario remains a model outcome. Neither this replay nor the source figure rules it out.

## Replay

From this directory, install NumPy, SciPy, Pillow and OpenPyXL. Retrieve the publisher's files:

```sh
base='https://media.springernature.com'
fig='springer-static/image/art%3A10.1038%2Fs41467-026-77976-1/MediaObjects/41467_2026_77976_Fig4_HTML.png'
curl -fL "$base/full/$fig" -o fig4.png
curl -fL "$base/lw685/$fig" -o fig4small.png
supp='https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-77976-1/MediaObjects/41467_2026_77976_MOESM'
curl -fL "${supp}3_ESM.xlsx" -o 3_ESM.xlsx
curl -fL "${supp}1_ESM.pdf" -o 1_ESM.pdf
sha256sum -c sources.sha256
pdftotext -layout 1_ESM.pdf supp.txt
python posterior.py
python grid.py
```

No third-party figures or worksheets are redistributed. This independently reproducible research note was prepared with AI assistance and has not been peer reviewed.
