# The current geodynamo archive does not reproduce the paper’s Figure 7 configuration

[Bonnet Gibet and Tosi, arXiv:2603.25232v2](https://arxiv.org/html/2603.25232v2#S4.F7) compare two inversions because their model cannot fit the quoted recent mantle cooling and surface heat-loss constraints together. **Figure 7 shows the mantle-cooling inversion, but the latest released plotting script populates its corresponding panel from the surface-heat-flow inversion.** These are the two alternatives that the study deliberately separated, not two names for the same data.

## Trace the difference

| Source | Panel k / third likelihood panel | Other details |
|---|---|---|
| Paper v2, [Figure 7 and §4.2](https://arxiv.org/html/2603.25232v2#S4.F7) | Average mantle cooling over the last 2 Gyr (K/Gyr) | 60 reference chains in caption; the published panel h displays 26.51%. |
| [Archive v3](https://zenodo.org/records/22029651), figure script | Cooling-rate column from reference chains; Gaussian target −95 ± 15 K/Gyr | Reads up to 60 reference chains, although the acceptance-rate plot itself loops over at most 30 traces. |
| [Archive v4, linked from the paper's data DOI](https://zenodo.org/records/25048736), same script and output filename | Surface heat-loss column from the separate surface-flux inversion; Gaussian target 39 ± 1 TW | Reads at most 30 reference chains; plots their acceptance traces but labels the panel with an average from the surface-flux chains. |

Both scripts write the likelihood figure to the same filename. This is a source-configuration comparison, not a new fit. To reproduce the figure as printed, the v3 script identifies the intended input and variable. A full replay should also explicitly plot the intended 60 chains, with the acceptance label computed from that same set. The paper's count of roughly four million retained models should not be read as four million accepted proposals: with 4.5 million proposals and a 26.5% acceptance rate, roughly 1.19 million proposals are accepted before burn-in. Keeping the previous state after a rejection is normal MCMC practice, not an error.

## The printed equation and released forward model use opposite signs

On the model's forward clock (zero at formation), printed Eq. (32) decreases the mobile-lid fraction. The code in both archives instead increases it, agreeing with the caption, with the order of regimes described in the text, and with the paper's reported transition example. For a 1.7 Gyr midpoint and 0.7 Gyr half-duration, the printed equation gives mobile fractions of 0.953 at 1.0 Gyr and 0.047 at 2.4 Gyr. The code gives 0.047 and 0.953, respectively. In a separate execution check, the v4 standalone core YAML fails to parse because a stray line appears in the time-step section; the previous v3 version lacks that line.

## Reproduction and limits

Run `python3 replay.py` (Python 3.10+). It fetches only bounded public ranges of the official ZIPs, verifies the extracted members' ZIP CRCs, reports SHA-256 hashes, inspects the plotting assignments with Python's AST, and independently evaluates both forms of the transition. If PyYAML is installed, it also checks that the v4 standalone YAML is invalid. The published figure axis was checked against the [actual paper image](https://arxiv.org/html/2603.25232v2/Prior_likelihood_jSedi.png), not inferred from its caption alone.

We did not rerun the inversion or recalculate the posterior on Archean plate tectonics, core conductivity, or dynamo longevity. The released code and the paper’s illustrated trajectory use the intended increasing transition, so the reversed printed expression is not evidence that its simulations used reversed physics. No author source or posterior samples are redistributed. This audit has not been independently peer reviewed.
