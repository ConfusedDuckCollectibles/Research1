# A one-year result labeled as two years in a COAPT subgroup

**What we found:** A published abstract gives the one-year outcome numbers under a two-year label. An FDA summary reverses the treatment and control numbers in its one-year prose; its figure labels them the other way. Getting the horizon and group labels right changes the description of this small, exploratory subgroup, not the overall COAPT trial result.

COAPT tested whether adding a transcatheter mitral valve repair to medical therapy helped people with secondary mitral regurgitation and heart failure. A later analysis asked whether the result might differ for a subgroup with a smaller effective regurgitant orifice area (≤0.30 cm²) and a larger indexed left ventricular end-diastolic volume (>96 mL/m²). This note checks the cumulative outcome of **death from any cause or a first heart-failure hospitalization** in that subgroup (22 assigned to repair plus medical therapy and 34 to medical therapy alone).

## Which numbers belong where?

| Source and time horizon | Repair plus medical therapy | Medical therapy alone |
| --- | ---: | ---: |
| 12 months, sponsor's Figure 5 in its public CMS filing | 27.8% | 33.1% |
| 24 months, FDA Figure 16a and sponsor's Figure 6 | 27.8% | 55.3% |
| 24 months, peer-reviewed paper's main Results section | 27.8% | 55.5% |

- **Abstract horizon.** The [JAMA Cardiology subgroup paper](https://jamanetwork.com/journals/jamacardiology/fullarticle/2775801) labels 27.8% versus 33.1% (P=.83) as 24 months. That exact comparison is at 12 months in [the sponsor's public CMS filing](https://www.cms.gov/Medicare/Coverage/DeterminationProcess/downloads/Calvert_comment_09122019.pdf#page=8), Figure 5. The article's own 24-month Results say 27.8% versus 55.5%, hazard ratio 0.53 (95% CI 0.21–1.35; P=.18). For the other subgroup, the abstract's 31.5% versus 50.2% also matches the labeled 12-month annotations in Figure 16b and the sponsor's Figure 6, not the 44.3% versus 70.0% in the article's 24-month Results. We keep the regulatory 55.3% distinct from the later article's 55.5%; this audit does not infer the source of that smaller difference.
- **FDA arm order.** [FDA Summary of Safety and Effectiveness Data P100009/S028](https://www.accessdata.fda.gov/cdrh_docs/pdf10/P100009S028B.pdf#page=30), page 30, puts 33.1% before 27.8% in its description of the device group versus control. Its own Figure 16a and the [filed device labeling, Figure 17.13A](https://www.accessdata.fda.gov/cdrh_docs/pdf10/P100009S028D.pdf), assign 27.8% to device and 33.1% to control. That's a reversal of the 5.3 percentage-point descriptive difference, not a change from nonsignificant to significant.
- **The horizon mismatch is not confined to the abstract.** A [published NHLBI workshop overview](https://pmc.ncbi.nlm.nih.gov/articles/PMC7935447/) describes the 0.90 hazard ratio (0.33–2.43, P=.83) as a two-year subgroup result. That estimate is in the sponsor's **one-year** Figure 5. The reference attached to that sentence is a separate TVT registry analysis (its reference 13), not the JAMA subgroup report.

## Independent check using only counts at risk

The FDA table starts with 22 and 34 and shows 13 and 22 still at risk at 12 months, then 8 and 5 at 24 months. Under ordinary Kaplan–Meier accounting, if exactly \(e\) events occur while the risk set drops from \(n\) to \(r\), cumulative risk in that interval is between \(e/n\) (all events precede censoring) and \(e/(r+e)\) (all censoring precedes events). We treat displayed risks as rounded to 0.1 percentage point and events as counted consistently with the risk-table boundaries. The formula and an independent enumeration of event/censoring orders both give:

| Arm | Events through month 12 compatible with the graph | Additional events through month 24 |
| --- | ---: | ---: |
| Repair plus medical therapy | 5–6 | 0 |
| Medical therapy alone | 11 | 3–7 |

The second row shows why 33.1% and 55.3% cannot both describe the control curve at month 24. The ranges are **compatible event counts**, not recovered patient records. They depend on ordinary risk-set and event accounting, not a claim about the precise days or who experienced the events. The supplementary replay also shows that comparing the two disjoint COAPT subgroups' 24-month hazard-ratio point estimates (.53 versus .48) gives a ratio close to 1 with a wide approximate interval (.42–2.88); the two P values do not establish a treatment-by-geometry interaction.

Run with Node.js: `node replay.cjs`. Compare with `expected.json`. The script also gives two separate aggregate checks discussed in [context.md](context.md). All inputs are published aggregate figures, not patient-level data.

This AI-assisted reproducibility note is not peer reviewed. It does not change trial results, establish which patients should receive treatment, or offer medical advice.
