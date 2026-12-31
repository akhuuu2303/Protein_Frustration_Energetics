**Can a native protein's local energetic frustration explain non-additive stability changes in double mutants, beyond simple chemistry and proximity?**

This exploratory study compares a fixed-geometry, AWSEM-derived contact potential on AlphaFold models with the stability data of [Tsuboyama et al. (2023)](https://doi.org/10.1038/s41586-023-06328-6). **In short:** the model did no better than simple charge chemistry. Both proteases share a residue-order asymmetry, but structural features did not predict it and it has no independent equilibrium validation. The project is closed and archived; it is not a validated predictor or a peer-reviewed publication.

![Graphical abstract of the research workflow and decision audit](figures/graphical_abstract.png)

<sub>**a**, The V28–V63 contact in the 1CSQ AlphaFold model. **b**, Its predicted and experimental coupling for all 400 residue pairs, grouped by chemistry. Black outlines mark the native pair; each grid is scaled to its own maximum. This grid agrees better than average. **c**, Mean within-domain correlation across the benchmark, with 95% cluster intervals. **d**, Example swap cycle, 2JTV sites 42 and 50. **e**, Swap cycles left after each cumulative filter. No surviving cycle had complete repeat coverage, so this is missing validation, not failed replication.</sub>

## Findings

| Analysis | Result | Interpretation |
|---|---|---|
| Fixed-geometry pilot | Mean within-domain correlation 0.165 (95% cluster interval 0.143–0.183); 282 grids, 112 domains, 72 WT clusters, 110,205 cells | Weak agreement in shape; not a calibrated free-energy model. |
| Energy decomposition | Charge product alone: 0.164 | No compelling advantage for the full score. |
| Native placement | Advantage 0.522 kcal/mol (0.421–0.651); 221 grids | Native orientation is favored in this assay-derived contrast. |
| Exchange asymmetry | Cross-protease antisymmetric correlation 0.652 (0.616–0.680); 273 balanced grids | A symmetric fixed contact matrix misses orientation-dependent information. |
| Nonlinear control | Held-out cell RMSE 0.332 → 0.305 kcal/mol; antisymmetric correlation 0.637 | Lower error, but the shared asymmetry remains. |
| Ordinal cycle screen | 654 of 215,875 complete triangles pass six margins across both proteases | Exploratory candidates without multiplicity control; shared assay error remains plausible. |
| Structural determinants | Held-out cycle-rate RMSE 4.948 → 5.107 per 1,000 triangles | Ten structural features failed to help in all 50 alternate splits. |
| Final assay audit | 50 cycles survive nested filters; none has complete repeat-series coverage | Missing validation, not 50 failed replications. |

Grids, cells and triangles overlap, so they are not independent replicates. The two proteases are complementary readouts of one assay. No new folding mechanism is claimed. See the [decision audit](docs/closeout.md) for the reasoning behind closing the study.

## Figures

Structures are the study's AlphaFold models, chosen for illustration. [Provenance and rendering](visualization/README.md).

**Native contact preference, 2KGT.** Numbered contacts match the bars; teal is favored and rust disfavored. Z is a model score, not a measured free energy.

![Native preference scores mapped on the 2KGT structure](figures/structural_contact_map.png)

**Model versus experiment, 1CSQ V28/V63.** The black outline marks the native pair. Agreement here (r = 0.43) is stronger than the benchmark average (0.165), and the two color scales are independent.

![V28 and V63 structural contact with predicted and experimental coupling matrices](figures/structural_mutation_landscape.png)

**Swap cycle, 2JTV R42/T50.** Swapping the residues at the two sites changes inferred stability in a consistent N–G–M cycle, which survived the assay-level filters. The structure is the native construct; mutants were not modelled.

![R42 and T50 structural context with measured swap differences](figures/structural_swap_cycle.png)

<details>
<summary>Statistical figures</summary>

![Native orientation and exchange asymmetry results](figures/placement.png)

![Structural prediction results](figures/phase2c.png)

</details>

## Repository

| Path | Contents |
|---|---|
| [analysis/](analysis/) | Analysis scripts; [run order](docs/reproduce.md) |
| [results/](results/) | Selected result tables |
| [docs/](docs/) | [Decision audit](docs/closeout.md), [methods](docs/methods/) and original [plans](docs/plans/) by stage |
| [figures/](figures/), [visualization/](visualization/) | Figures, plotted data and rendering scripts |
| [sources.csv](sources.csv) | Source URLs and SHA-256 hashes |

## Reproduce

Check the archived headline results with the standard library alone:

```bash
python check_results.py
```

The full pipeline needs Python 3.13 and about 1 GB of source data; follow the [reproduction guide](docs/reproduce.md). It ran on Windows, CPU only. The scripts were later reformatted and deduplicated, and this version has not been rerun from scratch. Commit `3afb327` holds the scripts as published before that cleanup.

## Data and license

- Tsuboyama, K. et al. *Mega-scale experimental analysis of protein folding stability in biology and design*. Nature 620, 434–444 (2023). [Article](https://doi.org/10.1038/s41586-023-06328-6) · [Data, CC BY 4.0](https://zenodo.org/records/7992926). Please acknowledge the authors and see their data-use registration request.
- [Frustratometer 0.3.2](https://pypi.org/project/frustratometer/0.3.2/) supplies the AWSEM parameters and verification routines. It is not redistributed here.

Original code and documentation are under the [MIT license](LICENSE), which does not cover third-party inputs.
