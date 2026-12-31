# Protein Frustration Energetics

**An exploratory computational study of native contact energetics, mutational coupling and residue-order asymmetry in protein stability landscapes.**



## Research question

Can a native protein's local energetic frustration explain non-additive stability changes across double-mutant amino-acid landscapes, beyond simple chemistry and structural proximity? We investigated this question using the experimentally inferred thermodynamic stability dataset of [Tsuboyama et al. (2023)](https://doi.org/10.1038/s41586-023-06328-6) and AlphaFold models, using a fixed-geometry AWSEM-derived contact potential and successive controls for model misspecification and assay artefacts.

This repository is a research archive, not a validated prediction tool or a peer-reviewed publication. The study was closed after the final audit because the surviving observations lacked independent equilibrium validation and a robust structural predictor.

## Graphical abstract

![Graphical abstract of the research workflow and decision audit](figures/graphical_abstract.png)

## Principal findings

| Analysis | Result | Interpretation |
|---|---|---|
| Fixed-geometry pilot | 282 grids, 112 domains, 72 WT clusters; 110,205 aligned cells | Mean within-domain matrix correlation 0.165 (95% cluster interval 0.143–0.183). |
| Energy decomposition | Charge-product correlation 0.164 | The full score did not offer a compelling advantage over simple charge chemistry. This is a shape comparator, not a calibrated free-energy model. |
| Native placement | Advantage 0.522 kcal/mol (0.421–0.651), 221 grids | Native orientation was favored in this assay-derived contrast. |
| Exchange asymmetry | 273 balanced grids; cross-protease antisymmetric residual correlation 0.652 (0.616–0.680) | Orientation-dependent information is missed by a purely symmetric fixed contact matrix. |
| Nonlinear control | Held-out cell RMSE 0.332 to 0.305 kcal/mol; residual antisymmetric correlation 0.637 | Allowing monotonic nonlinearity and symmetric chemistry reduced error without removing the shared asymmetry. |
| Ordinal cycle screen | 654 of 215,875 complete triangles passed a six-contrast margin screen across both proteases | Exploratory candidates, not multiplicity-controlled individual discoveries. Shared assay error remained a plausible confounder. |
| Structural determinants | Held-out cycle-rate RMSE 4.948 to 5.107 cycles per 1,000 triangles | Ten structural features failed to improve prediction in all 50 alternate splits. |
| Final assay audit | 50 cycles survived nested conservative filters; none had complete repeat-series coverage | Missing independent validation, not 50 failed replications. |

All intervals and comparisons refer to the original exploratory analysis. Grids, cells and triangles overlap and are not independent biological replicates. The two proteases are complementary readouts of the same assay. Neither assay agreement nor the surviving cycles establish a new folding mechanism.

## Structural visualizations

### 1. Native contact energy mapping — 2KGT

![Native preference scores mapped on the 2KGT structure](figures/structural_contact_map.png)

The nine analysed contacts are mapped onto the study's AlphaFold model. The line colors represent the AWSEM-derived native preference Z for each pair, not an atom-level electrostatic potential or experimentally measured free energy.

### 2. Model versus experimental mutational landscape — 1CSQ

![V28 and V63 structural contact with predicted and experimental coupling matrices](figures/structural_mutation_landscape.png)

V28 and V63 mark the native positions underlying a 20 × 20 double-mutant grid. The experimental and fixed-geometry model residuals are displayed on independent color scales. This deliberately illustrative grid has stronger agreement than the overall benchmark.

### 3. Structural context of a swap cycle — 2JTV

![R42 and T50 structural context with measured swap differences](figures/structural_swap_cycle.png)

The N–G–M cyclic ordering survived conservative assay-level filters. The rendered structure is the native construct, not a predicted structure of the mutants. Neither the shared protease readouts nor the stress-test results establish a physical coupling mechanism.

The figures use the original study's deposited models and archived numerical outputs. See [visualization/](visualization/) for exact plotted data and rendering instructions.

## Additional statistical figures

![Native orientation and exchange asymmetry results](figures/placement.png)

![Structural prediction results](figures/phase2c.png)

## Research workflow

1. **Pilot:** map construct coordinates to structures, align empirical and model matrices, estimate correlations, and compare native frustration with matched contacts.
2. **Follow-up:** decompose contact terms, test sparse coupling detection, approximate side-chain repacking and unfolded-state electrostatics, then examine exchange asymmetry.
3. **Phase 2A/2B:** test nonlinear symmetric models and ordinal swap cycles, with repeated-series and correlated-error sensitivity controls.
4. **Phase 2C:** test structural determinants using WT-cluster-held-out folds, alternative partitions, refitted uncertainty and chemistry controls.
5. **Decision audit:** trace the selected cycles back to fitted protease K50 before conversion to stability, apply stricter filters and examine repeat coverage.

## Repository contents

- [analysis/](analysis/) — original computational scripts, including model fitting, sensitivity analyses and checks.
- [results/](results/) — selected numerical tables from the completed analyses.
- [docs/](docs/) — stage-specific methods, original planning notes and [final decision audit](docs/Closeout.md).
- [figures/](figures/) — graphical abstract, structural maps and statistical figures.
- [visualization/](visualization/) — PyMOL and figure composition scripts with exact plotted data.
- [sources.csv](sources.csv) — source URLs, local filenames and SHA-256 hashes.
- [Reproduction guide](docs/REPRODUCE.md) — setup and execution order from source data.

## Reproducibility

The recorded environment was Python 3.13 on Windows, using CPU-only calculations. Install the pinned direct dependencies in a fresh environment. The original scripts are retained as a research snapshot, with intermediate files written to the working directory. Raw archives, downloaded articles, third-party parameter/rotamer libraries and bulky intermediate arrays are not redistributed.

A lightweight check of the committed result tables can be run without the large data downloads:

```bash
python check_results.py
```

For the computational rerun, consult the [reproduction guide](docs/REPRODUCE.md). The full pipeline was run previously; the published packaging has not been independently rerun from scratch.

## Data attribution

- Tsuboyama, K. et al. *Mega-scale experimental analysis of protein folding stability in biology and design*. Nature 620, 434–444 (2023). [Article](https://doi.org/10.1038/s41586-023-06328-6) · [Data release](https://zenodo.org/records/7992926).
- [Frustratometer 0.3.2](https://pypi.org/project/frustratometer/0.3.2/) supplies the parameter array and verification routines; obtain it separately from its original distribution.

The original dataset is released under CC BY 4.0 according to its source manifest. Numerical outputs are derived from that dataset; acknowledge the source authors and consult their data-use registration request. The repository's MIT license applies to original code and documentation, not separately licensed third-party inputs.

## Scope and future work

The useful outcome is a documented boundary of a simple structural energy model and a candidate assay-level ordinal test. A future study would require a pre-specified independent equilibrium dataset, complete swap cycles across unrelated domains, and a calibrated uncertainty model. No new mechanism, general predictor, or claim of priority is asserted.
