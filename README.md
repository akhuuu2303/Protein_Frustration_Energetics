<h2 align="center">Can a native protein's local energetic frustration explain non-additive stability changes in double mutants, beyond simple chemistry and proximity?</h2>

This repository follows that question through to its answer. A fixed-geometry, AWSEM-derived contact potential is scored on AlphaFold models and compared with the mega-scale stability measurements of [Tsuboyama et al. (2023)](https://doi.org/10.1038/s41586-023-06328-6), one double-mutant grid at a time, with successive controls for model misspecification and assay artefacts.

**The short answer is no.** The contact model tracked experimental coupling no better than the charge product alone. Along the way the data showed something the model cannot express at all: swapping two residues between their sites changes measured stability, consistently and in both protease readouts. That asymmetry is real in the assay but could not be tied to structure, and no surviving example had an independent repeat, so the study closes with a bounded negative result and one candidate method rather than a mechanism.

![Graphical abstract of the research workflow and decision audit](figures/graphical_abstract.png)

<sub>**a**, The V28–V63 contact in the 1CSQ AlphaFold model. **b**, Its predicted and experimental coupling for all 400 residue pairs, grouped by chemistry. Black outlines mark the native pair; each grid is scaled to its own maximum. This grid agrees better than average. **c**, Mean within-domain correlation across the benchmark, with 95% cluster intervals. **d**, Example swap cycle, 2JTV sites 42 and 50. **e**, Swap cycles left after each cumulative filter. No surviving cycle had complete repeat coverage, so this is missing validation, not failed replication.</sub>

## 1. Scoring a native contact

Every eligible site pair is a contact in the deposited AlphaFold model: two residues close enough to interact, each confidently placed. The potential gives each pair a native preference Z, which asks whether the native amino acids are favorable at those positions compared with the alternatives.

**2KGT, nine scored contacts.** Numbered contacts match the bars. Z is a model score, not a measured free energy.

![Native preference scores mapped on the 2KGT structure](figures/structural_contact_map.png)

## 2. Comparing the model with experiment

Each contact has a measured 20 × 20 grid: every combination of amino acids at the two sites, with the additive expectation removed, leaving the coupling between them. The model produces a grid of the same shape, so the two can be compared cell by cell.

Across 282 grids in 112 domains the mean within-domain correlation was 0.165 (95% cluster interval 0.143–0.183). Decomposing the score showed why that is not encouraging: the charge product alone reaches 0.164. The structural terms added nothing measurable.

**1CSQ, V28 and V63.** The black outline marks the native pair. This grid agrees better (r = 0.43) than the benchmark average, and the two color scales are independent.

![V28 and V63 structural contact with predicted and experimental coupling matrices](figures/structural_mutation_landscape.png)

## 3. Residue order carries information the model cannot

A fixed contact matrix is symmetric: putting leucine at site *i* and valine at site *j* must score the same as the reverse. The measurements disagree. In 221 grids the native arrangement beat the swapped one by 0.522 kcal/mol (0.421–0.651), and the two proteases agreed closely on the antisymmetric part of the residual, with a cross-protease correlation of 0.652 (0.616–0.680) across 273 balanced grids. Allowing a monotonic nonlinearity and symmetric chemistry lowered held-out error from 0.332 to 0.305 kcal/mol but left the shared asymmetry almost untouched.

**Native orientation, and the effect of a third site.** Left: the native residual against the swapped residual, with native higher in 186 of 221 grids. Right: for domains where a third position was also mutated to alanine, how much of the native advantage that removes — mostly positive, so some of the effect depends on the surrounding context.

![Native orientation and third-site alanine results](figures/placement.png)

## 4. Turning asymmetry into a testable ordering

If residue order matters, three amino acids can be ranked by their pairwise swaps, and those rankings can form a cycle rather than a consistent order. Screening 215,875 complete triangles gave 654 that passed a six-contrast margin in both proteases.

**2JTV, R42 and T50.** Swapping the residues at the two sites changes inferred stability in a consistent N–G–M cycle, which survived the assay-level filters. The structure is the native construct; mutants were not modelled.

![R42 and T50 structural context with measured swap differences](figures/structural_swap_cycle.png)

## 5. Can structure predict where cycles appear?

If these cycles reflect folding physics, structural features around a contact should help predict which contacts produce them. Ten features were tested against an assay-adjusted reference in cluster-held-out regression. Held-out error rose from 4.948 to 5.107 cycles per 1,000 triangles, and the structural block failed in all 50 alternative cluster splits.

**No structural gain, and a fragile secondary signal.** Left: the change in held-out error across 50 cluster splits, negative everywhere, so the features never helped. Right: the secondary swap-amplitude gain, which falls from 6.0% to roughly zero once K, R, F, W and Y are excluded — the residues the proteases cleave beside.

![Structural prediction results](figures/phase2c.png)

## 6. What survived, and why the study stops

The surviving cycles were traced back to fitted protease K50 values, before conversion to stability, and put through nested conservative filters: 654 → 433 → 272 → 135 → 50. The strong 2JTV example remains. But only one of the 50 had a second measurement series for the same site pair at all, and that repeat was missing the comparisons needed to check it, so **none of the 50 could be tested a second time.** That is missing validation, not 50 failed replications.

The ordinal swap test may be a modest methodological contribution. On its own it cannot establish a folding mechanism, and revisiting it would need a pre-specified independent equilibrium dataset with complete cycles across unrelated domains. The [decision audit](docs/closeout.md) records that reasoning in full.

### Results at a glance

| Analysis | Result | Interpretation |
|---|---|---|
| Fixed-geometry pilot | Mean within-domain correlation 0.165 (0.143–0.183); 282 grids, 112 domains, 72 WT clusters, 110,205 cells | Weak agreement in shape; not a calibrated free-energy model. |
| Energy decomposition | Charge product alone: 0.164 | No compelling advantage for the full score. |
| Native placement | Advantage 0.522 kcal/mol (0.421–0.651); 221 grids | Native orientation is favored in this assay-derived contrast. |
| Exchange asymmetry | Cross-protease antisymmetric correlation 0.652 (0.616–0.680); 273 balanced grids | A symmetric fixed contact matrix misses orientation-dependent information. |
| Nonlinear control | Held-out cell RMSE 0.332 → 0.305 kcal/mol; antisymmetric correlation 0.637 | Lower error, but the shared asymmetry remains. |
| Ordinal cycle screen | 654 of 215,875 complete triangles pass six margins across both proteases | Exploratory candidates without multiplicity control; shared assay error remains plausible. |
| Structural determinants | Held-out cycle-rate RMSE 4.948 → 5.107 per 1,000 triangles | Ten structural features failed to help in all 50 alternate splits. |
| Final assay audit | 50 cycles survive nested filters; none has complete repeat-series coverage | Missing validation, not 50 failed replications. |

Grids, cells and triangles overlap, so they are not independent replicates, and the two proteases are complementary readouts of one assay. No new folding mechanism is claimed.

## Repository

| Path | Contents |
|---|---|
| [analysis/](analysis/) | Analysis scripts, in [run order](docs/reproduce.md) |
| [results/](results/) | Selected result tables |
| [docs/](docs/) | [Decision audit](docs/closeout.md), [methods](docs/methods/) and original [plans](docs/plans/) by stage |
| [figures/](figures/), [visualization/](visualization/) | Figures, plotted data and rendering scripts |
| [sources.csv](sources.csv) | Source URLs and SHA-256 hashes |

Structures throughout are the study's own AlphaFold models, chosen to illustrate rather than to test; [provenance and rendering](visualization/README.md) gives the details.

## Reproduce

Check the archived headline results with the standard library alone:

```bash
python check_results.py
```

The full pipeline needs Python 3.13 and about 1 GB of source data; follow the [reproduction guide](docs/reproduce.md). It ran on Windows, CPU only. The scripts were later reformatted and deduplicated, and that packaged version has not been rerun from scratch.

## Data and license

- Tsuboyama, K. et al. *Mega-scale experimental analysis of protein folding stability in biology and design*. Nature 620, 434–444 (2023). [Article](https://doi.org/10.1038/s41586-023-06328-6) · [Data, CC BY 4.0](https://zenodo.org/records/7992926). Please acknowledge the authors and see their data-use registration request.
- [Frustratometer 0.3.2](https://pypi.org/project/frustratometer/0.3.2/) supplies the AWSEM parameters and verification routines. It is not redistributed here.

Original code and documentation are under the [MIT license](LICENSE), which does not cover third-party inputs.
