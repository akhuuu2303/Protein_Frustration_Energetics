<h2 align="center">Can a native protein's local energetic frustration explain non-additive stability changes in double mutants, beyond simple chemistry and proximity?</h2>

Proteins are held together by contacts between residues that are far apart in the sequence but close in the folded structure. If a contact is strained, or frustrated, then mutating one of its two residues should change what the other one is worth — and that is exactly what non-additivity between two mutations looks like. So the question above has an obvious way in: score the frustration of a native contact from structure alone, and see whether it predicts the measured interaction between mutations at those two sites.

This repository follows that idea from start to finish. A fixed-geometry, AWSEM-derived contact potential is scored on AlphaFold models and compared against the mega-scale stability measurements of [Tsuboyama et al. (2023)](https://doi.org/10.1038/s41586-023-06328-6), one double-mutant grid at a time, with controls added at each stage for the ways a simple model and a clever assay can each mislead you.

**The short answer is no.** The contact model tracked experimental coupling no better than the charge product on its own. But the data turned up something the model cannot express at all: swapping two residues between their two sites changes measured stability, consistently, in both protease readouts. That asymmetry is real in the assay, it resisted every attempt to explain it away as a fitting artefact, and it could not be tied to structure. Since no surviving example had an independent repeat, the study ends with a bounded negative result and one candidate method rather than a mechanism.

![Graphical abstract of the research workflow and decision audit](figures/graphical_abstract.png)

<sub>**a**, The V28–V63 contact in the 1CSQ AlphaFold model. **b**, Its predicted and experimental coupling for all 400 residue pairs, grouped by chemistry. Black outlines mark the native pair; each grid is scaled to its own maximum. This grid agrees better than average. **c**, Mean within-domain correlation across the benchmark, with 95% cluster intervals. **d**, Example swap cycle, 2JTV sites 42 and 50. **e**, Swap cycles left after each cumulative filter. No surviving cycle had complete repeat coverage, this can be attributed to missing validation, not failed replication.</sub>

## 1. Scoring a native contact

Every site pair in the study is a contact in the deposited AlphaFold model: two residues close enough to interact, each confidently placed, and far enough apart in sequence that they are not simply neighbors. The potential gives each pair a native preference Z, which asks a narrow question — are the native amino acids favorable at these two positions, compared with the alternatives that could sit there?

**2KGT, nine scored contacts.** Numbered contacts match the bars. Z is a model score, not a measured free energy.

![Native preference scores mapped on the 2KGT structure](figures/structural_contact_map.png)

**Scores vary widely within a single small domain**, which is what makes the comparison worth doing: if the model is picking up something real, these differences should show up in the measurements.

## 2. Comparing the model with experiment

Each contact has a measured 20 × 20 grid behind it: every combination of amino acids at the two sites, with the additive expectation subtracted, leaving only the interaction between them. The model produces a grid of the same shape, so the two can be laid side by side and compared cell by cell.

Across 282 grids in 112 domains, the mean within-domain correlation was 0.165 (95% cluster interval 0.143–0.183). On its own that looks like a weak but genuine signal. Decomposing the score is what settles it: the charge product alone reaches 0.164. Everything structural in the potential — the direct term, the protein-mediated and water-mediated terms — adds nothing measurable on top of knowing which residues attract and which repel.

**1CSQ, V28 and V63.** The black outline marks the native pair. This grid agrees better (r = 0.43) than the benchmark average, and the two color scales are independent.

![V28 and V63 structural contact with predicted and experimental coupling matrices](figures/structural_mutation_landscape.png)

**As a predictor of coupling, the model is a charge calculator with extra steps.** The example above is one of the good cases, and it is shown precisely because it flatters the model; the average is far weaker.

## 3. Residue order carries information the model cannot

A fixed contact matrix is symmetric by construction. Putting leucine at site *i* and valine at site *j* has to score the same as the reverse, because the potential only sees an unordered pair. The measurements disagree.

In 221 grids the native arrangement beat the swapped one by 0.522 kcal/mol (0.421–0.651). More tellingly, the two proteases agreed closely about the antisymmetric part of the residual — the part that flips sign when you swap the residues — with a cross-protease correlation of 0.652 (0.616–0.680) across 273 balanced grids. Two independent readouts seeing the same asymmetry is hard to dismiss as noise. Letting the model bend, by allowing a monotonic nonlinearity and symmetric chemistry terms, lowered held-out error from 0.332 to 0.305 kcal/mol and left the shared asymmetry essentially untouched.

**Native orientation, and the effect of a third site.** Left: the native residual against the swapped residual, with native higher in 186 of 221 grids. Right: for domains where a third position was also mutated to alanine, how much of the native advantage that removes — mostly positive, so part of the effect depends on the surrounding context rather than the pair alone.

![Native orientation and third-site alanine results](figures/placement.png)

**Something in the data depends on which residue sits where, and no symmetric contact model can represent it.** This became the most interesting thread in the project, and the rest of the work is an attempt to pin it down.

## 4. Turning asymmetry into a testable ordering

If residue order matters, then three amino acids can be ranked against each other by their pairwise swaps. Ranked orderings can come out consistent, or they can close into a cycle — A beats B, B beats C, and C beats A — which no single underlying scale can produce. Cycles are a sharp, ordinal signature, and they do not depend on the stability calibration being right.

Screening all 215,875 complete triangles produced 654 that passed a six-contrast margin in both proteases.

**2JTV, R42 and T50.** Swapping the residues at the two sites changes inferred stability in a consistent N–G–M cycle, which survived the assay-level filters. The structure is the native construct; mutants were not modelled.

![R42 and T50 structural context with measured swap differences](figures/structural_swap_cycle.png)

**Cycles exist, and the strongest are far above the noise floor** — but a screen over 215,875 triangles with no multiplicity control is a source of candidates, not discoveries.

## 5. Can structure predict where cycles appear?

This is the test that mattered. If the cycles reflect folding physics, then something about a contact's structural surroundings should predict which contacts produce them. Ten features were tested — shared neighbors, packing imbalance, exposure, side-chain reach, mobility and others — against an assay-adjusted reference, in cluster-held-out regression so that no domain could be used to predict itself.

Held-out error rose from 4.948 to 5.107 cycles per 1,000 triangles. Adding the structural block made the prediction worse, and it did so in all 50 alternative cluster splits.

**No structural gain, and a fragile secondary signal.** Left: the change in held-out error across 50 cluster splits, negative everywhere, so the features never helped. Right: the secondary swap-amplitude gain, which falls from 6.0% to roughly zero once K, R, F, W and Y are excluded — the residues the two proteases cleave beside.

![Structural prediction results](figures/phase2c.png)

**The structural explanation failed, and the one apparently positive result traces back to the proteases rather than the protein.** When a signal lives entirely in the residues your enzyme recognises, the simplest reading is that you are measuring the enzyme.

## 6. What survived, and why the study stops

The last check went back below the stability conversion, to the fitted protease K50 values, and reapplied the test there. Of the 654 cycles, 570 kept their direction and 433 kept their margins — so the ordering is not an artefact of converting K50 into ΔG. Nested conservative filters then cut 433 to 272, to 135, and finally to 50 once the protease-recognition residues were excluded. The strong 2JTV example is still among them.

Then the obvious question: do any of these reproduce? Only one of the 50 had a second measurement series for the same site pair anywhere in the dataset, and that repeat was missing the comparisons needed to check it. **None of the 50 could be tested a second time — which is missing validation, not 50 failed replications.**

**So the project stops here, with the honest version of what it found.** The ordinal swap test may be a modest methodological contribution; targeted searches did not turn up an exact precedent for this particular two-position test. On its own it cannot establish a folding mechanism. Revisiting it would need a pre-specified independent equilibrium dataset with complete cycles across unrelated domains, and a calibrated uncertainty model. The [decision audit](docs/closeout.md) records that reasoning in full, including the protease-bias analysis that could not rule out a shared artefact.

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

Grids, cells and triangles overlap, so they are not independent replicates, and the two proteases are complementary readouts of one assay rather than two experiments. No new folding mechanism is claimed.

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
