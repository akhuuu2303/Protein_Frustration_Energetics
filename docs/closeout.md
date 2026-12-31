# Protein energetic frustration | Decision audit · 30 December 2026

**Recommendation — archive the project.** The current data support an assay-level observation. A new physical mechanism remains unverified. No files from earlier phases should be discarded.

## What survived

Both proteases showed the same preference direction in 570 of the 654 screened cycles when using fitted log10 K50 before conversion to ΔG. Of those, 433 also passed the 1.96 standard-error margin in all six K50 comparisons. These are derived from the same experiment. Agreement shows that the stability conversion alone cannot account for all the observed ordering.

| Cumulative exploratory filters | Cycles | Grids | Domains | Clusters |
|---|---:|---:|---:|---:|
| Original Phase 2B screen | 654 | 139 | 86 | 56 |
| Retain all six directions and margins in K50 | 433 | 107 | 73 | 48 |
| Also require strict measurement quality | 272 | 72 | 53 | 39 |
| Also require small unfolded-reference differences | 135 | 40 | 33 | 27 |
| Also exclude K, R, F, W and Y from triples | 50 | 23 | 20 | 17 |

Strict uses both channels in (0,4) kcal/mol, widths below 0.5 and ≥150 balanced cells per grid. The exploratory low-correction screen requires every absolute swap difference in predicted log10 K50,U below 0.05. This is a heuristic filter. It does not bound all measurement errors. Of the 50, 18 exceeded five estimated standard errors on every comparison for both measures. The strong 2JTV N–G–M example remains. These counts come from a selected set, have overlapping comparisons and are not independent discoveries.

Only the C–V–S cycle in 3I35 at positions 27/39 had another series for the same pair in the 559-grid mapping. The repeat lacks usable C/V and S/C comparisons. **None of the 50 could be tested completely in a second series.** This is missing validation, not 50 failed replications.

## Protease-specific bias

For each grid, compare the trypsin minus chymotrypsin single-channel cycle rate in triples with K/R but no F/W/Y against the same difference in triples with F/W/Y but no K/R. A positive interaction would be consistent with an excess specific to the corresponding protease. Restrict to 269 grids with both groups, average within domains then across domains, resample whole WT clusters 5,000 times. Differences per 1,000 triples and 95% percentile intervals follow.

| Readout | Sign only | All three margins above 1.96 estimated SE |
|---|---:|---:|
| Inferred stability | −5.93 [−21.27, 5.63] | −0.86 [−4.37, 3.62] |
| Fitted log10 K50 | −6.35 [−20.97, 5.12] | −3.33 [−9.79, 1.97] |

No clear crossover. The design cannot exclude common sequence biases, folded-state cleavage, censoring or correlated error. Standard errors approximate interval width divided by 3.92 and combine orientations in quadrature. The noise simulations in Phase 2B used broader masks. Their excess estimates cannot be transferred to the 50 survivors.

## Why stop

The ten structural features failed to improve held-out cycle prediction in all 50 alternate splits. The secondary amplitude gain was fragile to refitting and chemistry exclusions. The mathematical idea of inconsistency in rankings and ordinal inference of epistasis have prior art. Double-mutant model limitations are also established. Targeted searches did not identify an exact precedent for this particular two-position swap test, which remains a potential methodological contribution. It cannot by itself establish a new folding mechanism. Revisit only if an independent equilibrium dataset permits prespecified complete cycles across multiple unrelated domains.

## Sources

- [Tsuboyama et al. · assay and limitations](https://pmc.ncbi.nlm.nih.gov/articles/PMC10412457/)
- [Dieckhaus et al. · double-mutant epistasis](https://pmc.ncbi.nlm.nih.gov/articles/PMC11659742/)
- [Rank orders and signed interactions](https://pmc.ncbi.nlm.nih.gov/articles/PMC7000213/)
- [Jiang et al. · statistical ranking and combinatorial Hodge theory](https://doi.org/10.1007/s10107-010-0419-x)

## Rerun

Use the prior Phase 2A/2B archive environment with the original processed release in Downloads. Extract this audit archive into a working copy of the Phase 2A/2B analysis, then run source_audit.py, decision.py and repeat_check.py in sequence. In cycle_stress.csv, group 0 is neither set, 1 is K/R only, 2 is F/W/Y only and 3 is both. In audit_pairs.csv group −1 includes all triples. The qualifying final subset is strict and minRaw ≥ 1.96 and maxU < 0.05 and group = 0.
