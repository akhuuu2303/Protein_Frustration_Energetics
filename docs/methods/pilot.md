> Historical methods notes. For this repository, use the [reproduction guide](../reproduce.md). The original archive descriptions refer to intermediates not shipped here.

# Reproducing the exploratory pilot
29 December 2026 • Python 3.13.14 on Windows • CPU only

The main report contains interpretation, selection rules and limitations. The multimegabyte raw archives remain in Downloads. Source names, URLs and local hashes are in sources.csv. Use Tsuboyama et al. Nature 620, 434–444 (2023), DOI 10.1038/s41586-023-06328-6 and the authors' [Zenodo release](https://zenodo.org/records/7992926), CC BY 4.0. Matrices and mapped tables in this package are derived, filtered and annotated. Please acknowledge the authors and see their data-use registration request. No registration was submitted. The [Frustratometer 0.3.2 wheel](https://pypi.org/project/frustratometer/0.3.2/) supplies the AWSEM_2015.json array and numerical verification routines. The third-party wheel is not redistributed.

## Rerun
Extract to its own directory. Put the six cited data and methods files plus the pinned wheel in the current user's Downloads with manifest filenames. The saved HTML may vary with browser and date. It and the supplementary PDF are used only for provenance. Use a fresh Python 3.13 environment with the listed direct requirements. Run from the extracted folder in PowerShell.

```powershell
python -m pip install -r requirements.txt
$env:OPENBLAS_NUM_THREADS='1'
python prepare.py
python audit.py
python check.py
python mapping.py
python refit.py
python model.py
python evaluate.py
python stats.py
python increment.py
python verify.py
python figures.py
```

Use freshly computed pickle intermediates only. The bundle contains no input pickle. Re-running replaces derived files locally. The report is a dated interpretation of this run. The commands regenerate estimates and plots. Compare outputs with the supplied CSVs. NUTS and the bootstrap are seeded, but last digits can vary by hardware. Diagnostic timing was about 30 s for the two Bayesian checks including compilation and 2,000 resamples, 4 s for contact scoring and pair metrics after loading. These timings exclude input preparation, grouped resampling, the optional combined model and plotting. No MD or GNN was used.

## Data dictionary
- Processed_K50_dG_datasets / Tsuboyama2023_Dataset2_Dataset3_20230416.csv supplies 776,298 rows. Use non-null pair_name with mut_type and WT_name. deltaG is inferred stability in kcal/mol, higher is more stable. deltaG_95CI is the reported width. dG_ML and ddG_ML are distinct fields and unused. Single_DMS_list supplies exact construct sequences and group. Double_DMS_list supplies wt_ep_dG. Triple_DMS_list identifies networks.
- dG_for_double_mutants_Fig4.csv has the literal label dboule_mut_name. aa1 and aa2 are zero-based indices. dG is clipped observed stability, recon_dG is fitted additive expectation, thermo_dynamics is observed minus expected. Pair labels in the mapping use construct coordinates starting at 1. i runs down rows and j across columns. WT residues are aa. res_i and res_j give chain and model numbering including any insertion suffix. distance is in Å. min_plddt is the smaller deposited site B value. stratum indicates a label prefix only. The first failed eligibility rule supplies reason. The model name is the archive member under AlphaFold_model_PDBs/.
- Pair_results.csv includes all 559 labels. Empty analysis fields mark exclusion. For eligible pairs Z is the positive-favourable model preference. Percentiles are fractions with half weight on ties. wt_coupling is in kcal/mol. native_R is the model's native additive residual in model units. matrix_r compares model residuals to published coupling. full_r compares total scores. The pilot flag identifies the 16 pilot examples. See extended.csv for diagnostics.
- matrices.npz contains 282 full model score arrays keyed by pair label in ARNDCQEGHILKMFPSTWYV order on both axes. Scores omit the constant environment energy. Aligned_cells.csv.gz includes cell letters u and v, experimental data and the matched model arrays. Direct_R in prose corresponds to direct_R in this table.
- background.csv.gz contains all eligible geometric contacts before confidence filters. Selected indicates experimental targeting, with identical sites collapsed. matched.csv records nearest controls with replacement within domain and unordered chemistry group (KR, DE, WYF, ILVMAC, GP, HSTNQ). Cost is (distance difference / 1.5)^2 + (packing difference / 2)^2 + log(separation ratio)^2. Packing is average AWSEM local density. Tight matches have cost ≤1.
- summary.csv uses arithmetic mean within-domain r or a pooled Spearman statistic indicated by ~. Intervals resample blocks with replacement. Main and pilot intervals use 3,000 replicates, secondary filters 1,000 and matches 5,000. noanchors excludes all 16 pilot labels. WT_cluster is a shared cluster ID, not a verified independent evolutionary family. Cross-validation errors in cv.csv are pair-weighted. Gain is baseline minus augmented squared error. Empirical and combined model intervals condition on fitted predictions.
- replication.csv and fit0/1.npz record independent Bayesian checks of 2KCM then 1QKX. chains contains transformed coordinates with 40 effects followed by 2.5 times log sigma, boot contains 40 per-resample median effects plus divergence count. expected is the point estimate. The independent NUTS implementation adds an exact Gaussian draw along the unidentifiable offset direction. Verify.py in the command list is lowercase on disk. It checks pinned source routines with supplied fields without installing ProDy.
- Output labels hnet and dmutv5 describe the data source. The original manual polar and confind strata cannot be assigned with certainty from those labels. Model and CV details are in model.py, stats.py and increment.py. The additional empirical predictor is an unweighted symmetrized average of other clusters' residual cells, projected onto the test mask. The post-hoc combination calibrates the template and model using training matrices only, removing the training pair itself from its own template. Cluster bootstrap intervals for this comparison use 5,000 draws with fixed predictions.
