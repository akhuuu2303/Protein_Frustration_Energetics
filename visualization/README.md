# Structural figure provenance

The three structures were selected for illustration, not as an independent test set. 2KGT has the largest number of eligible grids in this analysis. 1CSQ illustrates comparatively strong model–experiment agreement; 2JTV contains the strongest screened swap cycle. The names refer to the source construct labels, and the coordinates are the AlphaFold models distributed with Tsuboyama et al. (2023), not experimentally solved structures retrieved by PDB ID.

All plotted values come from completed study outputs without refitting. The CSV files in [data/](data/) hold the displayed scores, matrix cells, cycle contrasts and assay audit.

## Reading the figures

- **2KGT:** numbered dashed lines join native Cβ positions and match the bars. They mark scored contacts, not bonds or measured energies.
- **1CSQ:** the box marks the close-up. Grey sticks are residues within 4 Å of either side chain. In the grids, white lines separate chemical classes, the black outline is the native V/V cell, and each panel has its own units and color range.
- **2JTV:** the structure is the native construct; no mutant was modelled. Bars are ±1.96 approximate SE. Both proteases read out the same assay, so they are not independent confirmation.
- Camera angles are chosen by an automated search for unobstructed views. In the graphical abstract, arrows show the direction of the swap inequalities.

## Regenerate

1. Download AlphaFold_model_PDBs.zip from [the dataset release](https://zenodo.org/records/7992926). Its hash is in [sources.csv](../sources.csv).
2. Install PyMOL, for example with `pip install pymol-open-source-whl`, then run `python visualization/render_structures.py path/to/AlphaFold_model_PDBs.zip`. Without a path it looks in Downloads.
3. Run `python visualization/compose_figures.py` to write the four PNG figures. Intermediate renders stay in visualization/_renders.

Protein models and experimental data: Tsuboyama et al., Nature 620, 434–444 (2023), DOI [10.1038/s41586-023-06328-6](https://doi.org/10.1038/s41586-023-06328-6). PyMOL is a separate dependency. Raw models are not redistributed here.
