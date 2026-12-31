# Structural figure provenance

The three structures were selected for illustration, not as an independent test set. 2KGT has the largest number of eligible grids in this analysis. 1CSQ illustrates comparatively strong model–experiment agreement; 2JTV contains the strongest screened swap cycle. The names refer to the source construct labels, and the coordinates are the AlphaFold models distributed with Tsuboyama et al. (2023), not experimentally solved structures retrieved by PDB ID.

All plotted values are extracted without refitting from completed study outputs. The small CSV files record the exact displayed scores, matrix cells, cycle contrasts and assay audit. The model and experimental panels use distinct units and ranges. The marker coordinates are native Cβ (Cα for glycine); colored connections are a contact-score overlay, not bonds or a continuous energetic field. Arrow direction in the graphical abstract encodes the selected swap inequalities.

## Regenerate

1. Obtain the original AlphaFold_model_PDBs.zip from [the dataset release](https://zenodo.org/records/7992926) and place it in Downloads. The archive hash is recorded in [sources.csv](../sources.csv).
2. In a Python environment that imports PyMOL 2.x (pymol2), run `python visualization/render_structures.py` from the repository root.
3. With the regular analysis dependencies installed, run `python visualization/compose_figures.py` to create the four PNG figures. The intermediate PyMOL raster renders are generated locally in visualization/_renders.

Protein models and experimental data: Tsuboyama et al., Nature 620, 434–444 (2023), DOI [10.1038/s41586-023-06328-6](https://doi.org/10.1038/s41586-023-06328-6). PyMOL is a separate dependency. Raw models are not redistributed here.
