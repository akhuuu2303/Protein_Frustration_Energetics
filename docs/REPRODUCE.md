# Reproduction guide

Run the archived scripts in the order below. Use a fresh copy of the repository and work inside `analysis/` so intermediates do not overwrite the published result tables. Install from the repository root with `python -m pip install -r requirements.txt`; use Python 3.13 and set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1. The historical computed result tables in `results/` are available for comparison. This repository does not ship the intermediate arrays, pickles or large raw files mentioned in the historical archive readmes.

## Inputs

Download the exact archives, wheel, article HTML and supplementary PDF named in [sources.csv](../sources.csv) into the current user's Downloads directory. The HTML and PDF are provenance only; their byte hashes can vary with retrieval. The analysis pins the data and wheel hashes where applicable. The wheel is opened directly, not installed. Only load intermediates produced locally by the pipeline.

## Execution order

Run each entry with Python from inside `analysis/`. See the linked historical methods notes for variable definitions and limitations; references to supplied intermediates and packaging in those notes describe the original internal archive, not this repository.

| Stage | Ordered scripts |
|---|---|
| [Pilot](pilot.md) | prepare.py, audit.py, check.py, mapping.py, refit.py, model.py, evaluate.py, stats.py, increment.py, verify.py, figures.py |
| [Follow-up](followup.md) | terms.py, bootstrap_all.py, atoms.py, native.py, robust.py, repack.py, electro.py, metadata.py, splitdata.py, exchange.py, curve.py, hold.py, repeat.py, ceiling.py, placement.py, bridge.py, cycles.py, panels.py |
| [Phase 2A/2B](phase2ab.md) | links2.py, order2.py, duplicates2.py, noise2.py, stats2.py, check2.py |
| [Phase 2C](phase2c.md) | features2c.py, test2c.py, audit2c.py, refit2c.py, alphabet2c.py, channels2c.py |
| [Final audit](Closeout.md) | source_audit.py, decision.py, repeat_check.py |

Before Phase 2A/2B, generate the fixed potential array from the pinned parameters, running the following in the analysis directory:

```bash
python -c "from model import G; import numpy as np; np.save('fixed.npy', G)"
```

The repacking branch requires a separately obtained PyMOL backbone-dependent rotamer library (see followup.md for the historical SHA-256). Set the location of L in repack.py to your local library. This is needed to recreate packing matrices used in exchange.py. The original scripts retain their historical filename assumptions. No third-party libraries or parameter files are bundled.

The repository does not include the original HTML report-generating scripts or private packaging routines. The selected PNGs are archived outputs. Numerical values may vary slightly with dependency versions and hardware. Full end-to-end reproduction of the newly packaged repository has not been tested.

## Result-table verification

Run `python check_results.py` from the repository root. The script verifies selected headline values and that the energy-term contributions reconstruct the reported correlation. This is a consistency check of archived results, not a rerun of the scientific computations.
