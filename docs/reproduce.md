# Reproduction guide

The full pipeline has not been rerun from scratch in this packaging. Small numerical differences can arise from dependency versions and hardware.

## Setup

1. Work in a fresh copy of the repository with Python 3.13, then run `python -m pip install -r requirements.txt`.
2. Set `OPENBLAS_NUM_THREADS` and `OMP_NUM_THREADS` to 1.
3. Download every file in [sources.csv](../sources.csv) to your Downloads folder under the listed name. The article HTML and supplementary PDF are provenance only, and their hashes can vary with retrieval. The Frustratometer wheel is read directly, not installed.
4. For `repack.py`, obtain PyMOL's backbone-dependent rotamer library separately and set `L` to its path. The [follow-up notes](methods/followup.md) give its SHA-256.

## Run order

Run each script from inside `analysis/`, so intermediates stay separate from the published tables in `results/`. Only load pickle files that you produced locally.

| Stage | Scripts, in order |
|---|---|
| [Pilot](methods/pilot.md) | prepare, audit, check, mapping, refit, model, evaluate, stats, increment, verify, figures |
| [Follow-up](methods/followup.md) | terms, bootstrap_all, atoms, native, robust, repack, electro, splitdata, exchange, curve, hold, repeat, ceiling, placement, bridge, cycles, panels |
| [Phase 2A/2B](methods/phase2ab.md) | links2, order2, duplicates2, noise2, stats2, check2 |
| [Phase 2C](methods/phase2c.md) | features2c, test2c, audit2c, refit2c, alphabet2c, channels2c |
| [Final audit](closeout.md) | source_audit, decision, repeat_check |

Some scripts are imported rather than run: `tsuboyama` (data access), `nuts` (sampler), `subsets2c` (letter exclusions), `detect` (via `native`) and `triples` (via `bridge`).

The methods notes describe the original internal archives, so they mention supplied intermediates and packaging or report scripts that are not included here. They also list `metadata.py`, since removed because `prepare.py` writes the same files. `phase2c.png` is an archived output without a plotting script.

## Check the archived tables

`python check_results.py`, run from the repository root, verifies selected headline values and that the energy terms sum to the reported correlation. It does not rerun the science.
