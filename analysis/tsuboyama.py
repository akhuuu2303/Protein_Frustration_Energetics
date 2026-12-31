"""Shared access to the Tsuboyama et al. (2023) release and to per-pair 20 x 20 grids."""

import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

RELEASE = Path.home() / "Downloads" / "Processed_K50_dG_datasets.zip"
AMINO_ACIDS = "ARNDCQEGHILKMFPSTWYV"
PROTEASE_COLUMNS = ["deltaG_t", "deltaG_c", "deltaG_t_95CI", "deltaG_c_95CI"]


def read_release(part, columns, **options):
    """Read selected columns of the release table whose file name contains `part`."""
    z = zipfile.ZipFile(RELEASE)  # left open: chunked readers outlive this call
    name = next(n for n in z.namelist() if part in n and not n.startswith("__"))
    return pd.read_csv(z.open(name), usecols=columns, **options)


def add_letters(cells):
    """Label mutant identities as u, v and drop every record of a repeated combination."""
    cells = cells.copy()
    cells["u"] = cells.mut_type.str.split(":").str[0].str[-1]
    cells["v"] = cells.mut_type.str[-1]
    return cells[~cells.duplicated(["pair_name", "u", "v"], keep=False)]


def read_pairs(pairs, columns):
    """Read double-mutant cells for the given pair labels from the release."""
    cells = read_release(
        "Dataset2_Dataset3_", ["pair_name", "mut_type", *columns], low_memory=False
    )
    return add_letters(cells[cells.pair_name.isin(pairs)])


def by_pair(cells):
    """Split a cell table, or a saved CSV of one, into a dictionary keyed by pair label."""
    if isinstance(cells, str):
        cells = pd.read_csv(cells)
    return dict(list(cells.groupby("pair_name")))


def to_grid(cells, columns=PROTEASE_COLUMNS):
    """Arrange columns as (column, residue i, residue j) arrays with NaN for missing cells."""
    M = np.full((len(columns), 20, 20), np.nan)
    M[:, cells.u.map(AMINO_ACIDS.index), cells.v.map(AMINO_ACIDS.index)] = cells[columns].values.T
    return M
