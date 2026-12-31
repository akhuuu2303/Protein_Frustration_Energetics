"""Swap-asymmetry amplitudes after excluding sets of amino-acid letters."""

import numpy as np
import pandas as pd

from links2 import grids
from test2c import B, a, arrays, cv, df

h = a[a.pair.isin(df[df["mode"] == "exclude"].pair)].copy()


def amplitudes(sets, single=False):
    """Return cross-protease products and cell counts, one row per grid and column per set.

    With single=True the result has a last axis: cross, trypsin squared, chymotrypsin squared.
    """
    keep = np.array([[l not in s for l in B] for s in sets], float)
    ys, counts, names = [], [], []
    for k, meta, M, i, j in grids():
        if meta["pair"] not in set(h.pair):
            continue
        names.append(meta["pair"])
        valid = np.zeros((20, 20))
        valid[i, j] = 1
        np.fill_diagonal(valid, 0)
        mask = valid[None] * keep[:, :, None] * keep[:, None, :]
        n = mask.sum((1, 2)) + keep @ np.diag(
            np.isfinite(np.where(((M[:2] > -1) & (M[:2] < 5)).all(0), 1.0, np.nan))
        )
        counts.append(n)
        L = -mask.copy()
        L[:, np.arange(20), np.arange(20)] = mask.sum(2)
        D = np.nan_to_num((M[:2] - M[:2].transpose(0, 2, 1)) / 2)
        z = mask[:, None] * D[None]
        rhs = z.sum(3).transpose(0, 2, 1)
        b = np.linalg.solve(L + 1e-8 * np.eye(20), rhs).transpose(0, 2, 1)
        R = z - mask[:, None] * (b[:, :, :, None] - b[:, :, None, :])
        cross = (R[:, 0] * R[:, 1]).sum((1, 2)) / n
        if single:
            cross = np.stack([cross, *((R**2).sum((2, 3)) / n[:, None]).T], axis=1)
        ys.append(cross)
    assert list(h.pair) == names
    return np.array(ys), np.array(counts)


def check_reference(Y, N):
    """Compare the KRFWY exclusion with the values computed independently by exchange.py."""
    ref = pd.read_csv("exchange_pairs.csv")
    ref = ref[ref["mode"] == "noncleavage"].set_index("pair").loc[h.pair]
    assert np.allclose(ref.antisymmetric, Y, atol=1e-8) and np.array_equal(ref.n, N)


def structural_gain(Y):
    """Held-out RMSE of the reference model and its reduction from structural features."""
    pred = cv(h, Y)[0]
    err = np.sqrt(np.average((pred - Y) ** 2, weights=arrays(h)[0], axis=1))
    return err[0], err[0] - err[1]
