"""Bootstrap the additive fit of every eligible grid with NUTS."""

import time
from pathlib import Path

import numpy as np
from numba import njit, prange

from model import B
from nuts import chain
from terms import grid, o


@njit(parallel=True)
def run(y, idx, ii, jj, seed):
    z = np.zeros((100, 2))
    for k in prange(100):
        np.random.seed(seed + k)
        w = np.zeros(400)
        for l in range(len(idx)):
            w[idx[np.random.randint(len(idx))]] += 1
        out, div = chain(y, w.reshape(20, 20), seed + 500 + k, 100, 50)
        z[k, 0] = y[ii, jj] - min(
            5.0, max(-1.0, np.median(out[:, ii]) + np.median(out[:, jj + 20]))
        )
        z[k, 1] = div
    return z


out = Path("resamples")
out.mkdir(exist_ok=True)
start = time.time()
for ix, t in enumerate(o.itertuples()):
    path = out / f"{ix:03}.npy"
    if path.exists():
        continue
    g, u, v, obs = grid(t)
    y = np.zeros((20, 20))
    y[u, v] = g.dG.values
    i, j = map(B.index, t.aa)
    assert abs(y[i, j] - t.wt_dG) < 1e-7
    z = run(y, u * 20 + v, i, j, 900000 + ix * 1000)
    assert np.isfinite(z).all()
    np.save(path, z)
    if ix % 5 == 0:
        print(ix, round(time.time() - start, 1), flush=True)
np.save("resamples.npy", np.stack([np.load(out / f"{i:03}.npy") for i in range(len(o))]))
