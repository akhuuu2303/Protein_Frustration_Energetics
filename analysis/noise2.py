"""Simulate swap cycles using errors resampled from repeated series."""

import numpy as np
import pandas as pd

from links2 import grids
from order2 import calc, count, masks

D = np.load("errors.npy")
print(len(D), D.std(0), np.corrcoef(D.T))
fits = np.load("fitted.npz")
rows = []
sim = {}
for k, meta, M, i, j in grids():
    F = fits[meta["pair"]]
    sd = M[2:] / 3.92
    pool = D[D[:, 2] != meta["cluster"], :2]
    rng = np.random.default_rng(80122026 + k)
    eps = pool[rng.integers(len(pool), size=(400, 20, 20))].transpose(0, 3, 1, 2)
    for mode in ["all", "strict"]:
        if masks(M, mode).sum() < 150:
            continue
        T, _, _ = calc(M, mode)
        lo, hi = (0.0, 4.0) if mode == "strict" else (-1.0, 5.0)
        for scenario, scale in [("series", 1.0), ("series_half", 0.5)]:
            v = count(F + eps * scale, sd, T, lo, hi)[0]
            assert v[:, 0].min() > 0
            rates = v[:, 3:5] / v[:, 0, None]
            rows.append(
                dict(
                    meta,
                    mode=mode,
                    scenario=scenario,
                    sim_same=rates[:, 0].mean(),
                    sim_robust=rates[:, 1].mean(),
                    retained=v[:, 0].mean() / len(T),
                )
            )
            sim.setdefault(mode + "_" + scenario, []).append(rates)
pd.DataFrame(rows).to_csv("noise.csv", index=False)
np.savez_compressed("noise.npz", **sim)
