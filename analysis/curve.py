"""Repeat the exchange analysis after removing quadratic and cubic nonlinearity."""

import numpy as np
import pandas as pd

from exchange import proj, summarize
from model import B, corr, residual
from terms import o
from tsuboyama import PROTEASE_COLUMNS, by_pair, to_grid

ds = by_pair("protease.csv.gz")
out = []
pics = {}
for t in o.itertuples():
    M = to_grid(ds[t.pair], PROTEASE_COLUMNS[:2])
    m = ((M > -1) & (M < 5)).all(0)
    i, j = np.where(m & m.T)
    if len(i) < 150:
        continue
    vals = []
    for g in M:
        y = g[i, j]
        r = residual(y, i, j)
        f = y - r
        x = np.column_stack([residual((f - f.mean()) ** k, i, j) for k in [2, 3]])
        R = np.zeros((20, 20))
        R[i, j] = r - x @ np.linalg.lstsq(x, r, rcond=None)[0]
        vals.append([(R + R.T)[i, j] / 2, (R - R.T)[i, j] / 2])
    X, Y = np.array(vals)
    s, a = (X * Y).mean(1)
    out.append(
        dict(
            pair=t.pair,
            domain=t.domain,
            cluster=t.cluster,
            n=len(i),
            r_sym=corr(X[0], Y[0]),
            r_anti=corr(X[1], Y[1]),
            antisymmetric=a,
            symmetric=s,
            total=a + s,
            joint_anti=np.nan,
        )
    )
    if len(i) == 400:
        pics[t.pair] = np.array([proj(h, i, j)[1].reshape(20, 20) for h in M])
r = pd.DataFrame(out)
r.to_csv("curve_pairs.csv", index=False)
print(summarize(r))
summarize(r).to_csv("curve.csv")
e = pd.read_csv("exchange_pairs.csv")
e = e[(e["mode"] == "all") & (e.n == 400)].sort_values("r_anti")
p = e.iloc[len(e) // 2]
print(len(e), p.to_string())
np.savez("example.npz", p=p.pair, M=pics[p.pair], B=B)
