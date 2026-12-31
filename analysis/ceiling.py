"""Upper bound on correlation for any exchange-symmetric model."""

import numpy as np
import pandas as pd

from exchange import proj
from model import G, corr
from terms import ci, o, pot
from tsuboyama import PROTEASE_COLUMNS, by_pair, to_grid

ds = by_pair("protease.csv.gz")
out = []
for t in o.itertuples():
    M = to_grid(ds[t.pair], PROTEASE_COLUMNS[:2])
    m = ((M > -1) & (M < 5)).all(0)
    i, j = np.where(m & m.T)
    if len(i) < 150:
        continue
    x, y = proj(M.mean(0), i, j)
    w = pot(t.domain)[2][t.i - 1, t.j - 1]
    z, anti = proj(np.einsum("k,kij->ij", w, G), i, j)
    assert abs(anti).max() < 1e-9
    ceiling = np.linalg.norm(x) / np.linalg.norm(x + y)
    r = corr(z, x + y)
    rs = corr(z, x)
    assert abs(r - rs * ceiling) < 1e-9
    out.append(
        dict(
            pair=t.pair,
            domain=t.domain,
            cluster=t.cluster,
            ceiling=ceiling,
            all_r=r,
            sym_r=rs,
            delta=rs - r,
        )
    )
f = pd.DataFrame(out)
f.to_csv("ceiling_pairs.csv", index=False)
c = ci(f, ["ceiling", "all_r", "sym_r", "delta"])
print(c)
c.to_csv("ceiling.csv")
