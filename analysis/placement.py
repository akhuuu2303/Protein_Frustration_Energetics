"""Compare native and swapped residue placement at each site pair."""

import numpy as np
import pandas as pd

from exchange import proj
from model import B
from terms import ci, o
from tsuboyama import PROTEASE_COLUMNS, by_pair, to_grid

ds = by_pair("protease.csv.gz")
out = []


def placement(t, g):
    a, b = map(B.index, t.aa)
    if a == b:
        return
    M = to_grid(g, PROTEASE_COLUMNS[:2])
    m = ((M > -1) & (M < 5)).all(0)
    i, j = np.where(m & m.T)
    if len(i) < 150 or not (m[a, b] and m[b, a]):
        return
    r = np.mean([proj(h, i, j) for h in M], axis=0)
    forward, reverse = r[:, (i == a) & (j == b)].sum(), r[:, (i == b) & (j == a)].sum()
    assert abs((forward - reverse) - 2 * r[1, (i == a) & (j == b)][0]) < 1e-6
    out.append(
        dict(
            pair=t.pair,
            domain=t.domain,
            cluster=t.cluster,
            stratum=t.stratum,
            aa=t.aa,
            i=t.i,
            j=t.j,
            forward=forward,
            reverse=reverse,
            gap=forward - reverse,
            positive=float(forward > reverse),
            percentile=np.mean(r[1, i != j] < (forward - reverse) / 2 - 1e-9),
        )
    )


for t in o.itertuples():
    placement(t, ds[t.pair])
r = pd.DataFrame(out)
r.to_csv("placement_pairs.csv", index=False)
stats = []
for name, g in [("all", r), *r.groupby("stratum")]:
    st = ci(g, ["forward", "reverse", "gap", "positive", "percentile"])
    st["group"] = name
    st["n"] = len(g)
    stats.append(st)
    print(name, len(g), g.cluster.nunique(), sum(g.positive), st)
pd.concat(stats).to_csv("placement.csv")
print(r[r.pair == "1Y0M.pdb_hnet0"].T)
