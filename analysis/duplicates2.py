"""Compare swap cycles between repeated series and collect empirical errors."""

import numpy as np
import pandas as pd

from links2 import B
from order2 import calc, masks
from tsuboyama import PROTEASE_COLUMNS, by_pair, read_pairs

m = pd.read_csv("mapping.csv")
z = m[m.duplicated(["domain", "i", "j"], False)]
ds = by_pair(read_pairs(z.pair, [*PROTEASE_COLUMNS, "aa_seq"]))
out = []
shared = []
errors = []
for (dom, l, k), a in z.groupby(["domain", "i", "j"]):
    p, q = a.pair
    g = ds[p].merge(ds[q], on=["u", "v"], validate="one_to_one")
    assert (g.aa_seq_x == g.aa_seq_y).all()
    u, v = g.u.map(B.index), g.v.map(B.index)
    M = np.full((2, 4, 20, 20), np.nan)
    for r, suf in enumerate(["x", "y"]):
        M[r][:, u, v] = g[[x + "_" + suf for x in PROTEASE_COLUMNS]].values.T
    mask = masks(M[0], "all") & masks(M[1], "all")
    M[:, :, ~mask] = np.nan
    if mask.sum() < 150:
        continue
    d = (M[0, :2] - M[1, :2])[:, mask].T / np.sqrt(2)
    errors.extend(np.c_[d - d.mean(0), np.full(len(d), int(a.cluster.iloc[0]))])
    T, _, x = calc(M[0], "all")
    _, _, y = calc(M[1], "all")
    agree = x * y > 0
    out.append(
        dict(
            domain=dom,
            p=p,
            q=q,
            cluster=a.cluster.iloc[0],
            n=len(x),
            both=agree.sum(),
            opposite=(x * y < 0).sum(),
            strong_p=(abs(x) >= 1.96).sum(),
            strong_q=(abs(y) >= 1.96).sum(),
            strong_both=(agree & (abs(x) >= 1.96) & (abs(y) >= 1.96)).sum(),
            one=(x != 0).sum(),
            two=(y != 0).sum(),
        )
    )
    for j in np.flatnonzero(agree):
        shared.append(dict(p=p, q=q, abc="".join(B[i] for i in T[j]), z1=x[j], z2=y[j]))
df = pd.DataFrame(out)
df.to_csv("duplicate_grids.csv", index=False)
pd.DataFrame(shared).to_csv("duplicate_matches.csv", index=False)
print(df.to_string(index=False))
print(df.sum(numeric_only=True))

np.save("errors.npy", np.array(errors))
