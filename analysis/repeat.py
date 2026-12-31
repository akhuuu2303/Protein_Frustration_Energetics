"""Compare exchange components between repeated series of the same site pair."""

import numpy as np
import pandas as pd

from exchange import proj, summarize
from model import B, corr
from tsuboyama import by_pair, read_pairs

m = pd.read_csv("mapping.csv")
z = m[m.duplicated(["domain", "i", "j"], False)]
ds = by_pair(read_pairs(z.pair, ["deltaG", "deltaG_t", "deltaG_c", "aa_seq"]))
out = []
for (dom, l, k), a in z.groupby(["domain", "i", "j"]):
    assert len(a) == 2
    p, q = a.pair
    g = ds[p].merge(ds[q], on=["u", "v"], validate="one_to_one")
    assert (g.aa_seq_x == g.aa_seq_y).all()
    u, v = g.u.map(B.index), g.v.map(B.index)
    for label, cols in [
        ("combined", ["deltaG_x", "deltaG_y"]),
        ("both", ["deltaG_t_x", "deltaG_c_y", "deltaG_c_x", "deltaG_t_y"]),
    ]:
        M = np.full((len(cols), 20, 20), np.nan)
        M[:, u, v] = g[cols].values.T
        mask = ((M > -1) & (M < 5)).all(0)
        i, j = np.where(mask & mask.T)
        if len(i) < 150:
            continue
        E = [proj(d, i, j) for d in M]
        S, A = np.mean(
            [[corr(e, f) for e, f in zip(E[t], E[t + 1])] for t in range(0, len(cols), 2)], 0
        )
        sym, anti = np.mean([(E[t] * E[t + 1]).mean(1) for t in range(0, len(cols), 2)], axis=0)
        out.append(
            dict(
                antisymmetric=anti,
                symmetric=sym,
                total=anti + sym,
                joint_anti=np.nan,
                domain=dom,
                cluster=a.cluster.iloc[0],
                p=p,
                q=q,
                mode=label,
                n=len(i),
                r_sym=S,
                r_anti=A,
                same=np.mean(M[0, i, j] == M[1, i, j]),
            )
        )
r = pd.DataFrame(out)
r.to_csv("repeats.csv", index=False)
print(r[["domain", "mode", "n", "r_sym", "r_anti", "same"]].round(4))
for name, f in r.groupby("mode"):
    print(name, len(f), f.domain.nunique(), f.cluster.nunique(), summarize(f))
