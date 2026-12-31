"""Recompute cycle counts independently and derive edge-disjoint counts."""

import numpy as np
import pandas as pd

from links2 import E, anti, grids
from order2 import masks, tri

W = pd.read_csv("witness.csv")
R = pd.read_csv("ordering.csv")
R = R[R["mode"] == "all"].set_index("pair")
P = np.load("heldout.npz")
out = []
for k, meta, M, i, j in grids():
    name = meta["pair"]
    z = R.loc[name]
    m = masks(M, "all")
    a, b, c = tri.T
    ix = m[a, b] & m[b, c] & m[c, a]
    a, b, c = tri[ix].T
    d = M[:2] - M[:2].transpose(0, 2, 1)
    u = np.hypot(M[2:], M[2:].transpose(0, 2, 1)) / 3.92
    D = np.stack([d[:, a, b], d[:, b, c], d[:, c, a]])
    SD = np.stack([u[:, a, b], u[:, b, c], u[:, c, a]])
    score = np.maximum((D / SD).min((0, 1)), (-D / SD).min((0, 1)))
    assert len(a) == z.triangles and sum(score > 0) == z.same and sum(score >= 1.96) == z.robust
    used = set()
    n = 0
    for l in np.argsort(-score):
        if score[l] < 1.96:
            break
        edges = {(a[l], b[l]), (b[l], c[l]), (a[l], c[l])}
        if edges & used:
            continue
        used.update(edges)
        n += 1
    rec = dict(meta, disjoint=n, hard=(score >= 5).sum())
    h = P["all_" + name]
    assert np.allclose(h[3:5], M[:2, i, j])
    X = np.c_[E[i], E[j]]
    raw = np.stack([anti(v, i, j, X) for v in h[3:5]])
    for l in range(3):
        Q = np.stack([anti(v, i, j, X) for v in h[5 + 2 * l : 7 + 2 * l]])
        rec["M" + str(l) + "_vs_other_raw"] = np.mean((raw - Q) * raw[::-1])
    out.append(rec)
g = pd.DataFrame(out)
g.to_csv("checks.csv", index=False)
print(g.disjoint.sum(), g.groupby("domain").mean(numeric_only=True).mean())
print(R.drop(R[R.cluster == 15].index).robust.sum())
print("min strongest", W.iloc[0].to_string())
