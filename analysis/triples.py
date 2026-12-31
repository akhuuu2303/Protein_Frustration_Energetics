"""Compare coupling matrices with and without a third-site alanine."""

import numpy as np
import pandas as pd

from model import B, corr, residual
from terms import ci

h = pd.read_csv("triple_raw.csv.gz")
t = pd.read_pickle("Triple.pkl").set_index("triple_mut_name")
s = pd.read_pickle("Single.pkl").set_index("name")
h = h[~h.duplicated("name", False)].copy()


def parse(n):
    tag, x = n.split("_3x_|")
    p = x.split("|")
    assert len(p) == 2 or (len(p) == 3 and p[0][-1] == "A")
    return (
        tag,
        int(p[-2][1:-1]),
        int(p[-1][1:-1]),
        p[-2][0] + p[-1][0],
        p[-2][-1],
        p[-1][-1],
        len(p) == 3,
        (p[0][:-1] if len(p) == 3 else ""),
    )


h[["network", "i", "j", "aa", "u", "v", "ala", "third"]] = [parse(n) for n in h.name]
h.ala = h.ala.astype(bool)
h.i = h.i.astype(int)
h.j = h.j.astype(int)
idx = ["network", "i", "j", "aa", "u", "v"]
d = h[~h.ala].merge(h[h.ala], on=idx, suffixes=["_w", "_a"], validate="one_to_one")
out = []
for (net, i, j, aa), df in d.groupby(idx[:4]):
    m = t.loc[net]
    b = s.loc[m.pdb_name]
    pos = {m["pos" + k]: m["aa" + k] for k in "123"}
    assert aa == pos[i] + pos[j] and i < j
    k = next(iter(set(pos) - {i, j}))
    assert (df.third_a == pos[k] + str(k)).all()
    assert all(b.aa_seq[l - 1] == v for l, v in pos.items())
    if b.DMS_group not in ["G0", "G1"]:
        continue
    cols = ["deltaG_" + c + "_" + a for c in "tc" for a in "wa"]
    widths = [c.replace("_t_", "_t_95CI_").replace("_c_", "_c_95CI_") for c in cols]
    mask = ((df[cols] > -1) & (df[cols] < 5)).all(axis=1)
    for label, filt in [
        ("all", mask),
        ("narrow", mask & (df[widths] < 0.5).all(axis=1)),
        ("noA", mask & (df.u != "A") & (df.v != "A")),
    ]:
        g = df[filt]
        if len(g) < 150:
            continue
        u = g.u.map(B.index).values
        v = g.v.map(B.index).values
        X, Y = np.array([residual(g[c].values, u, v) for c in cols]).reshape(2, 2, -1)
        U, V = X[0] - X[1], Y[0] - Y[1]
        native = np.where((u == B.index(aa[0])) & (v == B.index(aa[1])))[0]
        rec = dict(
            network=net,
            domain=m.pdb_name,
            cluster=b.WT_cluster,
            aa=aa,
            i=i,
            j=j,
            third=pos[k] + str(k),
            mode=label,
            n=len(g),
            r=corr(U, V),
            r_wt=corr(X[0], Y[0]),
            r_ala=corr(X[1], Y[1]),
            cross=np.mean(U * V),
            wt_cross=np.mean(X[0] * Y[0]),
            ala_cross=np.mean(X[1] * Y[1]),
        )
        if len(native):
            l = native[0]
            rec.update(
                wt=(X[0, l] + Y[0, l]) / 2,
                ala=(X[1, l] + Y[1, l]) / 2,
                shift_t=U[l],
                shift_c=V[l],
                shift=(U[l] + V[l]) / 2,
            )
        out.append(rec)
r = pd.DataFrame(out)
r.to_csv("triple_pairs.csv", index=False)
stats = []
for name, z in r.groupby("mode"):
    print(
        name,
        len(z),
        z.domain.nunique(),
        z.cluster.nunique(),
        z.network.nunique(),
        z.n.sum(),
        (z.r > 0).sum(),
        z["shift"].count(),
    )
    print(z[z.domain == "2LGW.pdb"][["aa", "third", "n", "wt", "ala", "shift_t", "shift_c"]])
    tab = ci(z, ["r", "cross", "r_wt", "r_ala", "wt_cross", "ala_cross", "shift"])
    tab["mode"] = name
    stats.append(tab)
    print(tab.round(4))
pd.concat(stats).to_csv("triples.csv")
