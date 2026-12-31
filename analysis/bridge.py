"""Test how a third-site alanine changes the native placement advantage."""

import numpy as np
import pandas as pd

from exchange import proj, summarize
from model import B, corr
from terms import ci
from triples import d, idx, s, t

out = []
for (net, i, j, aa), df in d.groupby(idx[:4]):
    m = t.loc[net]
    b = s.loc[m.pdb_name]
    if b.DMS_group not in ["G0", "G1"]:
        continue
    cols = ["deltaG_" + c + "_" + a for c in "tc" for a in "wa"]
    widths = [c.replace("_t_", "_t_95CI_").replace("_c_", "_c_95CI_") for c in cols]
    M = np.full((8, 20, 20), np.nan)
    M[:, df.u.map(B.index), df.v.map(B.index)] = df[cols + widths].values.T
    mask = ((M[:4] > -1) & (M[:4] < 5)).all(0)
    for label, filt in [
        ("all", mask),
        ("narrow", mask & (M[4:] < 0.5).all(0)),
        ("noA", mask.copy()),
    ]:
        if label == "noA":
            filt[0] = False
        u, v = np.where(filt & filt.T)
        if len(u) < 150:
            continue
        x, y, z, w = [proj(g, u, v) for g in M[:4]]
        U, V = x - y, z - w
        ss, aa2 = (U * V).mean(1)
        out.append(
            dict(
                network=net,
                domain=m.pdb_name,
                cluster=b.WT_cluster,
                aa=aa,
                i=i,
                j=j,
                third=df.third_a.iloc[0],
                mode=label,
                n=len(u),
                r_sym=corr(U[0], V[0]),
                r_anti=corr(U[1], V[1]),
                symmetric=ss,
                antisymmetric=aa2,
                total=ss + aa2,
                joint_anti=np.nan,
                wt_a=np.mean(x[1] * z[1]),
                ala_a=np.mean(y[1] * w[1]),
                across_a=(corr(x[1], w[1]) + corr(z[1], y[1])) / 2,
            )
        )
        a1, a2 = map(B.index, aa)
        ix = (u == a1) & (v == a2)
        if a1 != a2 and ix.sum():
            wt = (x[1] + z[1])[ix][0]
            ala = (y[1] + w[1])[ix][0]
            out[-1].update(
                native_gap=wt, ala_gap=ala, gap_shift=wt - ala, positive_gap_shift=float(wt > ala)
            )
r = pd.DataFrame(out)
r.to_csv("bridge_pairs.csv", index=False)
stats = []
for name, z in r.groupby("mode"):
    print(
        name,
        len(z),
        z.domain.nunique(),
        z.cluster.nunique(),
        z.network.nunique(),
        z.n.sum(),
        (z.r_anti > 0).sum(),
    )
    tab = pd.concat(
        [
            summarize(z),
            ci(z, ["wt_a", "ala_a", "across_a"]),
            ci(
                z.dropna(subset=["gap_shift"]),
                ["native_gap", "ala_gap", "gap_shift", "positive_gap_shift"],
            ),
        ]
    )
    tab["mode"] = name
    stats.append(tab)
    print(tab.round(4))
pd.concat(stats).to_csv("bridge.csv")
