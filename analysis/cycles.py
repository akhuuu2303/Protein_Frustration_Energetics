"""Close swap cycles through the native residues for each site pair."""

import pandas as pd

from model import B
from terms import ci, o
from tsuboyama import by_pair, to_grid

ds = by_pair("protease.csv.gz")
out = []
for t in o.itertuples():
    a, b = map(B.index, t.aa)
    if a == b:
        continue
    M = to_grid(ds[t.pair])
    m = ((M[:2] > -1) & (M[:2] < 5)).all(0)
    for label, mask in [("all", m), ("strict", ((M[:2] > 0) & (M[:2] < 4) & (M[2:] < 0.5)).all(0))]:
        ok = mask & mask.T
        if ok.sum() < 150 or not ok[a, b]:
            continue
        cs = [c for c in range(20) if c not in [a, b] and ok[a, c] and ok[b, c]]
        if len(cs) < 8:
            continue
        h = M[:2] - M[:2].transpose(0, 2, 1)
        C = h[:, a, b, None] + h[:, b, cs] + h[:, cs, a]
        u, v = C.mean(1)
        out.append(
            dict(
                pair=t.pair,
                domain=t.domain,
                cluster=t.cluster,
                mode=label,
                n=len(cs),
                trypsin=u,
                chymo=v,
                cycle=(u + v) / 2,
                positive=float(u + v > 0),
                both=float(u > 0 and v > 0),
            )
        )
r = pd.DataFrame(out)
r.to_csv("cycle_pairs.csv", index=False)
for name, f in r.groupby("mode"):
    print(
        name,
        len(f),
        f.domain.nunique(),
        f.cluster.nunique(),
        f.positive.sum(),
        f.both.sum(),
        ci(f, ["cycle", "positive", "both"]),
    )
z = pd.read_csv("bridge_pairs.csv")
z = z[(z["mode"] == "all") & z.gap_shift.notna()]
print(len(z), z.cluster.nunique(), z.network.nunique(), sum(z.gap_shift > 0))
print(z.groupby("domain").gap_shift.mean(), z.groupby("domain").gap_shift.mean().median())
print(
    z.groupby("cluster")
    .apply(lambda g: z[~z.cluster.isin(g.cluster)].groupby("domain").gap_shift.mean().mean())
    .describe()
)
