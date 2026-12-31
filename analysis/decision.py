"""Filter candidate cycles on K50 and test for protease-specific bias."""

import numpy as np
import pandas as pd

from links2 import B, grids
from order2 import calc, masks
from tsuboyama import by_pair, to_grid

ds = by_pair("assay.csv.gz")
K50_COLUMNS = [
    "log10_K50_t",
    "log10_K50_c",
    "log10_K50_t_95CI",
    "log10_K50_c_95CI",
    "log10_K50unfolded_t",
    "log10_K50unfolded_c",
]
rows = []
examples = []
for k, meta, M, i, j in grids():
    O = to_grid(ds[meta["pair"]], K50_COLUMNS)
    T, v, w = calc(M, "all")
    x = T.T
    y = np.roll(x, -1, axis=0)

    def margins(U):
        D = U[:2, x, y] - U[:2, y, x]
        se = np.hypot(U[2:4, x, y], U[2:4, y, x]) / 3.92
        assert np.isfinite(D).all() and (se > 0).all()
        Z = D / se
        return np.maximum(Z.min(1), -Z.max(1)), Z

    dg, Z = margins(M)
    raw, R = margins(O)
    ok = abs(w) >= 1.96
    assert np.array_equal(ok, np.maximum(Z.min((0, 1)), -Z.max((0, 1))) >= 1.96)
    same = (R * np.sign(w)).min((0, 1))
    u = abs(O[4:, x, y] - O[4:, y, x]).max((0, 1))
    strict = masks(M, "strict")[x, y].all(0) & (masks(M, "strict").sum() >= 150)
    groups = np.isin(T, [B.index(a) for a in "KR"]).any(1) + 2 * np.isin(
        T, [B.index(a) for a in "FWY"]
    ).any(1)
    for index in np.flatnonzero(ok):
        abc = "".join(B[l] for l in T[index])
        abc = abc if w[index] > 0 else abc[0] + abc[2] + abc[1]
        examples.append(
            dict(
                meta,
                abc=abc,
                group=groups[index],
                strict=strict[index],
                minZ=abs(w[index]),
                minRaw=same[index],
                maxU=u[index],
            )
        )
    for l in [-1, 0, 1, 2, 3]:
        f = (groups == l) if l >= 0 else np.ones(len(T), bool)
        if not f.any():
            continue
        z = dict(
            meta,
            group=l,
            n=f.sum(),
            strong=sum(f & ok),
            sign=sum(f & ok & (same > 0)),
            retained=sum(f & ok & (same >= 1.96)),
            stable=sum(f & ok & (same >= 1.96) & strict & (u < 0.05)),
        )
        for tag, A in [("dg", dg), ("raw", raw)]:
            for name, cut in [("sign", 0.0), ("high", 1.96)]:
                z[tag + name] = 1000 * ((A[0, f] > cut).mean() - (A[1, f] > cut).mean())
        rows.append(z)
d = pd.DataFrame(rows)
e = pd.DataFrame(examples)
e.to_csv("cycle_stress.csv", index=False)
d.to_csv("audit_pairs.csv", index=False)
print(d.groupby("group")[["n", "strong", "sign", "retained", "stable"]].sum())
print(e[e.abc.isin(["HMW", "DTW"]) & e.domain.isin(["3I35.pdb", "4G3O.pdb"])].to_string())
for name, m in [
    ("raw", e.minRaw >= 1.96),
    ("strict", e.strict & (e.minRaw >= 1.96)),
    ("lowU", e.strict & (e.minRaw >= 1.96) & (e.maxU < 0.05)),
    ("neither", e.strict & (e.minRaw >= 1.96) & (e.group == 0) & (e.maxU < 0.05)),
]:
    print(name, m.sum(), e[m].pair.nunique(), e[m].domain.nunique(), e[m].cluster.nunique())
print(e.nlargest(1, "minZ").T)
cols = ["dgsign", "dghigh", "rawsign", "rawhigh"]
t = d[d.group == 1].set_index("pair")
s = d[d.group == 2].set_index("pair")
h = t[cols] - s[cols]
h = h.dropna().join(t[["domain", "cluster"]])
print("paired", len(h))
a = h.groupby(["cluster", "domain"])[cols].mean()
v = a.groupby(level=0).sum().values
n = a.groupby(level=0).size().values
r = np.random.default_rng(30122026).multinomial(len(n), np.ones(len(n)) / len(n), 5000)
print(a.mean(), np.percentile(r @ v / (r @ n)[:, None], [2.5, 97.5], axis=0))
print(d.groupby(["group", "domain"])[cols].mean().groupby(level=0).mean())
