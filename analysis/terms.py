"""Decompose the model-experiment correlation into its four energy terms."""

from functools import lru_cache

import numpy as np
import pandas as pd

from mapping import structure
from model import B, G, corr, potential, residual

o = pd.read_csv("extended.csv")
a = pd.read_csv("Aligned_cells.csv.gz")
groups = {k: v for k, v in a.groupby("pair_name")}
names = ["direct", "protein", "water", "electro"]


def grid(t):
    g = groups[t.pair]
    u, v = g.u.map(B.index).values, g.v.map(B.index).values
    return g, u, v, g.thermo_dynamics.values


@lru_cache(None)
def pot(dom):
    seq, ids, d, conf = structure(dom)
    return potential(seq, d)


def ci(df, keys, seed=30122026, N=5000):
    d = df.groupby(["cluster", "domain"])[keys].mean()
    s = d.groupby(level=0).sum().values
    n = d.groupby(level=0).count().values
    idx = np.random.default_rng(seed).integers(len(s), size=(N, len(s)))
    r = s[idx].sum(1) / n[idx].sum(1)
    return pd.DataFrame(
        dict(
            mean=d.mean(),
            lo=np.nanpercentile(r, 2.5, axis=0),
            hi=np.nanpercentile(r, 97.5, axis=0),
            domains=d.count(),
        )
    )


def components(t):
    g, u, v, y = grid(t)
    w = pot(t.domain)[2][t.i - 1, t.j - 1]
    bases = np.array([residual(k[u, v], u, v) for k in G])
    return w, bases, y


if __name__ == "__main__":
    rows = []
    for t in o.itertuples():
        w, bases, y = components(t)
        f = w @ bases
        assert abs(corr(y, f) - t.matrix_r) < 1e-8
        r = dict(full=t.matrix_r)
        for name, k, c in zip(names, bases, w):
            r[name + "_shape"] = corr(y, k)
            r[name + "_coef"] = c
            r[name + "_contrib"] = (
                c * (y - y.mean()) @ k / (np.linalg.norm(f) * np.linalg.norm(y - y.mean()))
            )
            r[name + "_loss"] = t.matrix_r - corr(y, f - c * k)
            r[name + "_share"] = np.linalg.norm(c * k) / np.linalg.norm(f)
        assert abs(sum(r[x + "_contrib"] for x in names) - t.matrix_r) < 1e-9
        assert abs(r["electro_shape"] - t.charge_r) < 1e-8
        rows.append(r)
    z = pd.concat(
        [o[["pair", "domain", "cluster", "distance", "packing", "sep"]], pd.DataFrame(rows)], axis=1
    )
    z.to_csv("term_pairs.csv", index=False)
    stats = []
    for label, df in [("all", z), ("inner", z[z.distance < 6.5]), ("outer", z[z.distance >= 6.5])]:
        c = ci(df, ["full"] + [x + "_" + k for k in ["shape", "contrib", "loss"] for x in names])
        c["group"] = label
        stats.append(c)
        print(label, len(df), c.round(5).to_string())
    print((z[[n + "_share" for n in names]] > 0.01).sum())
    pd.concat(stats).to_csv("terms.csv")
