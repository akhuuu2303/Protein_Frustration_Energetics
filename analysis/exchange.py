"""Split coupling residuals into symmetric and antisymmetric parts across proteases."""

import numpy as np
import pandas as pd

from model import B, G, corr, residual
from terms import ci, o
from tsuboyama import by_pair, to_grid


def proj(d, i, j):
    y = residual(d[i, j], i, j)
    R = np.zeros((20, 20))
    R[i, j] = y
    return np.stack([(R + R.T)[i, j] / 2, (R - R.T)[i, j] / 2])


def measure(t, data, kind):
    M = to_grid(data)
    mask = ((M[:2] > -1) & (M[:2] < 5)).all(0)
    if kind == "clean":
        mask &= (M[2:] < 0.5).all(0)
    if kind == "strict":
        mask &= ((M[:2] > 0) & (M[:2] < 4) & (M[2:] < 0.5)).all(0)
    if kind == "noWT":
        mask[[B.index(x) for x in t.aa], :] = False
    if kind == "offdiag":
        np.fill_diagonal(mask, False)
    if kind == "noncleavage":
        mask[[B.index(x) for x in "KRFWY"], :] = False
    i, j = np.where(mask & mask.T)
    if len(i) < (80 if kind == "noncleavage" else 150):
        return None
    X, Y = [proj(d, i, j) for d in M[:2]]
    s, a = (X * Y).mean(1)
    y = X + Y
    assert abs((X.sum(0) * Y.sum(0)).mean() - s - a) < 1e-7
    check = max(np.max(abs(proj(g, i, j)[1])) for g in G)
    assert check < 1e-9
    r = dict(
        pair=t.pair,
        domain=t.domain,
        cluster=t.cluster,
        mode=kind,
        n=len(i),
        symmetric=s,
        antisymmetric=a,
        total=s + a,
        r_sym=corr(X[0], Y[0]),
        r_anti=corr(X[1], Y[1]),
        floor=check,
    )
    if t.pair in pack:
        for k, l in enumerate(["fixed", "joint"]):
            f = proj(pack[t.pair][0, k], i, j)
            r[l + "_anti"] = corr(f[1], y[1]) if np.std(f[1]) > 1e-8 else 0.0
    return r


def summarize(z):
    keys = ["r_sym", "r_anti", "symmetric", "antisymmetric", "total"]
    s = ci(z, keys)
    v = (
        z.groupby(["cluster", "domain"])[["antisymmetric", "total"]]
        .mean()
        .groupby(level=0)
        .sum()
        .values
    )
    sums = v[np.random.default_rng(30122026).integers(len(v), size=(5000, len(v)))].sum(1)
    s.loc["fraction"] = [
        v[:, 0].sum() / v[:, 1].sum(),
        *np.percentile(sums[:, 0] / sums[:, 1], [2.5, 97.5]),
        z.domain.nunique(),
    ]
    if z.joint_anti.notna().sum() >= 3:
        s = pd.concat([s, ci(z.dropna(subset=["joint_anti"]), ["fixed_anti", "joint_anti"])])
    return s


if __name__ == "__main__":
    pack = np.load("packing_matrices.npz")
    ds = by_pair("protease.csv.gz")
    rows = []
    stats = []
    for kind in ["all", "clean", "strict", "noWT", "offdiag", "noncleavage"]:
        z = pd.DataFrame([r for t in o.itertuples() if (r := measure(t, ds[t.pair], kind))])
        rows.append(z)
        print(kind, len(z), z.cluster.nunique(), z.n.sum(), (z.antisymmetric > 0).mean())
        st = summarize(z)
        st["mode"] = kind
        st["pairs"] = len(z)
        stats.append(st)
        print(st.round(5).to_string())
    pd.concat(rows).to_csv("exchange_pairs.csv", index=False)
    pd.concat(stats).to_csv("exchange.csv")
