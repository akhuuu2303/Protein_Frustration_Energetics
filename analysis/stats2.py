"""Summarise Phase 2A/2B estimates with cluster bootstrap intervals."""

import numpy as np
import pandas as pd

r = pd.read_csv("ordering.csv")
p = pd.read_csv("links.csv")
w = pd.read_csv("witness.csv")
s = pd.concat([pd.read_csv(x + ".csv") for x in ["simulations", "noise"]])
a = np.load("sim.npz")
b = np.load("noise.npz")
out = []
diag = []


def boot(g, cols, tag):
    z = g.groupby(["cluster", "domain"])[cols].mean()
    v = z.groupby(level=0).sum().values
    n = z.groupby(level=0).size().values
    mult = np.random.default_rng(30122026).multinomial(len(n), np.ones(len(n)) / len(n), 5000)
    mat = (mult @ v) / (mult @ n)[:, None]
    for key, pt, (lo, hi) in zip(cols, z.mean(), np.percentile(mat, [2.5, 97.5], axis=0).T):
        out.append([tag, key, pt, lo, hi, len(g), len(z), len(n)])


for mode, g in p.groupby("mode"):
    boot(g, list(g.columns[5:]), mode)
for mode, g in r.groupby("mode"):
    g = g.copy()
    for col in ["trypsin", "chymo", "same", "robust"]:
        g[col + "_rate"] = g[col] / g.triangles
    g["any_robust"] = (g.robust > 0).astype(float)
    boot(g, ["trypsin_rate", "chymo_rate", "same_rate", "robust_rate", "any_robust"], mode)
    print(
        mode,
        len(g),
        g.domain.nunique(),
        g.cluster.nunique(),
        g[g.robust > 0].domain.nunique(),
        g[g.robust > 0].cluster.nunique(),
    )
    for name, z in s[s["mode"] == mode].groupby("scenario"):
        assert list(z.pair) == list(g.pair)
        q = g.merge(z[["pair", "sim_same", "sim_robust", "retained"]], on="pair")
        for k in ["same", "robust"]:
            q["excess_" + k] = q[k + "_rate"] - q["sim_" + k]
        boot(
            q,
            ["sim_same", "sim_robust", "excess_same", "excess_robust", "retained"],
            mode + "_" + name,
        )
        key = mode + "_" + name
        sims = (a if key in a else b)[key]
        weights = 1 / g.groupby("domain").pair.transform("size").values
        m = np.average(sims, axis=0, weights=weights)
        for j, col in enumerate(["same", "robust"]):
            diag.append([mode, name, col, *np.percentile(m[:, j], [2.5, 50, 97.5])])
df = pd.DataFrame(out, columns="sample metric estimate lo hi grids domains clusters".split())
df.to_csv("summary2.csv", index=False)
pd.DataFrame(diag, columns="mode scenario metric low median high".split()).to_csv(
    "simulation_ranges.csv", index=False
)
print(df[(df["sample"] == "all") | df.metric.eq("excess_robust")].round(6).to_string(index=False))
w["weakest"] = w[["t1", "t2", "t3", "c1", "c2", "c3"]].min(axis=1)
for th in [1.96, 3, 5, 10]:
    z = w[w.min_z >= th]
    print(
        th,
        len(z),
        z.pair.nunique(),
        z.domain.nunique(),
        z.cluster.nunique(),
        z.weakest.median(),
        (z.weakest > 0.3).sum(),
    )
print(w[w.min_z >= 1.96].groupby("cluster").size().nlargest(4))
