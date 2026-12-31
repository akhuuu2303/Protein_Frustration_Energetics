"""Sensitivity checks for the Phase 2C structural tests."""

import numpy as np
import pandas as pd
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.linear_model import PoissonRegressor
from sklearn.metrics import mean_poisson_deviance
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

from links2 import E, anti, grids
from test2c import a, arrays, assay, cv, df, features, weights

ex = pd.read_csv("exchange_pairs.csv")
ex = ex[ex["mode"].isin(["all", "noWT", "strict", "noncleavage"])].copy()
ex["mode"] = ex["mode"].replace({"noWT": "noNative", "noncleavage": "exclude"})
d = df.merge(
    ex[["pair", "mode", "n", "antisymmetric", "symmetric", "total"]],
    on=["pair", "mode"],
    validate="one_to_one",
)
assert len(d) == len(df)
d["share"] = d.antisymmetric / d.total
print("min total", d.total.min(), d.share.describe())
g = d[d["mode"] == "all"].copy()
assert list(g.pair) == list(a.pair)
# verify swap components against the released cells, independent of earlier output tables
for (_, meta, M, i, j), t in zip(grids(), g.itertuples()):
    assert t.pair == meta["pair"] and len(i) == t.n
    X = np.c_[E[i], E[j]]
    H = np.stack([anti(k[i, j], i, j, X) for k in M[:2]])
    assert abs(np.mean(H[0] * H[1]) - t.antisymmetric) < 1e-9
rows = []


def compare(G, label, y, pred):
    w = arrays(G)[0]
    W = weights(G)
    e = (pred - y) ** 2
    r = np.sqrt(np.average(e, axis=1, weights=w))
    s = np.sqrt(W @ e.T)
    ci = np.percentile(s[:, 0] - s[:, 1], [2.5, 97.5])
    rows.append([label, len(G), *r, r[0] - r[1], *ci])


def run(G, name, col="antisymmetric", ref="adjusted"):
    y = G[col].values
    p, _ = cv(G, y, ref)
    compare(G, name, y, p)


for kind, F in d.groupby("mode"):
    run(F, kind)
for ref in ["design", "rich", "noTies"]:
    run(g, ref, ref=ref)
for col in ["symmetric", "share", "total"]:
    run(g, col, col)
run(g[g.cluster != 15], "omit15")
run(g[g.confidence >= 90], "confidence")
run(g[g.antisymmetric <= g.antisymmetric.quantile(0.99)], "trim")
for h in [0, 1]:
    run(g[g.hnet == h], "hnet" + str(h))
y = g.antisymmetric.values
w, X, F = arrays(g)
for target in ["rate", "antisymmetric"]:
    yy = g[target].values
    pp = np.zeros((3, 2, len(g)))
    for fold, (tr, te) in enumerate(GroupKFold(5).split(X, groups=g.cluster)):
        for l, H in enumerate([X, np.c_[X, F]]):
            sc = StandardScaler().fit(H[tr], sample_weight=w[tr])
            V = sc.transform(H)
            pp[0, l, te] = np.average(yy[tr], weights=w[tr])
            pp[1, l, te] = (
                ExtraTreesRegressor(
                    n_estimators=250, min_samples_leaf=8, random_state=30122026, n_jobs=2
                )
                .fit(V[tr], yy[tr], sample_weight=w[tr])
                .predict(V[te])
            )
            if target == "rate":
                pp[2, l, te] = (
                    PoissonRegressor(alpha=1.0, max_iter=500)
                    .fit(V[tr], yy[tr], sample_weight=w[tr] * g.coverage.values[tr])
                    .predict(V[te])
                )
    compare(g, target + "_constant", yy, pp[0])
    compare(g, target + "_trees", yy, pp[1])
    if target == "rate":
        compare(g, "rate_poisson", yy, pp[2])
        print("poisson deviance", [mean_poisson_deviance(yy, p, sample_weight=w) for p in pp[2]])
        pred = cv(g, yy)[0]
        print("negative predictions", (pred < 0).sum(1))
        compare(g, "rate_clipped", yy, np.maximum(pred, 0))
        compare(g, "rate_log", np.log1p(yy), cv(g, np.log1p(yy))[0])
        # audit the feature count effect with matched random nuisance variables
        rng = np.random.default_rng(8012)
        gains = []
        for k in range(300):
            dummy = g.copy()
            dummy[features] = F[rng.permutation(len(g))]
            r = np.sqrt(np.average((cv(dummy, yy)[0] - yy) ** 2, weights=w, axis=1))
            gains.append(r[0] - r[1])
        print("shuffled block", np.percentile(gains, [2.5, 50, 97.5]))
        np.save("placebo.npy", gains)
# Partial out symmetric strength as an after-measurement diagnostic only
gg = g.copy()
gg["sym_control"] = gg.symmetric
assay.append("sym_control")
run(gg, "condition_on_S")
assay.pop()
vals = []
for seed in range(1, 51):
    p = cv(g, y, seed=seed)[0]
    r = np.sqrt(np.average((p - y) ** 2, weights=w, axis=1))
    vals.append(r[0] - r[1])
print("secondary CV", np.median(vals), sum(np.array(vals) > 0))
np.save("alternate.npy", vals)
# recompute joint cluster multiplier distribution across both targets
Z = np.c_[np.ones(len(g)), X]
V = np.c_[g.rate, y, F]
R = V - Z @ np.linalg.lstsq(Z * np.sqrt(w[:, None]), V * np.sqrt(w[:, None]), rcond=1e-10)[0]
S = (
    pd.DataFrame(np.hstack([(R[:, 2:] * (R[:, i] * w)[:, None]) for i in range(2)]))
    .groupby(g.cluster.values)
    .sum()
    .values
)
S = S / np.linalg.norm(S, axis=0)
t = abs(S.sum(0))
rng = np.random.default_rng(30122026)
h = np.concatenate([abs(rng.choice([-1, 1], (1000, len(S))) @ S) for _ in range(100)])
joint = pd.DataFrame(
    dict(
        endpoint=np.repeat(["cycle", "swap"], 10),
        feature=features * 2,
        score=t,
        p20=(1 + (h.max(1)[:, None] >= t).sum(0)) / 100001,
    )
)
print(joint.sort_values("p20").head())
joint.to_csv("joint2c.csv", index=False)
r = pd.DataFrame(rows, columns="test n base plus gain lo hi".split())
r.to_csv("audit2c.csv", index=False)
print(r.round(6).to_string(index=False))
