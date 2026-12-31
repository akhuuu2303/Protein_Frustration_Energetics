"""Refit the Phase 2C models under cluster resampling and removal."""

import numpy as np
import pandas as pd

from test2c import a, arrays, cv, df

w, X, F = arrays(a)
Y = a[["rate", "antisymmetric"]].values
C, id = np.unique(a.cluster, return_inverse=True)
fold = cv(a, Y)[1]


def refit(m):
    v = m[id] * w
    P = np.zeros((2, len(a), 2))
    for h in range(5):
        train = fold != h
        test = ~train
        u = v[train] / v[train].sum()
        for l, Q in enumerate([X, np.c_[X, F]]):
            mean = u @ Q[train]
            sd = np.sqrt(u @ ((Q[train] - mean) ** 2))
            sd[sd < 1e-8] = np.inf
            z = (Q - mean) / sd
            b = np.linalg.solve(
                (z[train].T * u) @ z[train] + 0.1 * np.eye(z.shape[1]), (z[train].T * u) @ Y[train]
            )
            P[l, test] = u @ Y[train] + z[test] @ b
    return np.subtract(*np.sqrt(np.average((P - Y) ** 2, axis=1, weights=v)))


rng = np.random.default_rng(30122026)
print(refit(np.ones(len(C))))
b = np.array([refit(m) for m in rng.multinomial(len(C), np.ones(len(C)) / len(C), 2000)])
print("refit", np.percentile(b, [2.5, 50, 97.5], axis=0))
np.save("refits2c.npy", b)
sens = []
for k in C:
    m = np.ones(len(C))
    m[C == k] = 0
    sens.append([k, *refit(m)])
print("drop cluster range", np.min(sens, 0), np.max(sens, 0))
pd.DataFrame(sens, columns=["removed", "cycle", "swap"]).to_csv("influence2c.csv", index=False)
# Same retained pairs and folds, independently reconstructed endpoints and precision controls
ex = pd.read_csv("exchange_pairs.csv")
rows = []
for kind, label in [("strict", "strict"), ("exclude", "noncleavage"), ("noNative", "noWT")]:
    g = df[df["mode"] == kind].merge(
        ex[ex["mode"] == label][["pair", "antisymmetric"]], on="pair", validate="one_to_one"
    )
    h = a.set_index("pair").loc[g.pair].reset_index()
    assert np.array_equal(g.cluster, h.cluster)
    for control, table in [("original", h), ("filtered", g)]:
        for target, data in [("original", h), ("filtered", g)]:
            y = data[["rate", "antisymmetric"]].values
            p = cv(table, y)[0]
            r = np.sqrt(np.average((p - y) ** 2, weights=arrays(table)[0], axis=1))
            rows.append([kind, control, target, *(r[0] - r[1])])
s = pd.DataFrame(rows, columns="subset covariates outcome cycle_gain swap_gain".split())
print(s.to_string(index=False))
s.to_csv("matched2c.csv", index=False)
