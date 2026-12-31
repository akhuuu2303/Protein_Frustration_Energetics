"""Additional post-hoc matrix checks. Fit by sufficient statistics on training clusters only."""

import numpy as np
import pandas as pd

from model import B, corr, residual

o = pd.read_csv("analysis.csv")
a = pd.read_pickle("scored.pkl")
y = np.full((len(o), 20, 20), np.nan)
X = []
for ix, t in enumerate(o.itertuples()):
    g = a[a.pair_name == t.pair]
    u, v = g.u.map(B.index).values, g.v.map(B.index).values
    y[ix, u, v] = g.thermo_dynamics
    X.append((u, v, g.model_R.values))


# Fit across matrices, giving each training pair equal weight.
def design(k, template):
    u, v, r = X[k]
    features = np.stack([residual(template[u, v], u, v), r], axis=1)
    return features, y[k, u, v]


for cl in o.cluster.unique():
    tr = np.where(o.cluster != cl)[0]
    te = np.where(o.cluster == cl)[0]
    z = y[tr]
    s = np.nansum(z, axis=0)
    n = np.isfinite(z).sum(0)
    template = (s + s.T) / (n + n.T)
    # For training calibration remove the pair itself from its predictor.
    xx = np.zeros((2, 2))
    xy = np.zeros(2)
    for k in tr:
        z0 = np.nan_to_num(y[k])
        n0 = np.isfinite(y[k]).astype(int)
        t = (s + s.T - z0 - z0.T) / (n + n.T - n0 - n0.T)
        F, b = design(k, t)
        xx += F.T @ F / len(b)
        xy += F.T @ b / len(b)
    coef = np.linalg.solve(xx, xy)
    for k in te:
        F, b = design(k, template)
        y0 = F[:, 0] * xy[0] / xx[0, 0]
        y1 = F @ coef
        assert abs(corr(b, y0) - o.loc[k, "empirical_r"]) < 1e-8
        o.loc[k, "hybrid_r"] = corr(b, y1)
        o.loc[k, "r_increment"] = corr(b, y1) - corr(b, y0)
        o.loc[k, "mse_increment"] = np.mean((b - y0) ** 2 - (b - y1) ** 2)
        o.loc[k, "model_slope"] = coef[1]
o.to_csv("extended.csv", index=False)
rng = np.random.default_rng(263)
u = o.groupby(["cluster", "domain"])[["hybrid_r", "r_increment", "mse_increment"]].mean()
s = u.groupby(level=0).sum().values
n = u.groupby(level=0).size().values
idx = rng.integers(len(n), size=(5000, len(n)))
print(u.mean(), np.percentile(s[idx].sum(1) / n[idx].sum(1)[:, None], [2.5, 97.5], axis=0))
print(o.model_slope.describe())
print("positive pairs", (o.wt_coupling > 0).sum())
print("triple", len(o[o.pair.str.contains("_3x_")]))
print(
    "median clipped fraction",
    o.clipped_fraction.median(),
    "scored clipped",
    a.dG.isin([-1, 5]).sum(),
)
