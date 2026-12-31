"""Stress-test the side-chain contact-count predictor and export frozen coefficients."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score as AP
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from atoms import atoms, sc
from model import B
from terms import o

d = pd.read_csv("predictions.csv")
assert d.pair.equals(o.pair)
X = pd.concat(
    [
        o[["distance", "packing", "charge"]],
        np.log(o.sep),
        pd.get_dummies(o[["chem", "stratum"]].astype(str), dtype=float),
    ],
    axis=1,
).values
ident = np.array([[a.count(k) for k in B] for a in o.aa])
X = np.c_[X, ident]


def counts(t):
    r = atoms(t.domain)
    a, b = sc(r[t.i - 1]), sc(r[t.j - 1])
    v = cdist(list(a.values()), list(b.values()))
    return [(v < cut).sum() for cut in [3.5, 4, 4.5, 5, 5.5, 6]] + [v.size]


C = np.array([counts(t) for t in o.itertuples()])
y = d.strong.values


def predict(features, ix, seed):
    z = features[ix]
    target = y[ix]
    G = o.cluster.values[ix]
    pred = np.zeros(len(z))
    for tr, te in GroupKFold(5, shuffle=seed != 0, random_state=seed or None).split(z, target, G):
        model = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=2000))
        if len(set(target[tr])) < 2:
            return np.full(len(z), target[tr].mean())
        pred[te] = model.fit(z[tr], target[tr]).predict_proba(z[te])[:, 1]
    return pred


rows = []


def paired(label, F, ix, seed=0, col=2):
    z = y[ix]
    p = predict(F, ix, seed)
    q = predict(np.c_[F, np.log1p(C[:, col])], ix, seed)
    if label == "primary":
        assert max(abs(q - d.identity_count)) < 1e-10
    rows.append(
        [
            label,
            seed,
            len(z),
            z.sum(),
            AP(z, p),
            AP(z, q),
            AP(z, q) - AP(z, p),
            np.mean((p - z) ** 2 - (q - z) ** 2),
        ]
    )


ix = np.ones(len(o), bool)
paired("primary", X, ix)
for j, c in enumerate([3.5, 4, 4.5, 5, 5.5, 6]):
    paired(str(c), X, ix, col=j)
for name, idx in [
    ("omit15", o.cluster != 15),
    ("complete", o.cells == 400),
    ("strict", (o.clipped_fraction <= 0.10) & (o.min_plddt >= 90)),
    ("hnet", o.stratum == "hnet"),
    ("other", o.stratum == "dmutv5"),
    ("noG", ~o.aa.str.contains("G")),
]:
    paired(name, X, idx)
g = pd.read_csv("geometry.csv")
paired("assay", np.c_[X, o.min_plddt, o.median_CI_width, o.wt_dG], ix)
paired("size", np.c_[X, np.log(C[:, -1]), g.min_dist, g.NO_dist, g.NO_available], ix)
for k in range(1, 51):
    paired("repeat", X, ix, k)
df = pd.DataFrame(rows, columns="test seed n positives baseline count gain brier_gain".split())
df.to_csv("robust.csv", index=False)
print(df.head(15).round(4).to_string(index=False))
print(df[df.test == "repeat"].gain.describe(), sum(df[df.test == "repeat"].gain > 0))
print(pd.crosstab(pd.cut(C[:, 2], [-1, 0, 2, 5, 9, 1000]), y))
print("corr", spearmanr(C[:, 2], abs(o.wt_coupling)))
pipe = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=2000))
names = (
    ["distance", "packing", "charge", "log_sep"]
    + pd.get_dummies(o[["chem", "stratum"]].astype(str), dtype=float).columns.tolist()
    + ["aa_" + a for a in B]
)
frozen = {}
for label, mat, cols in [
    ("base", X, names),
    ("count", np.c_[X, np.log1p(C[:, 2])], names + ["log1p_contacts_lt4.5"]),
]:
    pipe.fit(mat, y)
    frozen[label] = dict(
        names=cols,
        mean=pipe[0].mean_.tolist(),
        scale=pipe[0].scale_.tolist(),
        coef=pipe[1].coef_[0].tolist(),
        intercept=pipe[1].intercept_[0],
    )
Path("frozen.json").write_text(json.dumps(frozen, indent=2))
