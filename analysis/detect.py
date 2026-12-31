"""Predict robustly large native couplings with cluster-held-out classifiers."""

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from terms import o

boot = np.load("resamples.npy")
assert boot[:, :, 1].sum() == 0 and np.isfinite(boot).all()
s = boot[:, :, 0]
y = o.wt_coupling.values
print(
    "prevalence", np.percentile(abs(y), [10, 25, 50, 75, 90]), sum(abs(y) < 0.2), sum(abs(y) > 0.5)
)
print(
    "refit reliability",
    np.median(abs(np.median(s, axis=1) - y)),
    np.corrcoef(np.median(s, axis=1), y)[0, 1],
)
out = o[["pair", "domain", "cluster", "wt_coupling", "Z", "native_R"]].copy()
out["refit_sd"] = s.std(axis=1, ddof=1)
out["support"] = np.mean(s * np.sign(y[:, None]) >= 1, axis=1)
base = pd.concat(
    [
        o[["distance", "packing", "charge"]],
        np.log(o.sep),
        pd.get_dummies(o[["chem", "stratum"]].astype(str), dtype=float),
    ],
    axis=1,
).values
labels, ids = np.unique(o.cluster, return_inverse=True)
n = len(labels)
rng = np.random.default_rng(30122026)
weights = rng.multinomial(n, np.ones(n) / n, size=5000)[:, ids]


def ap(y, p):
    idx = np.argsort(-p)
    a = weights[:, idx] * y[idx]
    return (a * np.cumsum(a, axis=1) / np.maximum(1, np.cumsum(weights[:, idx], axis=1))).sum(
        1
    ) / np.maximum(1, a.sum(1))


def model(x, target):
    pred = np.zeros(len(y))
    fold = np.zeros(len(y))
    for k, (tr, te) in enumerate(GroupKFold(5).split(x, target, o.cluster)):
        assert not set(o.cluster[tr]) & set(o.cluster[te])
        m = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=2000))
        pred[te] = m.fit(x[tr], target[tr]).predict_proba(x[te])[:, 1]
        fold[te] = k
    return pred, fold


rows = []
for cut, th, nb in [
    (1, 0.95, 100),
    (0.75, 0.95, 100),
    (1.25, 0.95, 100),
    (1, 0.9, 100),
    (1, 0.95, 50),
]:
    target = (
        (abs(y) >= cut) & (np.mean(s[:, :nb] * np.sign(y[:, None]) >= cut, axis=1) >= th)
    ).astype(int)
    primary = (cut, th, nb) == (1, 0.95, 100)
    if primary:
        out["strong"] = target
        print("strong clusters", o[target == 1].cluster.nunique(), o[target == 1].domain.nunique())
    for name, feat in [
        ("baseline", []),
        ("Z", [o.Z]),
        ("R", [o.native_R]),
        ("both", [o.Z, o.native_R]),
        ("abs", [abs(o.Z), abs(o.native_R)]),
    ]:
        x = np.column_stack([base] + feat)
        pred, fold = model(x, target)
        if primary:
            out["prob_" + name] = pred
            out["fold"] = fold
        point = average_precision_score(target, pred)
        rep = ap(target, pred)
        if name == "baseline":
            b = rep
            bp = point
        diff = rep - b
        lo, hi = np.percentile(diff, [2.5, 97.5])
        rows.append(
            [
                cut,
                th,
                nb,
                name,
                target.sum(),
                target.mean(),
                point,
                point - bp,
                lo,
                hi,
                roc_auc_score(target, pred),
                target[np.argsort(-pred)[:57]].mean(),
                np.mean((pred - target) ** 2),
            ]
        )
print("50/100 disagree", np.count_nonzero(out.strong.values != target))
results = pd.DataFrame(
    rows,
    columns="cut support refits extra positives prevalence AP delta_AP lo hi ROC top57 Brier".split(),
)
out.to_csv("detection_pairs.csv", index=False)
results.to_csv("detection.csv", index=False)
print(results.round(3).to_string(index=False))
