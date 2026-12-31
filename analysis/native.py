"""Test whether native side-chain geometry improves strong-coupling detection."""

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

from detect import ap, base, model, out, s, y
from model import B
from terms import o

z = pd.read_csv("geometry.csv")
assert (z.pair == o.pair).all()
geo = z.iloc[:, 1:7].values
ident = np.array([[a.count(k) for k in B] for a in o.aa])
strong = out.strong.values
r = []
for label, mat in [("basic", base), ("identity", np.c_[base, ident])]:
    for T in [1.0, 0.75, 1.25]:
        target = ((abs(y) >= T) & (np.mean(s * np.sign(y[:, None]) >= T, axis=1) >= 0.95)).astype(
            int
        )
        for name, X in [
            ("base", mat),
            ("min", np.c_[mat, geo[:, 0]]),
            ("NO", np.c_[mat, geo[:, 1:3]]),
            ("facing", np.c_[mat, geo[:, 3:5]]),
            ("count", np.c_[mat, geo[:, 5]]),
            ("geometry", np.c_[mat, geo]),
            ("geo_Z_R", np.c_[mat, geo, o.Z, o.native_R]),
        ]:
            p, fold = model(X, target)
            if T == 1:
                out[label + "_" + name] = p
            point = average_precision_score(target, p)
            rep = ap(target, p)
            if name == "base":
                b = rep
                bp = point
            lo, hi = np.percentile(rep - b, [2.5, 97.5])
            r.append(
                [
                    label,
                    T,
                    name,
                    point,
                    point - bp,
                    lo,
                    hi,
                    roc_auc_score(target, p),
                    target[np.argsort(-p)[:57]].sum(),
                    np.mean((p - target) ** 2),
                ]
            )
r = pd.DataFrame(r, columns="base cut extra AP gain lo hi ROC hits Brier".split())
r.to_csv("native.csv", index=False)
out.to_csv("predictions.csv", index=False)
print(r[r.cut == 1].round(4).to_string(index=False))
print(pd.crosstab(pd.cut(z.min_dist, [0, 3, 3.5, 4.5, 10]), strong))
print(pd.crosstab(pd.cut(z.NO_dist, [0, 3, 3.5, 4.5, 10]), strong))
