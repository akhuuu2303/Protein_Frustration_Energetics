"""Pilot statistics: matched contacts, grouped cross-validation and cluster bootstraps."""

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from model import B, corr, residual

rng = np.random.default_rng(20261229)
o = pd.read_csv("results.csv")
o["abs_coupling"] = o.wt_coupling.abs()
o["vs_direct"] = o.matrix_r - o.direct_r
o["vs_charge"] = o.matrix_r - o.charge_r
o["vs_noelec"] = o.matrix_r - o.noelec_r
o["sign_agreement"] = (o.wt_coupling * o.native_R > 0).astype(float)
b = pd.read_csv("background.csv.gz")
pairs = []
for (dom, chem), g in b.groupby(["domain", "chem"]):
    bg = g[~g.selected]
    for a in g[g.selected].itertuples():
        if bg.empty:
            continue
        cost = (
            ((bg.distance - a.distance) / 1.5) ** 2
            + ((bg.packing - a.packing) / 2) ** 2
            + np.log(bg.sep / a.sep) ** 2
        )
        t = bg.loc[cost.idxmin()]
        pairs.append(
            dict(
                domain=dom,
                i=a.i,
                j=a.j,
                control_i=t.i,
                control_j=t.j,
                delta=a.Z - t.Z,
                cost=cost.min(),
                gap_distance=abs(a.distance - t.distance),
                gap_packing=abs(a.packing - t.packing),
            )
        )
matches = pd.DataFrame(pairs)
matches.to_csv("matched.csv", index=False)
aligned = pd.read_pickle("scored.pkl")
s = np.zeros((len(o), 20, 20)) * np.nan
w = []
for l, t in enumerate(o.itertuples()):
    a = aligned[aligned.pair_name == t.pair]
    i, j = a.u.map(B.index).values, a.v.map(B.index).values
    s[l, i, j] = a.thermo_dynamics
    freq = np.array([t.sequence.count(k) for k in B])
    wgt = freq[i] * freq[j]
    wgt = wgt / wgt.sum()
    w.append(
        [
            np.average((a.dG < t.wt_dG) + 0.5 * (a.dG == t.wt_dG), weights=wgt),
            np.average((a.dG - t.wt_dG) ** 2, weights=wgt) ** 0.5,
        ]
    )
o["exp_weighted_pct"] = np.array(w)[:, 0]
# Leave the test cluster out of a simple empirical amino-acid table. Symmetrize to ignore position order.
controls = []
for cl in o.cluster.unique():
    train = s[o.cluster.values != cl]
    sums = np.nansum(train, axis=0)
    counts = np.isfinite(train).sum(0)
    template = (sums + sums.T) / (counts + counts.T)
    for l in o.index[o.cluster == cl]:
        t = o.loc[l]
        a = aligned[aligned.pair_name == t.pair]
        i, j = a.u.map(B.index).values, a.v.map(B.index).values
        o.loc[l, "empirical_r"] = corr(a.thermo_dynamics.values, residual(template[i, j], i, j))
o["vs_empirical"] = o.matrix_r - o.empirical_r
X = pd.concat(
    [
        o[["distance", "packing", "min_plddt", "wt_dG", "charge", "median_CI_width"]],
        np.log(o.sep),
        pd.get_dummies(o[["stratum", "chem"]].astype(str), dtype=float),
    ],
    axis=1,
)
X.columns = X.columns.astype(str)
pred = []
for label in ["wt_coupling", "abs_coupling", "exp_pct"]:
    for plus in ["baseline", "Z", "native_R"]:
        mat = X if plus == "baseline" else pd.concat([X, o[[plus]]], axis=1)
        y = o[label].values
        hat = np.zeros(len(y))
        for tr, te in GroupKFold(5).split(X, y, o.cluster):
            assert not set(o.cluster[tr]) & set(o.cluster[te])
            model = make_pipeline(StandardScaler(), Ridge(alpha=10))
            hat[te] = model.fit(mat.values[tr], y[tr]).predict(mat.values[te])
        o[label + "_" + plus] = hat
        pred.append(
            [
                label,
                plus,
                np.mean((y - hat) ** 2) ** 0.5,
                np.mean(abs(y - hat)),
                spearmanr(y, hat).statistic,
            ]
        )
        if plus != "baseline":
            o[label + "_" + plus + "_gain"] = (y - o[label + "_baseline"]) ** 2 - (y - hat) ** 2
pd.DataFrame(pred, columns=["target", "extra", "rmse", "mae", "rho"]).to_csv("cv.csv", index=False)
metrics = [
    "matrix_r",
    "charge_r",
    "direct_r",
    "noelec_r",
    "empirical_r",
    "vs_direct",
    "vs_charge",
    "vs_noelec",
    "vs_empirical",
    "full_r",
    "linear_r",
    "interior_r",
    "weighted_r",
    "clean_r",
    "doubles_r",
    "expand_r",
    "contract_r",
    "sign_agreement",
] + [k for k in o if k.endswith("_gain")]
comparisons = [
    ("Z", "exp_pct"),
    ("Z", "wt_coupling"),
    ("Z", "abs_coupling"),
    ("native_R", "wt_coupling"),
    ("model_pct", "exp_pct"),
    ("Z", "exp_weighted_pct"),
    ("Z_equal", "exp_pct"),
    ("Z_noelec", "wt_coupling"),
    ("Z_expand", "Z"),
    ("Z_contract", "Z"),
]
summ = []


def record(label, key, item, n, value, rep):
    lo, hi = np.nanpercentile(rep, [2.5, 97.5])
    summ.append([label, key, item, n, value, lo, hi])


def study(g, key, label, N=3000):
    g = g.reset_index(drop=True)
    units = list(g.groupby(key).indices.values())
    n = len(units)
    idx = rng.integers(n, size=(N, n))
    # aggregate pair metrics within domain, and resample intact blocks of domains
    cells = g.groupby(["cluster", "domain"])[metrics].mean().reset_index()
    sums = cells.groupby(key)[metrics].sum().values
    sizes = cells.groupby(key).size().values
    vals = sums[idx].sum(1) / sizes[idx].sum(1)[:, None]
    for k, r in zip(metrics, vals.T):
        record(label, key, k, n, cells[k].mean(), r)
    data = g[
        [
            "Z",
            "exp_pct",
            "wt_coupling",
            "abs_coupling",
            "native_R",
            "model_pct",
            "exp_weighted_pct",
            "Z_equal",
            "Z_noelec",
            "Z_expand",
            "Z_contract",
        ]
    ].values
    cols = [
        "Z",
        "exp_pct",
        "wt_coupling",
        "abs_coupling",
        "native_R",
        "model_pct",
        "exp_weighted_pct",
        "Z_equal",
        "Z_noelec",
        "Z_expand",
        "Z_contract",
    ]

    def rho(data):
        R = rankdata(data, axis=0)
        R -= R.mean(axis=0)
        R /= np.sqrt((R * R).sum(axis=0))
        return [R[:, cols.index(a)] @ R[:, cols.index(b)] for a, b in comparisons]

    samples = np.array([rho(data[np.concatenate([units[i] for i in p])]) for p in idx])
    for (a, b1), value, rep in zip(comparisons, rho(data), samples.T):
        record(label, key, a + "~" + b1, n, value, rep)


study(o[o.pilot], "domain", "pilot")
study(o, "domain", "expanded")
study(o, "cluster", "expanded")
for name, g in [
    ("strict", o[(o.min_plddt >= 90) & (o.clipped_fraction <= 0.1)]),
    ("complete", o[o.cells == 400]),
    ("hnet", o[o.stratum == "hnet"]),
    ("dmutv5", o[o.stratum == "dmutv5"]),
    ("no15", o[o.cluster != 15]),
    ("noanchors", o[~o.pilot]),
]:
    print(name, len(g), g.domain.nunique())
    study(g, "domain", name, 1000)
for nm, g in [("matched", matches), ("tight", matches[matches.cost <= 1])]:
    v = g.groupby("domain").delta.mean().values
    print(nm, len(g), len(v), g.gap_distance.median(), g.gap_packing.median())
    record(nm, "domain", "Z_difference", len(v), v.mean(), rng.choice(v, (5000, len(v))).mean(1))
a = pd.DataFrame(summ, columns=["scope", "block", "metric", "blocks", "estimate", "lo", "hi"])
a.to_csv("summary.csv", index=False)
o.to_csv("analysis.csv", index=False)
print(a[(a.scope == "expanded") & (a.block == "domain")].round(4).to_string(index=False))
print(a[a.scope.isin(["matched", "tight"])])
print(
    o.Z.quantile([0.05, 0.95]), o.exp_pct.ge(0.95).sum(), o.cells.sum(), o.wt_coupling.gt(0).mean()
)
print(pd.read_csv("cv.csv").round(4))
