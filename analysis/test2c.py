"""Test whether structural features improve held-out cycle-rate prediction."""

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold

B = "ARNDCQEGHILKMFPSTWYV"
features = (
    "shared overlap chemDiff imbalance exposure reach field mobility contacts NOshared".split()
)
base = "distance pack logsep length confidence hnet".split()
assay = "coverage precision wide level spread limits disagree ties".split()
df = pd.read_csv("features2c.csv", keep_default_na=False)
df["rate"] = 1000 * df.robust / df.coverage
df["agree"] = 1000 * df.same / df.coverage
a = df[df["mode"] == "all"].merge(
    pd.read_csv("checks.csv"), on=["pair", "cluster", "domain"], validate="one_to_one"
)
a = a.merge(
    pd.read_csv("exchange_pairs.csv").query("mode=='all'")[["pair", "antisymmetric"]],
    on="pair",
    validate="one_to_one",
)
for s in ["disjoint", "hard"]:
    a[s] = 1000 * a[s] / a.coverage
for f, n in [("noise", "series"), ("simulations", "stress"), ("simulations", "empirical")]:
    t = pd.read_csv(f + ".csv")
    t = t[(t["mode"] == "all") & (t.scenario == n)]
    assert list(t.pair) == list(a.pair)
    a[n] = a.rate - t.sim_robust.values * 1000


def arrays(g, ref="adjusted", suf=""):
    w = 1 / g.groupby("domain").pair.transform("size").values
    X = np.c_[g[base].values, [[s.count(l) for l in B] for s in g.aa]]
    if ref != "design":
        X = np.c_[X, g[assay if ref != "noTies" else assay[:-1]]]
    if ref == "rich":
        X = np.c_[
            X,
            g.distance**2,
            g.pack**2,
            g.logsep**2,
            g.coverage**2,
            g.ties**2,
            g.precision**2,
            g.spread**2,
            g.distance * g.pack,
            g.disagree * g.ties,
        ]
    F = g[[f + suf if f + suf in g else f for f in features]].values
    return w, X, F


def cv(g, Y, ref="adjusted", suf="", seed=0, alpha=0.1):
    w, X, F = arrays(g, ref, suf)
    C = g.cluster.values
    pred = np.zeros((2,) + Y.shape)
    fold = np.zeros(len(g), int)
    for k, (tr, te) in enumerate(
        GroupKFold(5, shuffle=bool(seed), random_state=seed or None).split(X, groups=C)
    ):
        assert not set(C[tr]) & set(C[te])
        fold[te] = k
        u = w[tr] / w[tr].sum()
        for i, Z in enumerate([X, np.c_[X, F]]):
            m = u @ Z[tr]
            sd = np.sqrt(u @ ((Z[tr] - m) ** 2))
            sd[sd < 1e-8] = np.inf
            h = (Z - m) / sd
            b = np.linalg.solve(
                (h[tr].T * u) @ h[tr] + alpha * np.eye(h.shape[1]), (h[tr].T * u) @ Y[tr]
            )
            pred[i, te] = u @ Y[tr] + h[te] @ b
    return pred, fold


def weights(g):
    C, id = np.unique(g.cluster, return_inverse=True)
    v = (
        np.random.default_rng(30122026).multinomial(len(C), np.ones(len(C)) / len(C), 5000)[:, id]
        / g.groupby("domain").pair.transform("size").values
    )
    return v / v.sum(1, keepdims=True)


def effects(g, y, ref, suf, within=False):
    w, X, F = arrays(g, ref, suf)
    if within:
        X = np.c_[X, pd.get_dummies(g.domain, dtype=float)]
    Z = np.c_[np.ones(len(X)), X]
    V = np.c_[y, F]
    R = V - Z @ np.linalg.lstsq(Z * np.sqrt(w[:, None]), V * np.sqrt(w[:, None]), rcond=1e-10)[0]
    r = R[:, 0]
    H = R[:, 1:]
    score = H * (r * w)[:, None]
    S = pd.DataFrame(score).groupby(g.cluster.values).sum().values
    t = S.sum(0) / np.linalg.norm(S, axis=0)
    rnd = np.random.default_rng(30122026).choice([-1, 1], (9999, len(S)))
    perm = abs(rnd @ S / np.linalg.norm(S, axis=0))
    p = (1 + (perm.max(1)[:, None] >= abs(t)).sum(0)) / 10000
    sd = np.sqrt(np.average((F - np.average(F, axis=0, weights=w)) ** 2, axis=0, weights=w))
    slope = score.sum(0) / ((H**2).T @ w) * sd
    return pd.DataFrame(
        dict(
            feature=features,
            slope=slope,
            score=t,
            p_max=p,
            p_raw=(1 + (perm >= abs(t)).sum(0)) / 10000,
        )
    )


if __name__ == "__main__":
    results = []
    ef = []
    preds = a[
        ["pair", "cluster", "domain", "i", "j", "aa", "coverage", "robust", "rate"] + features
    ].copy()

    def run(label, g=a, target="rate", ref="adjusted", suf="", alpha=0.1):
        y = g[target].values
        W = weights(g)
        w = arrays(g)[0]
        pred, fold = cv(g, y, ref, suf, alpha=alpha)
        if label in ["primary", "design"]:
            preds["fold"] = fold
            preds[label + "_base"] = pred[0]
            preds[label + "_plus"] = pred[1]
        err = (pred - y) ** 2
        rms = np.sqrt(np.average(err, axis=1, weights=w))
        z = np.sqrt(W @ err.T)
        results.append(
            [
                label,
                len(g),
                g.domain.nunique(),
                g.cluster.nunique(),
                *rms,
                rms[0] - rms[1],
                *np.percentile(z[:, 0] - z[:, 1], [2.5, 97.5]),
                np.average(abs(pred[0] - y) - abs(pred[1] - y), weights=w),
            ]
        )
        for within in [False, True] if label == "primary" else [False]:
            d = effects(g, y, ref, suf, within)
            d["test"] = "within" if within else label
            ef.append(d)

    run("primary")
    run("design", ref="design")
    run("noTies", ref="noTies")
    run("rich", ref="rich")
    for s in ["strict", "exclude", "noNative"]:
        run(s, df[df["mode"] == s])
    for s in ["disjoint", "hard", "agree", "series", "empirical", "stress", "antisymmetric"]:
        run(s, target=s)
    for j in [4, 5]:
        run("cut" + str(j), suf="_" + str(j))
    for j in [0.01, 1.0]:
        run("penalty" + str(j), alpha=j)
    run("omit15", a[a.cluster != 15])
    run("hnet", a[a.hnet == 1])
    run("dmut", a[a.hnet == 0])
    run("noG", a[~a.aa.str.contains("G")])
    run("highconf", a[a.confidence >= 90])
    run("trim", a[a.rate <= a.rate.quantile(0.99)])
    r = pd.DataFrame(
        results, columns="test n domains clusters base plus gain lo hi mae_gain".split()
    )
    r.to_csv("metrics2c.csv", index=False)
    print(r.round(5).to_string(index=False))
    print(ef[0])
    pd.concat(ef).to_csv("effects2c.csv", index=False)
    preds.to_csv("predictions2c.csv", index=False)
    w = arrays(a)[0]
    y = a.rate.values

    def gain(pred, y):
        return np.subtract(*np.sqrt(np.average((pred - y) ** 2, axis=1, weights=w)))

    rr = []
    for seed in range(1, 51):
        rr.append([seed, *[gain(cv(a, y, ref, seed=seed)[0], y) for ref in ["adjusted", "design"]]])
    pd.DataFrame(rr, columns=["seed", "adjusted", "design"]).to_csv("partitions2c.csv", index=False)
    print(np.median(rr, 0), np.sum(np.array(rr) > 0, 0))
    ss = []
    for filename, n in [("noise", "series"), ("sim", "stress"), ("sim", "empirical")]:
        Y = np.load(filename + ".npz")["all_" + n][:, :, 1] * 1000
        v = gain(cv(a, Y)[0], Y)
        ss.append([n, *np.percentile(v, [2.5, 50, 97.5]), (v >= r.gain.iloc[0]).mean()])
    print(ss)
    pd.DataFrame(ss, columns=["scenario", "lo", "median", "hi", "at_least_observed"]).to_csv(
        "null2c.csv", index=False
    )
