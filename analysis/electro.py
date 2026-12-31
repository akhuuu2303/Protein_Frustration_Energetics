"""Compare folded-state electrostatics with a Gaussian-chain unfolded reference."""

import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.special import erfcx
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold

from model import G, corr, q
from terms import ci, components, grid, o


def kernel(sep, C=2.0, lam=10.0):
    sigma = 3.8 * np.sqrt(C * sep / 3.0)
    return np.sqrt(2 / np.pi) / sigma - erfcx(sigma / (np.sqrt(2) * lam)) / lam


for sep in [3, 8, 25, 60]:
    sd = 3.8 * np.sqrt(2 * sep / 3.0)
    assert (
        abs(
            quad(
                lambda r: np.sqrt(2 / np.pi) * r * np.exp(-r / 10 - 0.5 * (r / sd) ** 2) / sd**3,
                0,
                np.inf,
                epsabs=1e-13,
                epsrel=1e-13,
            )[0]
            - kernel(sep)
        )
        < 1e-10
    )


def check():
    rows = []
    for t in o.itertuples():
        g, u, v, y = grid(t)
        w, H, _ = components(t)
        b = H[-1]
        y = y - y.mean()
        alpha = (y @ b) / (b @ b)
        fit = np.linalg.lstsq(H.T, y, rcond=None)[0]
        oracle = corr(fit @ H, y)
        hold = np.abs(q[u] * q[v]) == 1
        # Balanced 4x4 +/- charge contrast cancels row and column effects
        balanced = G[3, u[hold], v[hold]] @ y[hold] / 16 if hold.sum() == 16 else np.nan
        interior = ((g.dG.values[hold] > -1) & (g.dG.values[hold] < 5)).all()
        fd = np.exp(-t.distance / 10) / t.distance
        base = w @ H
        adj = base - 17.3636 * kernel(t.sep) * b
        wt = np.where((g.u.values == t.aa[0]) & (g.v.values == t.aa[1]))[0][0]
        rows.append(
            [
                alpha,
                fit[-1],
                balanced,
                interior,
                fd,
                kernel(t.sep),
                oracle,
                corr(adj, y),
                corr(adj, y) - t.matrix_r,
                adj[wt],
                (w[-1] - 17.3636 * kernel(t.sep)),
            ]
        )
    z = o[
        [
            "pair",
            "domain",
            "cluster",
            "sep",
            "distance",
            "packing",
            "matrix_r",
            "wt_coupling",
            "native_R",
            "charge",
            "stratum",
        ]
    ].copy()
    z[
        [
            "amplitude",
            "partial",
            "balanced",
            "interior",
            "fold",
            "unfold",
            "oracle",
            "adjusted",
            "gain",
            "adj_native",
            "difference",
        ]
    ] = pd.DataFrame(rows)
    z.to_csv("electro_pairs.csv", index=False)
    print(ci(z, ["matrix_r", "oracle", "adjusted", "gain"]))
    print(
        "sign flips",
        (z.difference < 0).sum(),
        "means",
        z[["amplitude", "balanced", "partial"]].mean(),
    )
    charged = z[z.charge != 0]
    print(
        "charged native",
        len(charged),
        spearmanr(charged.native_R, charged.wt_coupling),
        spearmanr(charged.adj_native, charged.wt_coupling),
    )
    return z


def compare(g, target, C=2.0, lam=10.0):
    g = g.dropna(subset=[target]).reset_index(drop=True)
    y = g[target].values
    d = g.distance.values
    fd = np.exp(-d / lam) / d
    un = kernel(g.sep.values, C, lam)
    models = dict(
        constant=[np.zeros(len(g))],
        folded=[fd],
        difference=[fd - un],
        free=[fd, un],
        logsep=[fd, np.log(g.sep)],
        packing=[fd, g.packing],
        local=[fd, g.packing, un],
    )
    units, idx = np.unique(g.cluster, return_inverse=True)
    domains, di = np.unique(g.domain, return_inverse=True)
    W = (
        np.random.default_rng(30122026).multinomial(
            len(units), np.ones(len(units)) / len(units), size=5000
        )[:, idx]
        / np.bincount(di)[di]
    )
    W = W / W.sum(axis=1, keepdims=True)
    weight = 1 / np.bincount(di)[di]
    results = []
    for name, F in models.items():
        x = np.column_stack([np.ones(len(g))] + F)
        pred = np.zeros(len(y))
        for tr, te in GroupKFold(5).split(x, y, g.cluster):
            a = np.sqrt(weight[tr])
            pred[te] = x[te] @ np.linalg.lstsq(x[tr] * a[:, None], y[tr] * a, rcond=None)[0]
        errs = (pred - y) ** 2
        rms = np.sqrt(np.average(errs, weights=weight))
        rep = np.sqrt(W @ errs)
        coef = np.linalg.lstsq(x * np.sqrt(weight[:, None]), y * np.sqrt(weight), rcond=None)[0]
        results.append((name, rms, rep, coef))
    for name, rms, rep, coef in results:
        b = results[1]
        yield [
            target,
            len(g),
            C,
            lam,
            name,
            rms,
            b[1] - rms,
            *np.percentile(b[2] - rep, [2.5, 97.5]),
            str(coef),
        ]


if __name__ == "__main__":
    z = check()
    rows = []
    for C, lam in [(2, 10), (1, 10), (4, 10), (2, 6), (2, 15)]:
        rows.extend(compare(z, "amplitude", C, lam))
    for field in ["balanced", "partial"]:
        rows.extend(compare(z, field))
    rows.extend([["interior"] + v[1:] for v in compare(z[z.interior], "balanced")])
    df = pd.DataFrame(rows, columns="target n C lambda model RMSE gain_vs_fold lo hi fit".split())
    df.to_csv("electro.csv", index=False)
    print(df[(df.C == 2) & (df["lambda"] == 10)].round(5).to_string(index=False))
