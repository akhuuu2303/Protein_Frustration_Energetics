"""Fit additive, monotonic and symmetric-chemistry models with held-out cells."""

import numpy as np
import pandas as pd
from scipy.optimize import lsq_linear

from tsuboyama import AMINO_ACIDS as B
from tsuboyama import by_pair, to_grid

G = np.load("fixed.npy")
E = np.eye(20)
cl = np.array(
    [
        next(i for i, k in enumerate(["KR", "DE", "WYF", "ILVMAC", "GP", "HSTNQ"]) if a in k)
        for a in B
    ]
)
ix = np.minimum.outer(cl, cl) * 6 + np.maximum.outer(cl, cl)
H = np.concatenate(
    [G / G.std((1, 2))[:, None, None], E[None], np.eye(36)[ix].transpose(2, 0, 1)[np.unique(ix)]]
)
assert np.allclose(H, H.transpose(0, 2, 1))


def grids():
    ds = by_pair("protease.csv.gz")
    for k, t in enumerate(pd.read_csv("extended.csv").itertuples()):
        M = to_grid(ds[t.pair])
        m = ((M[:2] > -1) & (M[:2] < 5)).all(0)
        i, j = np.where(m & m.T)
        if len(i) >= 150:
            yield k, dict(pair=t.pair, domain=t.domain, cluster=t.cluster), M, i, j


def hat(x):
    h = np.clip(x[:, None] - np.arange(-1, 5), 0, 1)
    h[:, 0] += np.minimum(x + 1, 0)
    h[:, -1] += np.maximum(x - 5, 0)
    return h


def fit(X, y, tr, model):
    x = X[tr]
    v = y[tr]
    reg = np.r_[np.full(40, 0.001), np.full(x.shape[1] - 40, 10.0)]

    def sol(z, w):
        a = x.T * w
        return np.linalg.solve(a @ x + np.diag(reg), a @ z)

    b = sol(v, np.ones(len(v)))
    if model == 0:
        return X @ b
    penalty = 2 * np.eye(6)
    for it in range(7):
        u = x @ b
        h = hat(u)
        slope = lsq_linear(
            np.vstack([h - h.mean(0), penalty]),
            np.r_[v - v.mean(), penalty.sum(0)],
            bounds=(0.15, 3),
            method="bvls",
        ).x
        off = (v - h @ slope).mean()
        der = slope[np.clip(np.floor(u + 1).astype(int), 0, 5)]
        b = 0.25 * b + 0.75 * sol(u + (v - off - h @ slope) / der, der**2)
    return off + hat(X @ b) @ slope


def anti(r, i, j, X):
    R = np.zeros((20, 20))
    R[i, j] = r - X @ np.linalg.lstsq(X, r, rcond=None)[0]
    return (R - R.T)[i, j] / 2


def compute(k, meta, M, i, j, kind):
    y = M[:2, i, j]
    X = np.c_[E[i], E[j]]
    x2 = np.c_[X, H[:, i, j].T]
    ids, ind = np.unique(np.minimum(i, j) * 20 + np.maximum(i, j), return_inverse=True)
    folds = (np.random.default_rng(30122026 + k).permutation(len(ids)) % 5)[ind]
    assert np.array_equal(folds, folds[np.lexsort((i, j))])
    out = dict(meta, mode=kind, n=len(i))
    pred = np.zeros((3, 2, len(i)))
    full = np.full((2, 20, 20), np.nan)
    for ch, v in enumerate(y):
        full[ch, i, j] = fit(x2, v, np.ones(len(i), bool), 2)
        for f in range(5):
            tr = folds != f
            for model, x in enumerate([X, X, x2]):
                pred[model, ch, ~tr] = fit(x, v, tr, model)[~tr]
    for l, r in enumerate([y, *list(y - pred)]):
        prefix = ["raw", "M0", "M1", "M2"][l]
        a, b = [anti(z, i, j, X) for z in r]
        out[prefix + "_cross"] = a @ b / len(a)
        out[prefix + "_r"] = np.corrcoef(a, b)[0, 1]
        if l:
            out[prefix + "_rmse"] = np.mean(r**2) ** 0.5
    for l in ["M1", "M2"]:
        for metric in ["rmse", "cross"]:
            out[l + "_minus_M0_" + metric] = out[l + "_" + metric] - out["M0_" + metric]
    return out, full, np.vstack([i, j, folds, y, pred.reshape(6, -1)])


if __name__ == "__main__":
    rows = []
    fs = {}
    P = {}
    for k, meta, M, i, j in grids():
        for mode in ["all", "strict"]:
            if mode == "strict":
                m = ((M[:2] > 0) & (M[:2] < 4) & (M[2:] < 0.5)).all(0)
                i, j = np.where(m & m.T)
                if len(i) < 150:
                    continue
            z, f, p = compute(k, meta, M, i, j, mode)
            rows.append(z)
            if mode == "all":
                fs[meta["pair"]] = f
            P[mode + "_" + meta["pair"]] = p
        if k % 40 == 0:
            print(k, flush=True)
    r = pd.DataFrame(rows)
    r.to_csv("links.csv", index=False)
    np.savez_compressed("fitted.npz", **fs)
    np.savez_compressed("heldout.npz", **P)
    print(r.groupby(["mode", "domain"]).mean(numeric_only=True).groupby(level=0).mean().T)
