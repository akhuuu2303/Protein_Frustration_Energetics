"""Count ordinal swap cycles and simulate them under fitted symmetric models."""

import itertools

import numpy as np
import pandas as pd
from numba import njit

from links2 import B, E, anti, grids

tri = np.array(list(itertools.combinations(range(20), 3)))


@njit
def count(y, sd, T, lo, hi):
    n = len(y)
    out = np.zeros((n, 6))
    witness = np.zeros(len(T))
    for b in range(n):
        Z = np.zeros((2, 20, 20))
        for i in range(20):
            for j in range(i):
                if not (
                    lo < y[b, 0, i, j] < hi
                    and lo < y[b, 0, j, i] < hi
                    and lo < y[b, 1, i, j] < hi
                    and lo < y[b, 1, j, i] < hi
                ):
                    continue
                for c in range(2):
                    v = (y[b, c, i, j] - y[b, c, j, i]) / np.hypot(sd[c, i, j], sd[c, j, i])
                    Z[c, i, j] = v
                    Z[c, j, i] = -v
        for l in range(len(T)):
            i, j, k = T[l]
            if (
                Z[0, i, j] == 0
                or Z[0, j, k] == 0
                or Z[0, k, i] == 0
                or Z[1, i, j] == 0
                or Z[1, j, k] == 0
                or Z[1, k, i] == 0
            ):
                continue
            out[b, 0] += 1
            m = 1e12
            sign = 0
            for c in range(2):
                a, d, e = Z[c, i, j], Z[c, j, k], Z[c, k, i]
                if a * d > 0 and d * e > 0:
                    out[b, 1 + c] += 1
                    if c == 0:
                        sign = np.sign(a)
                    m = min(m, abs(a), abs(d), abs(e))
                    if c == 1 and sign * a > 0:
                        out[b, 3] += 1
                        out[b, 4] += m >= 1.96
                        out[b, 5] += m
                        if b == 0:
                            witness[l] = sign * m
    return out, witness


def masks(M, kind):
    m = ((M[:2] > -1) & (M[:2] < 5)).all(0)
    if kind == "strict":
        m &= ((M[:2] > 0) & (M[:2] < 4) & (M[2:] < 0.5)).all(0)
    if kind == "exclude":
        m[[B.index(x) for x in "KRFWY"]] = False
    return m & m.T


def calc(M, kind):
    m = masks(M, kind)
    T = tri[m[tri[:, 0], tri[:, 1]] & m[tri[:, 1], tri[:, 2]] & m[tri[:, 2], tri[:, 0]]]
    o, w = count(M[None, :2], M[2:] / 3.92, T, -1.0, 5.0)
    return T, o[0], w


if __name__ == "__main__":
    fits = np.load("fitted.npz")
    rows = []
    examples = []
    ns = []
    sim = {}
    nrep = 400
    for k, meta, M, i, j in grids():
        F = fits[meta["pair"]]
        sd = M[2:] / 3.92
        assert np.isfinite(sd[:, i, j]).all() and (sd[:, i, j] > 0).all()
        X = np.c_[E[i], E[j]]
        diff = anti(M[0, i, j] - M[1, i, j], i, j, X)
        emp = np.median(abs(diff[i < j])) / 0.67449
        for kind in ["all", "strict", "exclude"]:
            if masks(M, kind).sum() < (80 if kind == "exclude" else 150):
                continue
            T, o, w = calc(M, kind)
            assert o[0] > 0
            rows.append(
                dict(
                    meta,
                    mode=kind,
                    triangles=o[0],
                    trypsin=o[1],
                    chymo=o[2],
                    same=o[3],
                    robust=o[4],
                    mean_min_z=o[5] / max(1, o[3]),
                    max_min_z=max(abs(w)),
                    emp_sd=emp,
                )
            )
            if kind == "all":
                for l in np.flatnonzero(w):
                    a, b, c = T[l]
                    if w[l] < 0:
                        b, c = c, b
                    z = dict(
                        meta,
                        cycle=B[a] + B[b] + B[c],
                        min_z=abs(w[l]),
                        strict=bool(masks(M, "strict")[[a, b, c], [b, c, a]].all()),
                    )
                    for name, h in zip(["t", "c"], range(2)):
                        for r, (x, y) in enumerate([(a, b), (b, c), (c, a)]):
                            z[name + str(r + 1)] = M[h, x, y] - M[h, y, x]
                            z[name + str(r + 1) + "_se"] = np.hypot(sd[h, x, y], sd[h, y, x])
                    examples.append(z)
            if kind == "exclude":
                continue
            low, high = (0.0, 4.0) if kind == "strict" else (-1.0, 5.0)
            assert not count(F[None], sd, T, -100.0, 100.0)[0][0, 1:3].any()
            rng = np.random.default_rng(30122026 + k)
            X1, X2 = rng.normal(size=(2, nrep, 20, 20))
            for scenario, rho, scale in [
                ("width", 0.0, sd),
                ("shared", 0.75, sd),
                ("twice", 0.75, 2 * sd),
                ("empirical", 0.75, np.maximum(sd, emp)),
                ("stress", 0.95, np.maximum(2 * sd, 2 * emp)),
            ]:
                Y = F + scale * np.stack([X1, rho * X1 + np.sqrt(1 - rho * rho) * X2], axis=1)
                v = count(Y, sd, T, low, high)[0]
                assert v[:, 0].min() > 0
                rates = v[:, 3:5] / v[:, 0, None]
                ns.append(
                    dict(
                        meta,
                        mode=kind,
                        scenario=scenario,
                        sim_same=rates[:, 0].mean(),
                        sim_robust=rates[:, 1].mean(),
                        retained=v[:, 0].mean() / o[0],
                    )
                )
                sim.setdefault(kind + "_" + scenario, []).append(rates)
        if k % 40 == 0:
            print(k, flush=True)
    pd.DataFrame(rows).to_csv("ordering.csv", index=False)
    pd.DataFrame(examples).sort_values("min_z", ascending=False).to_csv("witness.csv", index=False)
    pd.DataFrame(ns).to_csv("simulations.csv", index=False)
    np.savez_compressed("sim.npz", **sim)
