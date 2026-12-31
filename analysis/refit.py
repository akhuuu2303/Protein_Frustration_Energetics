"""Refit the two published anchor grids and bootstrap their cells with NUTS."""

import time

import numpy as np
import pandas as pd
from numba import njit, prange, set_num_threads

from nuts import A, chain

set_num_threads(4)


@njit(parallel=True)
def bootstrap(y, n, seed):
    r = np.zeros((n, 41))
    for l in prange(n):
        np.random.seed(seed + l)
        w = np.zeros(400)
        for j in range(400):
            w[np.random.randint(400)] += 1
        o, d = chain(y, w.reshape(20, 20), seed + 2000 + l, 100, 50)
        for j in range(40):
            r[l, j] = np.median(o[:, j])
        r[l, 40] = d
    return r


def mat(m):
    return np.clip(m[:, :20, None] + m[:, None, 20:40], -1, 5)


if __name__ == "__main__":
    start = time.time()
    x = pd.read_pickle("fig.pkl")
    data = []
    for ix, (name, targets) in enumerate(
        [
            ("2KCM.pdb_hnet0", [("YE", 1.6, 0.2), ("KW", 1.4, 0.2)]),
            ("1QKX.pdb_dmutv5_10Y:52Y", [("YY", 1.0, 0.2), ("HK", 2.5, 0.4)]),
        ]
    ):
        f = x[x.dboule_mut_name == name]

        def grid(k):
            return f.pivot(index="aa1", columns="aa2", values=k).values.copy(order="C")

        y = grid("dG")
        assert np.isfinite(y).all() and y.shape == (20, 20)
        out = [chain(y, np.ones_like(y), 100 + ix * 10 + i, 400, 1000) for i in range(4)]
        hats = mat(np.array([np.median(v, axis=0) for v, d in out]))
        mu = mat(np.median(np.vstack([v for v, d in out]), axis=0)[None])[0]
        print(
            name,
            "rmse",
            np.mean((mu - grid("recon_dG")) ** 2) ** 0.5,
            "div",
            sum(d for v, d in out),
            time.time() - start,
            flush=True,
        )
        r = bootstrap(y, 1000, 10000 + ix * 5000)
        np.savez_compressed(
            "fit" + str(ix) + ".npz", boot=r, chains=np.stack([v for v, d in out]), expected=mu
        )
        for aa, p, psd in targets:
            i, j = map(A.index, aa)
            vals = y[i, j] - mat(r)[:, i, j]
            data.append(
                dict(
                    pair=name,
                    aa=aa,
                    paper=p,
                    paper_sd=psd,
                    table=grid("thermo_dynamics")[i, j],
                    refit=y[i, j] - mu[i, j],
                    chain_sd=hats[:, i, j].std(ddof=1),
                    boot50_mean=vals[:50].mean(),
                    boot50_sd=vals[:50].std(ddof=1),
                    boot1000_mean=vals.mean(),
                    boot1000_sd=vals.std(ddof=1),
                    boot_divergences=r[:, 40].sum(),
                    matrix_rmse=np.mean((mu - grid("recon_dG")) ** 2) ** 0.5,
                )
            )
        print(data[-2:], time.time() - start, flush=True)
        pd.DataFrame(data).to_csv("replication.csv", index=False)
