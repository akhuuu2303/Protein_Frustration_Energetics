"""Compute structural and assay features for each balanced grid."""

import hashlib
import zipfile
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

from links2 import B, cl, grids
from order2 import calc, masks

path = Path.home() / "Downloads" / "AlphaFold_model_PDBs.zip"
assert (
    hashlib.sha256(path.read_bytes()).hexdigest()
    == "70c6da80c91493b603d4319a16b1f59be0f261dfd2079f0c8710ccb49829575d"
)
db = zipfile.ZipFile(path)
N = 240
z = 1 - 2 * (np.arange(N) + 0.5) / N
ang = np.arange(N) * np.pi * (3 - np.sqrt(5))
sphere = np.c_[np.sqrt(1 - z * z) * np.cos(ang), np.sqrt(1 - z * z) * np.sin(ang), z]


@lru_cache(None)
def structure(dom, seq):
    res = [{} for l in seq]
    for l in db.read("AlphaFold_model_PDBs/" + dom).decode().splitlines():
        if not l.startswith("ATOM"):
            continue
        name = l[12:16].strip()
        i = int(l[22:26]) - 1
        if name.startswith("H") or l[76:78].strip() == "H":
            continue
        assert seq1(l[17:20]) == seq[i] and name not in res[i]
        res[i][name] = np.array([float(l[k : k + 8]) for k in [30, 38, 46]])
    ca = np.array([r["CA"] for r in res])
    cb = np.array([r.get("CB", r["CA"]) for r in res])
    adj = (cdist(ca, ca) < 8.0).astype(float)
    K = np.diag(adj.sum(1)) - adj
    assert np.linalg.matrix_rank(K) == len(seq) - 1
    flex = np.linalg.pinv(K, hermitian=True).diagonal()
    ids = np.array([idx for idx, r in enumerate(res) for n in r])
    xyz = np.array([v for r in res for v in r.values()])
    names = np.array([n for r in res for n in r])
    sc = ~np.isin(names, ["CA", "C", "N", "O", "OXT"]) | np.array(
        [seq[k] == "G" and n == "CA" for k, n in zip(ids, names)]
    )
    ch = np.array([n[0] for n in names])
    R = np.array([dict(C=1.7, N=1.55, O=1.52, S=1.8)[n] + 1.4 for n in ch])
    dist = cdist(xyz, xyz)
    np.fill_diagonal(dist, 1e6)

    @lru_cache(None)
    def site(i):
        a = ids == i
        sa = a & sc
        dd = dist[a]
        gap = np.array([dd[:, ids == j].min() for j in range(len(seq))])
        no = np.zeros(len(seq), bool)
        for x, y in [("N", "O"), ("O", "N")]:
            row = sa & (ch == x)
            if row.any():
                no[ids[(dist[row].min(0) < 3.5) & (ch == y)]] = True
        area = iso = 0.0
        for k in np.flatnonzero(a):
            near = dist[k] < (R[k] + R)
            buried = cdist(xyz[k] + R[k] * sphere, xyz[near]) < R[near]
            area += R[k] ** 2 * (~buried.any(1)).mean()
            iso += R[k] ** 2 * (~buried[:, ids[near] == i].any(1)).mean()
        return gap, no, area / iso, np.linalg.norm(xyz[sa] - ca[i], axis=1).max(), sa

    return site, cb, flex, dist


def geom(t):
    seq = t.sequence
    i = t.i - 1
    j = t.j - 1
    site, cb, flex, dist = structure(t.domain, seq)
    a, x, u, b, s = site(i)
    d, y, v, e, r = site(j)
    assert seq[i] + seq[j] == t.aa and abs(np.linalg.norm(cb[i] - cb[j]) - t.distance) < 1e-5
    pos = np.arange(len(seq))
    valid = (pos != i) & (pos != j)
    charge = np.array([int(l in "KR") - int(l in "DE") for l in seq])

    def field(l):
        h = np.linalg.norm(cb[valid] - cb[l], axis=1)
        return charge[valid] @ (np.exp(-h / 10) / h)

    cls = cl[[B.index(l) for l in seq]]

    def hist(h):
        y = np.bincount(cls[h], minlength=6) + 0.5
        return y / y.sum()

    z = dict(
        exposure=abs(u - v),
        reach=abs(b - e),
        field=abs(field(i) - field(j)),
        mobility=abs(np.log(flex[i] / flex[j])),
        NOshared=int((x & y & valid & (abs(pos - i) > 1) & (abs(pos - j) > 1)).sum()),
    )
    for rad, suf in [(4.0, "_4"), (4.5, ""), (5.0, "_5")]:
        l = (a < rad) & valid & (abs(pos - i) > 1)
        m = (d < rad) & valid & (abs(pos - j) > 1)
        common = (l & m).sum()
        vals = dict(
            shared=common,
            overlap=common / max(1, (l | m).sum()),
            chemDiff=abs(hist(l) - hist(m)).sum() / 2,
            imbalance=abs(int(l.sum()) - int(m.sum())),
            contacts=np.log1p((dist[s][:, r] < rad).sum()),
        )
        z.update({k + suf: w for k, w in vals.items()})
    return z


if __name__ == "__main__":
    o = pd.read_csv("extended.csv", keep_default_na=False)
    out = []
    fit = np.load("fitted.npz")
    for k, meta, M, i, j in grids():
        t = o.iloc[k]
        assert t.pair == meta["pair"]
        R = geom(t)
        F = fit[t.pair]
        for kind in ["all", "strict", "exclude", "noNative"]:
            Q = M.copy()
            if kind == "noNative":
                Q[:, [B.index(l) for l in t.aa], :] = np.nan
            mask = masks(Q, kind)
            if mask.sum() < (80 if kind == "exclude" else 150):
                continue
            T, w, _ = calc(Q, kind)
            ii, jj = np.where(np.triu(mask, 1))
            delta = F[:, ii, jj] - F[:, jj, ii]
            g = M[:2, mask]
            width = M[2:, mask]
            out.append(
                dict(
                    meta,
                    **R,
                    mode=kind,
                    i=t.i,
                    j=t.j,
                    aa=t.aa,
                    distance=t.distance,
                    pack=t.packing,
                    logsep=np.log(t.sep),
                    length=len(t.sequence),
                    confidence=t.min_plddt,
                    hnet=int(t.stratum == "hnet"),
                    coverage=len(T),
                    precision=np.log(np.median(width)),
                    wide=np.log(np.quantile(width, 0.9)),
                    level=g.mean(),
                    spread=g.std(),
                    limits=np.mean((g < -0.5) | (g > 4.5)),
                    disagree=np.median(abs(g[0] - g[1])),
                    ties=np.mean(abs(delta) < 0.2),
                    robust=w[4],
                    same=w[3],
                )
            )
    f = pd.DataFrame(out)
    old = pd.read_csv("ordering.csv")
    c = f.merge(old, on=["mode", "pair"], validate="one_to_one")
    assert (
        len(c) == len(old)
        and (c.robust_x == c.robust_y).all()
        and (c.coverage == c.triangles).all()
    )
    a = f[f["mode"] == "all"].merge(pd.read_csv("geometry.csv"), on="pair")
    assert np.allclose(a.contacts, a.contact_count)
    f.to_csv("features2c.csv", index=False)
    print(f.groupby("mode").size())
    print(a.describe().T.iloc[:10])
