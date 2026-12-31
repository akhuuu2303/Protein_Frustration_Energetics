"""Extract atom-level contact geometry for each site pair."""

from functools import lru_cache

import numpy as np
import pandas as pd
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

from mapping import pdb, structure
from terms import o

bb = {"N", "C", "O", "CA", "OXT"}


@lru_cache(None)
def atoms(dom):
    seq = structure(dom)[0]
    res = [{} for x in seq]
    for l in pdb.read("AlphaFold_model_PDBs/" + dom).decode().splitlines():
        if not l.startswith("ATOM"):
            continue
        atom = l[12:16].strip()
        i = int(l[22:26]) - 1
        if l[76:78].strip() == "H" or atom.startswith("H"):
            continue
        assert seq1(l[17:20]) == seq[i]
        res[i][atom] = np.array([float(l[k : k + 8]) for k in (30, 38, 46)])
    return res


def unit(a):
    return a / np.linalg.norm(a)


def sc(r):
    return {k: v for k, v in r.items() if k not in bb} or {"CA": r["CA"]}


def geom(t):
    res = atoms(t.domain)
    i, j = t.i - 1, t.j - 1
    a, b = res[i], res[j]
    x, y = sc(a), sc(b)
    d = cdist(list(x.values()), list(y.values()))
    ab = unit(b["CA"] - a["CA"])
    f = unit(a["CB"] - a["CA"]) @ ab if "CB" in a else 0.0
    h = -unit(b["CB"] - b["CA"]) @ ab if "CB" in b else 0.0
    no = [d[l, m] for l, k in enumerate(x) for m, v in enumerate(y) if {k[0], v[0]} == {"N", "O"}]
    return [
        d.min(),
        min(no + [10]),
        int(len(no) > 0),
        f + h,
        min(f, h),
        np.log1p((d < 4.5).sum()),
        np.linalg.norm(b["CA"] - a["CA"]),
    ]


if __name__ == "__main__":
    df = pd.DataFrame(
        [geom(t) for t in o.itertuples()],
        columns="min_dist NO_dist NO_available facing face_min contact_count CA_dist".split(),
    )
    df.insert(0, "pair", o.pair)
    df.to_csv("geometry.csv", index=False)
    print(df.describe())
