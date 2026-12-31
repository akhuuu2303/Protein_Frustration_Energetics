"""Repeat the exchange test on G0/G1 clusters outside the 282 grids, in the same assay.

Uses the best-covered grid per domain and site pair, with >=150 balanced interior cells.
"""

import numpy as np
import pandas as pd

import exchange as ex
from terms import o
from tsuboyama import PROTEASE_COLUMNS, by_pair, read_pairs

ex.pack = {}
m = pd.read_csv("mapping.csv", dtype={"cluster": str})
z = m[~m.cluster.isin(m[m.include].cluster) & m.group.isin(["G0", "G1"])]
print(z.reason.value_counts())
assert not set(z.cluster) & set(o.cluster.astype(str))
ds = by_pair(read_pairs(z.pair, PROTEASE_COLUMNS))
f = z.sort_values(["unique_cells", "pair"], ascending=[False, True]).drop_duplicates(
    ["domain", "i", "j"]
)
print(len(z), len(f))
out = pd.DataFrame([r for t in f.itertuples() if (r := ex.measure(t, ds[t.pair], "all"))])
out["joint_anti"] = np.nan
out.to_csv("other_pairs.csv", index=False)
print(len(out), out.domain.nunique(), out.cluster.nunique(), out.n.sum(), (out.r_anti > 0).sum())
print(out.merge(f[["pair", "reason"]]).reason.value_counts())
b = ex.summarize(out)
b.to_csv("other.csv")
print(b)
