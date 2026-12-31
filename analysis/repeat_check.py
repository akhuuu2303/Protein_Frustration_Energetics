"""Look for repeated-series measurements of the surviving cycles."""

import numpy as np
import pandas as pd

from tsuboyama import PROTEASE_COLUMNS, read_pairs

d = pd.read_csv("cycle_stress.csv")
g = d[d.strict & (d.minRaw >= 1.96) & (d.maxU < 0.05) & (d.group == 0)]
m = pd.read_csv("mapping.csv")
keys = ["domain", "i", "j"]
h = g.merge(m[["pair"] + keys], on=["pair", "domain"]).merge(m[["pair"] + keys], on=keys)
h = h[h.pair_x != h.pair_y]
print(h.to_string())
s = read_pairs(h.pair_y, PROTEASE_COLUMNS)
for t in h.itertuples():
    a = s[s.pair_name == t.pair_y].set_index(["u", "v"])
    abc = t.abc
    print(t.pair_y, abc)
    for x, y in zip(abc, abc[1:] + abc[0]):
        if (x, y) not in a.index or (y, x) not in a.index:
            print("missing", x, y)
            continue
        print(x, y)
        for l in ["deltaG_t", "deltaG_c"]:
            u, v = a.loc[(x, y)], a.loc[(y, x)]
            print(l, u[l], v[l], 3.92 * (u[l] - v[l]) / np.hypot(u[l + "_95CI"], v[l + "_95CI"]))
