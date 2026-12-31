"""Structural gain for cross-protease and single-protease swap amplitudes."""

import pandas as pd

from subsets2c import amplitudes, check_reference, structural_gain
from test2c import B

sets = ["", "KR", "FWY", "FKRWY"] + list(B)
Y, N = amplitudes(sets, single=True)
check_reference(Y[:, 3, 0], N[:, 3])
base, gain = structural_gain(Y.reshape(len(Y), -1))
r = pd.DataFrame(gain.reshape(-1, 3), columns=["cross", "trypsin", "chymo"])
r["relative"] = gain[::3] / base[::3]
r.insert(0, "omitted", sets)
r.to_csv("channels2c.csv", index=False)
print(r.round(6))
g = pd.read_csv("alphabet2c.csv")
q = g.iloc[1:]
q = q[(abs(q.coverage - g.coverage[0]) <= 2) & (q.below80 == 0)]
print("matched", len(q), sum(q.gain <= g.gain[0]), q.gain.median())
