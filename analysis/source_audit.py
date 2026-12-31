"""Join fitted K50 values from the release to the analysed cells."""

import pandas as pd

from tsuboyama import read_release

c = (
    ["pair_name", "mut_type"]
    + [v + x for x in "tc" for v in ["log10_K50_", "log10_K50unfolded_", "deltaG_"]]
    + ["log10_K50_" + x + "_95CI" for x in "tc"]
)
p = pd.read_csv("protease.csv.gz")
s = read_release("Dataset2_Dataset3_", c, low_memory=False)
s = s[s.pair_name.isin(p.pair_name.unique())]
s = s[~s.duplicated(["pair_name", "mut_type"], False)]
g = p.merge(s, on=["pair_name", "mut_type"], validate="one_to_one", suffixes=["", "_new"])
assert len(g) == len(p)
for x in "tc":
    assert (g["deltaG_" + x] - g["deltaG_" + x + "_new"]).abs().max() < 1e-6
print(g.describe().T.to_string())
g.to_csv("assay.csv.gz", index=False)
