"""Join protease-specific stabilities to the aligned cells and extract triple mutants."""

import pandas as pd

from tsuboyama import add_letters, read_release

cols = ["deltaG", "deltaG_t", "deltaG_c", "deltaG_95CI", "deltaG_t_95CI", "deltaG_c_95CI"]
s = read_release("Dataset2_Dataset3_", cols + ["pair_name", "mut_type"], low_memory=False)
s = add_letters(s[s.pair_name.notna()])
a = pd.read_csv("Aligned_cells.csv.gz")
b = a[["pair_name", "u", "v", "deltaG"]].merge(s, on=["pair_name", "u", "v"], validate="one_to_one")
assert len(b) == len(a) and abs(b.deltaG_x - b.deltaG_y).max() < 1e-5
print(b.describe().to_string(), flush=True)
b.to_csv("protease.csv.gz", index=False)
out = []
for c in read_release("Dataset1_", cols + ["name"], chunksize=50000):
    out.append(c[c.name.str.contains("_3x_", na=False)])
h = pd.concat(out)
h.to_csv("triple_raw.csv.gz", index=False)
print(h.shape, h.describe().to_string())
