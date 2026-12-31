"""Check mutation labels, sequences and stabilities against the published figure table."""

import pandas as pd

d = pd.read_pickle("pairs.pkl")
p = d.mut_type.str.extract(r"^([A-Z])(\d+)([A-Z]):([A-Z])(\d+)([A-Z])$")
p.columns = ["a", "i", "u", "b", "j", "v"]
p[["i", "j"]] = p[["i", "j"]].astype(int)
d = d.join(p)
A = "QENHDRKTSAGMCLVIWYFP"
d["aa1"] = d.u.map(A.index)
d["aa2"] = d.v.map(A.index)
f = pd.read_pickle("fig.pkl").rename(columns={"dboule_mut_name": "pair_name"})
print(d.groupby("pair_name")[["a", "i", "b", "j"]].nunique().max())
print(d.WT_cluster.value_counts(dropna=False).head())
print(d[["deltaG", "deltaG_95CI"]].dtypes)
k = ["pair_name", "aa1", "aa2"]
m = d.merge(f, on=k, how="outer", indicator=True)
m["diff"] = (m.deltaG.clip(-1, 5) - m.dG).abs()
print(
    m._merge.value_counts(),
    m["diff"].describe(),
    m[m["diff"] > 1e-6].head(4)[["name", "deltaG", "dG", "diff"]],
)
print(
    "curated unmatched figure", len(m[(m._merge == "right_only") & m.pair_name.isin(d.pair_name)])
)
print("unique", len(d.drop_duplicates(k)), "true doubles", ((d.a != d.u) & (d.b != d.v)).sum())
s = pd.read_pickle("Single.pkl").set_index("name").aa_seq.to_dict()
print("missing", set(d.WT_name) - s.keys())


def valid(t):
    seq = s.get(t.WT_name, "")
    if len(seq) < max(t.i, t.j):
        return "badlength"
    if seq[t.i - 1] != t.a or seq[t.j - 1] != t.b:
        return "wt"
    test = list(seq)
    test[t.i - 1] = t.u
    test[t.j - 1] = t.v
    return "ok" if "".join(test) == t.aa_seq else "seq"


d["check"] = [valid(t) for t in d.itertuples()]
print(d.check.value_counts(), d[d.check != "ok"].pair_name.unique()[:10])
print("groups", d.groupby("pair_name").WT_cluster.first().value_counts().head())
d.to_pickle("encoded.pkl")
print(d.groupby("pair_name").first().reset_index().duplicated(["WT_name", "i", "j"]).sum())
