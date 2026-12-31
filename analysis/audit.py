"""Summarise the released double-mutant records and save the paired subset."""

import pandas as pd

x = pd.read_pickle("dat.pkl")
d = x[x.pair_name.notna()].copy()
print(
    len(d),
    d.WT_name.nunique(),
    d.WT_cluster.nunique(),
    d.groupby("pair_name").WT_name.nunique().value_counts(),
)
p = d.mut_type.str.extract(r"^([A-Z])(\d+)([A-Z]):([A-Z])(\d+)([A-Z])$")
print(d[p[0].isna()].mut_type.value_counts().head(), d.groupby("pair_name").size().describe())
print(d[d.pair_name.eq("2K52.pdb_hnet0")].tail(8)[["name", "mut_type", "WT_name"]])
print(d.pair_name.drop_duplicates().str.split(".pdb_").str[1].str.split("_").str[0].value_counts())
print(d[d.pair_name.str.contains("3x")].head(3).to_string(index=False))
print(x[x.mut_type.eq("wt")].groupby("WT_name").aa_seq.nunique().value_counts())
print(d.groupby("pair_name").size().index.difference(pd.read_pickle("fig.pkl").dboule_mut_name)[:6])
d.to_pickle("pairs.pkl")
print(pd.read_pickle("Single.pkl").shape)
