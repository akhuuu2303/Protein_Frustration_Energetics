"""Map mutant pairs to structure coordinates and apply the eligibility rules."""

import zipfile
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

D = Path.home() / "Downloads"
A = "QENHDRKTSAGMCLVIWYFP"
pdb = zipfile.ZipFile(D / "AlphaFold_model_PDBs.zip")


@lru_cache(None)
def structure(name):
    key = "AlphaFold_model_PDBs/" + name
    if key not in pdb.namelist():
        return None
    l = [
        l
        for l in pdb.read(key).decode().splitlines()
        if l.startswith("ATOM") and l[12:16].strip() == ("CA" if l[17:20] == "GLY" else "CB")
    ]
    seq = "".join(seq1(x[17:20]) for x in l)
    xyz = np.array([[float(x[k : k + 8]) for k in [30, 38, 46]] for x in l])
    return (
        seq,
        [x[21] + ":" + x[22:27].strip() for x in l],
        cdist(xyz, xyz),
        np.array([float(x[60:66]) for x in l]),
    )


if __name__ == "__main__":
    d = pd.read_pickle("encoded.pkl")
    assert (d.check == "ok").all()
    f = pd.read_pickle("fig.pkl").rename(columns={"dboule_mut_name": "pair_name"})
    assert (f.dG - f.recon_dG - f.thermo_dynamics).abs().max() < 3e-7
    seqs = pd.read_pickle("Single.pkl").set_index("name")
    meta = pd.read_pickle("Double.pkl").set_index("double_mut_name")
    key = ["pair_name", "aa1", "aa2"]
    e = d[~d.duplicated(key, False)].copy()
    ff = f[f.pair_name.isin(d.pair_name)].copy()
    print("unique non-repeated", len(e), "Fig subset", len(ff))
    groups = []
    for alph in [A, A.replace("C", "")]:
        t = ff.copy()
        t["u"] = t.aa1.map(dict(enumerate(alph)))
        t["v"] = t.aa2.map(dict(enumerate(alph)))
        t = t.merge(
            e[["pair_name", "u", "v", "deltaG", "deltaG_95CI"]],
            on=["pair_name", "u", "v"],
            how="left",
            validate="many_to_one",
        )
        t["verified"] = (t.deltaG.clip(-1, 5) - t.dG).abs() < 1e-6
        t["alphabet"] = alph
        groups.append(t)
    t = pd.concat(groups)
    checks = t.groupby(["pair_name", "alphabet"]).verified.agg(["sum", "size"]).reset_index()
    checks["ok"] = checks["sum"] == checks["size"]
    checks = checks.sort_values(["sum", "alphabet"], ascending=[False, False]).drop_duplicates(
        "pair_name"
    )
    t = t.merge(checks[["pair_name", "alphabet"]], on=["pair_name", "alphabet"])
    print(checks.groupby(["alphabet", "ok"]).size(), t.verified.sum())
    print("errors", checks[~checks.ok].head(6))
    t.to_pickle("aligned.pkl")
    tab = d.groupby("pair_name").first()
    counts = d.groupby("pair_name").size()
    uniq = d.drop_duplicates(key).groupby("pair_name").size()
    rows = []
    for name, z in t.groupby("pair_name"):
        x = tab.loc[name]
        w = x.WT_name
        seq = seqs.loc[w, "aa_seq"]
        i, j = int(x.i) - 1, int(x.j) - 1
        assert seq[i] == x.a and seq[j] == x.b and i < j
        wt = z[(z.u == x.a) & (z.v == x.b)]
        native = wt.iloc[0] if len(wt) else None
        g = structure(w)
        same = g is not None and g[0] == seq
        dist = g[2][i, j] if same else np.nan
        conf = min(g[3][i], g[3][j]) if same else np.nan
        cut = ((z.dG <= -1) | (z.dG >= 5)).mean()
        contact = same and j - i >= 3 and dist <= 9.5
        reason = next(
            (
                r
                for flag, r in [
                    (g is None, "model unavailable"),
                    (not same, "sequence mismatch"),
                    (j - i < 3, "separation <3"),
                    (dist > 9.5, "distance >9.5"),
                    (conf < 70, "site pLDDT <70"),
                    (not z.verified.all(), "unverified matrix"),
                    (native is None, "WT cell missing"),
                    (len(z) < 350, "<350 cells"),
                    (cut > 0.25, ">25% clipped"),
                    (native is not None and not -1 < native.dG < 5, "WT clipped"),
                ]
                if flag
            ),
            "eligible",
        )
        rows.append(
            dict(
                pair=name,
                domain=w,
                cluster=x.WT_cluster,
                group=seqs.loc[w, "DMS_group"],
                i=i + 1,
                j=j + 1,
                aa=x.a + x.b,
                sequence=seq,
                model=w,
                exact=same,
                res_i=g[1][i] if same else "",
                res_j=g[1][j] if same else "",
                min_plddt=conf,
                distance=dist,
                sep=j - i,
                contact=contact,
                stratum="dmutv5" if "dmutv5" in name else "hnet",
                rows=counts[name],
                unique_cells=uniq[name],
                cells=len(z),
                alphabet=z.alphabet.iloc[0],
                verified=z.verified.sum(),
                clipped_fraction=cut,
                median_CI_width=z.deltaG_95CI.median(),
                wt_dG=native.dG if native is not None else np.nan,
                wt_coupling=native.thermo_dynamics if native is not None else np.nan,
                wt_meta=meta.loc[name, "wt_ep_dG"],
                reason=reason,
            )
        )
    m = pd.DataFrame(rows).sort_values(
        ["domain", "i", "j", "cells", "pair"], ascending=[True, True, True, False, True]
    )
    m.loc[
        (m.reason == "eligible")
        & m[m.reason == "eligible"]
        .duplicated(["domain", "i", "j"])
        .reindex(m.index, fill_value=False),
        "reason",
    ] = "repeat sites"
    m["include"] = m.reason.eq("eligible")
    print(
        m.reason.value_counts(),
        m.groupby("stratum").contact.agg(["sum", "size"]),
        m.exact.sum(),
        m[m.include].domain.nunique(),
    )
    print(
        m[m.domain.isin(["2KCM.pdb", "1QKX.pdb"])][
            ["pair", "reason", "distance", "min_plddt", "clipped_fraction"]
        ].to_string(index=False)
    )
    print("wt diff", (m.wt_meta - m.wt_coupling).abs().describe())
    print("triple", m.pair.str.contains("_3x_").sum(), m.pair.str.contains("_4x_").sum())
    print(m[~m.exact].domain.unique()[:10])
    m.to_csv("mapping.csv", index=False)
