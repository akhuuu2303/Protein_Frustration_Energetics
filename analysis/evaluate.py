"""Score every eligible pair and all background contacts with the model."""

import time
from pathlib import Path

import numpy as np
import pandas as pd

from mapping import structure
from model import B, G, classpair, corr, mid, potential, residual, score, zval

t0 = time.perf_counter()
m = pd.read_csv("mapping.csv")
z = pd.read_pickle("aligned.pkl")
e = m[m.include].copy()
e["outer"] = e.distance >= 6.5
pilot = ["2KCM.pdb_hnet0", "1QKX.pdb_dmutv5_10Y:52Y"]
used = set(e[e.pair.isin(pilot)].domain)
pool = [
    list(g.sample(frac=1, random_state=20261229).itertuples())
    for _, g in e.groupby(["stratum", "outer"])
]
while len(pilot) < 16:
    for v in pool:
        while v:
            a = v.pop()
            if a.domain not in used:
                pilot.append(a.pair)
                used.add(a.domain)
                break
        if len(pilot) == 16:
            break
Path("subset.txt").write_text("\n".join(pilot))
out = []
back = []
mats = {}
aligned = []
for name, group in m.groupby("domain"):
    seq, ids, d, conf = structure(name)
    p = potential(seq, d)
    pn = potential(seq, d, False)
    x, h, c, v, r = p
    w = np.bincount(x, minlength=20) / len(seq)
    w = np.outer(w, w)
    sep = np.arange(len(x))
    select = {(a.i - 1, a.j - 1) for a in group.itertuples()}
    eligible = (d <= 9.5) & (sep[None, :] - sep[:, None] >= 3)
    for i, j in zip(*np.where(eligible)):
        mat = score(p, i, j)
        nat = x[i], x[j]
        aa = seq[i] + seq[j]
        back.append(
            (
                name,
                i + 1,
                j + 1,
                aa,
                classpair(aa),
                d[i, j],
                j - i,
                (r[i] + r[j]) / 2,
                min(conf[i], conf[j]),
                (i, j) in select,
                zval(mat, nat, w),
            )
        )
    if not group.include.any():
        continue
    plus = potential(seq, d * 1.02)
    minus = potential(seq, d * 0.98)
    for t in group[group.include].itertuples():
        i, j = t.i - 1, t.j - 1
        nat = x[i], x[j]
        a = z[z.pair_name == t.pair].copy()
        assert a.verified.all()
        u, vv = a.u.map(B.index).values, a.v.map(B.index).values
        k = np.where((u == x[i]) & (vv == x[j]))[0].item()
        exp = a.dG.values
        g = a.thermo_dynamics.values
        assert np.isclose(g[k], t.wt_coupling)
        mat = score(p, i, j)
        S = mat[u, vv]
        R = residual(S, u, vv)
        R0 = residual(G[0, u, vv], u, vv)
        Rq = residual(G[3, u, vv], u, vv)
        no = score(pn, i, j)
        low = score(minus, i, j)
        hi = score(plus, i, j)
        keep = (exp > -1) & (exp < 5)
        ci = a.deltaG_95CI.values
        clean = keep & (ci < 0.5)

        def sym(idx):
            if idx.sum() < 100:
                return np.nan
            return corr(residual(exp[idx], u[idx], vv[idx]), residual(S[idx], u[idx], vv[idx]))

        weight = 1 / np.maximum(ci, 0.15) ** 2
        wexp = residual(exp, u, vv, weight)
        wcomp = residual(S, u, vv, weight)
        nonwt = (u != x[i]) & (vv != x[j])
        out.append(
            dict(
                pair=t.pair,
                pilot=t.pair in pilot,
                Z=zval(mat, nat, w),
                Z_equal=zval(mat, nat, np.ones((20, 20)) / 400),
                Z_noelec=zval(no, nat, w),
                Z_expand=zval(hi, nat, w),
                Z_contract=zval(low, nat, w),
                exp_pct=mid(exp, exp[k]),
                model_pct=mid(S, S[k]),
                native_R=R[k],
                matrix_r=corr(g, R),
                direct_r=corr(g, R0),
                charge_r=corr(g, Rq),
                noelec_r=corr(g, residual(no[u, vv], u, vv)),
                full_r=corr(exp, S),
                interior_r=sym(keep),
                clean_r=sym(clean),
                weighted_r=corr(wexp, wcomp),
                doubles_r=sym(nonwt),
                linear_r=sym(np.ones(len(g), bool)),
                expand_r=corr(g, residual(hi[u, vv], u, vv)),
                contract_r=corr(g, residual(low[u, vv], u, vv)),
                packing=(r[i] + r[j]) / 2,
                charge=G[3, nat[0], nat[1]],
                chem=classpair(t.aa),
                ci_clean_n=clean.sum(),
            )
        )
        a["model_S"] = S
        a["model_R"] = R
        a["direct_R"] = R0
        aligned.append(a)
        mats[t.pair] = mat
print("compute seconds", time.perf_counter() - t0, flush=True)
np.savez_compressed("matrices.npz", **mats)
pd.concat(aligned).to_pickle("scored.pkl")
b = pd.DataFrame(
    back, columns="domain i j aa chem distance sep packing confidence selected Z".split()
)
b.to_csv("background.csv.gz", index=False)
o = m.merge(pd.DataFrame(out), on="pair")
o.to_csv("results.csv", index=False)
print(o.groupby("pilot").size(), o.cluster.nunique(), o.domain.nunique())
print(
    o[o.pilot][["pair", "Z", "exp_pct", "wt_coupling", "matrix_r", "direct_r"]]
    .round(3)
    .to_string(index=False)
)
print(b.groupby("selected").Z.describe())
print(
    o[["Z", "exp_pct", "wt_coupling", "matrix_r", "direct_r", "charge_r", "native_R", "model_pct"]]
    .corr(method="spearman")
    .round(3)
)
