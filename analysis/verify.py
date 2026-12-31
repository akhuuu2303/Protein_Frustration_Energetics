"""Compare against three published pure numerical functions, without installing ProDy."""

import ast
import typing
import zipfile

import numpy as np
import pandas as pd

from mapping import structure
from model import B, G, potential, score, test, whl, zval

test()
source = zipfile.ZipFile(whl).read("frustratometer/frustration/frustration.py")
mod = ast.parse(source)
names = [
    "compute_mutational_decoy_energy_fluctuation",
    "compute_contact_freq",
    "compute_pair_frustration",
]
mod.body = [n for n in mod.body if isinstance(n, ast.FunctionDef) and n.name in names]
assert len(mod.body) == 3
Q = "-ACDEFGHIKLMNPQRSTVWY"
scope = {"np": np, "Union": typing.Union, "_AA": Q}
exec(compile(mod, "pinned_frustratometer_0.3.2", "exec"), scope)
order = [B.index(a) for a in Q[1:]]
for domain in ["2KCM.pdb", "1QKX.pdb"]:
    seq, ids, d, conf = structure(domain)
    p = potential(seq, d)
    x, h, c, v, r = p
    J = np.einsum("ijk,kab->ijab", c, G)
    pot = {
        "h": np.pad(h[:, order], ((0, 0), (1, 0))),
        "J": np.pad(J[:, :, order, :][:, :, :, order], ((0, 0), (0, 0), (1, 0), (1, 0))),
    }
    mask = d > 0
    dec = scope[names[0]](seq, pot, mask)
    freq = scope[names[1]](seq)
    z = scope[names[2]](dec, freq, correction=1e-15)
    err = []
    errZ = []
    for i, j in zip(*np.where(np.triu(d <= 9.5, 3))):
        s = score(p, i, j)[np.ix_(order, order)]
        idx = Q.index(seq[i]) - 1, Q.index(seq[j]) - 1
        err.append(np.max(abs(s[idx] - s - dec[i, j, 1:, 1:])))
        errZ.append(abs(zval(s, idx, freq[1:, 1:]) - z[i, j]))
    print(domain, len(err), "max decoy and Z errors", max(err), max(errZ))
    assert max(err) < 1e-4 and max(errZ) < 1e-4
m = pd.read_csv("mapping.csv")
o = pd.read_csv("extended.csv")
assert len(o) == 282 and o.pilot.sum() == 16 and o.domain.nunique() == 112
assert (
    len(m) == 559 and m.verified.sum() == 209684 and m.exact.all() and (m.verified == m.cells).all()
)
assert (m.wt_meta - m.wt_coupling).abs().max() < 1e-6
assert not o.duplicated(["domain", "i", "j"]).any()
r = pd.read_csv("replication.csv")
assert (r.matrix_rmse < 0.1).all() and ((r.boot1000_sd - r.paper_sd).abs() < 0.1).all()
print("Checks passed")
