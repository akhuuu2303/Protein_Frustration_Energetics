"""Approximate two-site side-chain repacking on 24 complete grids."""

import hashlib
import pickle
import time
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB.PICIO import read_PIC_seq
from Bio.PDB.vectors import Vector, calc_dihedral
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils import seq3
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation
from scipy.special import logsumexp

from atoms import atoms, bb, unit
from model import B, corr, residual
from terms import ci, grid, o


class Plain(pickle.Unpickler):
    def find_class(self, *args):
        raise ValueError()


L = Path.home() / "Desktop/pymol/pymol2/share/pymol/data/chempy/sidechains/sc_bb_dep.pkl"
lib = Plain(L.open("rb"), encoding="latin1").load()


def dih(*a):
    return np.degrees(calc_dihedral(*[Vector(x) for x in a]))


def frame(r):
    u = unit(r["CB"] - r["CA"])
    v = unit(np.cross(u, r["N"] - r["CA"]))
    return np.array([u, v, np.cross(u, v)])


@lru_cache(None)
def template(letter):
    p = read_PIC_seq(SeqRecord(Seq("G" + letter + "G"), id="1abc:A"))
    p.internal_to_atom_coordinates()
    r = list(p.get_residues())[1]
    return {a.name: a.coord.copy() for a in r}


def variants(letter, phi, psi):
    if letter in "AG":
        return [dict(FREQ=1.0)]
    keys = [k for k in lib if k[0] == seq3(letter).upper()]
    key = min(
        keys,
        key=lambda k: ((k[1] - phi + 180) % 360 - 180) ** 2 + ((k[2] - psi + 180) % 360 - 180) ** 2,
    )
    return sorted(lib[key], key=lambda r: -r["FREQ"])[:10]


def rotate(r, rot):
    xyz = {k: v.copy() for k, v in r.items()}
    order = {"CA": 0, "CB": 1, "CG": 2, "CG1": 2, "CD": 3, "SD": 3, "NE": 4}
    for key in sorted([k for k in rot if k != "FREQ"], key=lambda k: order[k[1]]):
        a, b, c, d = [k.split("+")[0] for k in key]
        delta = rot[key] - dih(xyz[a], xyz[b], xyz[c], xyz[d])
        R = Rotation.from_rotvec(unit(xyz[c] - xyz[b]) * np.radians(delta))
        blocked = bb | {b, c}
        front = [c]
        move = set()
        while front:
            u = front.pop()
            for v in r:
                if v not in blocked and v not in move and np.linalg.norm(r[u] - r[v]) < 1.94:
                    move.add(v)
                    front.append(v)
        for k in move:
            xyz[k] = xyz[c] + R.apply(xyz[k] - xyz[c])
        assert abs((dih(xyz[a], xyz[b], xyz[c], xyz[d]) - rot[key] + 180) % 360 - 180) < 0.05
    return xyz


def atomfeat(aa, k):
    charge = {
        "KNZ": 1,
        "RNH1": 0.5,
        "RNH2": 0.5,
        "DOD1": -0.5,
        "DOD2": -0.5,
        "EOE1": -0.5,
        "EOE2": -0.5,
    }.get(aa + k, 0)
    return [
        {"C": 1.75, "O": 1.52, "N": 1.55, "S": 1.8}[k[0]],
        charge,
        int(k[0] == "O"),
        int(k[0] == "N"),
    ]


def describe(entries):
    return np.array([a[2] for a in entries]).reshape(-1, 3), np.array(
        [atomfeat(a, k) for a, k, x in entries]
    ).reshape(-1, 4)


def pair_energy(A, C):
    x, f = A
    y, g = C
    r = cdist(x, y)
    h = f[:, 2, None] * g[None, :, 3] + f[:, 3, None] * g[None, :, 2]
    v = f[:, 0, None] + g[None, :, 0] - 0.3 * h
    # A soft overlap cost, short-range attraction and screened point charges. Proxy units only.
    ster = 4 * np.maximum(v - r, 0) ** 2
    e = (
        ster
        - 0.09 * np.exp(-(((r - v - 0.35) / 0.8) ** 2))
        - 0.55 * h * np.exp(-(((r - 2.9) / 0.45) ** 2))
        + 4.15 * f[:, 1, None] * g[None, :, 1] * np.exp(-r / 10) / np.maximum(r, 2.0)
    )
    return np.array([e.sum(), ster.sum()])


def states(t, i, j):
    res = atoms(t.domain)
    r = res[i]
    seq = t.sequence
    phi = dih(res[i - 1]["C"], r["N"], r["CA"], r["C"]) if i else -65
    psi = dih(r["N"], r["CA"], r["C"], res[i + 1]["N"]) if i + 1 < len(seq) else -40
    if "CB" not in r:
        b = r["CA"] - r["N"]
        c = r["C"] - r["CA"]
        r = {**r, "CB": r["CA"] - 0.58273431 * np.cross(b, c) + 0.56802827 * b - 0.54067466 * c}
    env = describe(
        [
            (seq[l], k, a)
            for l, R in enumerate(res)
            for k, a in R.items()
            if l != i and (l != j or k in bb) and np.linalg.norm(a - r["CA"]) < 13
        ]
    )
    result = []
    for aa in B:
        entry = []
        for rot in variants(aa, phi, psi):
            if aa == "G":
                atoms_new = []
            else:
                tmp = rotate(template(aa), rot)
                M = frame(tmp).T @ frame(r)
                atoms_new = [
                    (aa, k, (v - tmp["CB"]) @ M + r["CB"]) for k, v in tmp.items() if k not in bb
                ]
                assert np.linalg.norm(dict((k, v) for _, k, v in atoms_new)["CB"] - r["CB"]) < 1e-6
            A = describe(atoms_new)
            E = pair_energy(A, env) - 0.35 * np.log(max(rot["FREQ"], 1e-8))
            entry.append((A, E))
        result.append(entry)
    return result


def optimize(t):
    i = t.i - 1
    j = t.j - 1
    a = states(t, i, j)
    b = states(t, j, i)
    m = np.zeros((2, 6, 20, 20))
    for x, u in enumerate(a):
        for y, v in enumerate(b):
            P = np.array([[pair_energy(f, h) for h, _ in v] for f, _ in u])
            for k in [0, 1]:
                e = np.array([z[k] for _, z in u])
                g = np.array([z[k] for _, z in v])
                E = e[:, None] + g[None, :] + P[:, :, k]
                p = e.argmin(), g.argmin()
                opt = np.unravel_index(E.argmin(), E.shape)
                m[k, :, x, y] = [
                    -E[p],
                    -E[opt],
                    0.6 * logsumexp(-E / 0.6),
                    float(p != opt),
                    P[p][1],
                    P[opt][1],
                ]
    assert (m[:, 1] >= m[:, 0] - 1e-9).all()
    return m


def choose():
    g = o[o.cells == 400].sample(frac=1, random_state=30122026)
    chosen = []
    for outer in [True, False]:
        for t in g[(g.distance >= 6.5) == outer].itertuples():
            if t.cluster not in [c.cluster for c in chosen]:
                chosen.append(t)
            if len(chosen) == (12 if outer else 24):
                break
    assert len(set(c.cluster for c in chosen)) == 24
    return chosen


if __name__ == "__main__":
    print("library SHA256", hashlib.sha256(L.read_bytes()).hexdigest(), flush=True)
    rows = []
    arrays = {}
    start = time.time()
    for t in choose():
        M = optimize(t)
        arrays[t.pair] = M
        g, u, v, y = grid(t)
        rec = dict(
            pair=t.pair,
            cluster=t.cluster,
            domain=t.domain,
            dist=t.distance,
            awsem=t.matrix_r,
            charge=t.charge_r,
            empirical=t.empirical_r,
        )
        for n, k in enumerate(["atom", "steric"]):
            for j, method in enumerate(["fixed", "joint", "soft"]):
                s = M[n, j, u, v]
                R = residual(s, u, v)
                rec[k + "_" + method] = corr(y, R) if np.std(R) > 1e-9 else 0.0
                good = ~np.isin(u, [B.index("P"), B.index("G")]) & ~np.isin(
                    v, [B.index("P"), B.index("G")]
                )
                rec[k + "_" + method + "_noPG"] = (
                    corr(residual(y[good], u[good], v[good]), residual(s[good], u[good], v[good]))
                    if np.std(R) > 1e-9
                    else 0.0
                )
            rec[k + "_switch"] = M[n, 3].mean()
            rec[k + "_clash0"] = M[n, 4].mean()
            rec[k + "_clash1"] = M[n, 5].mean()
        rows.append(rec)
        print(len(rows), t.pair, round(time.time() - start, 1), flush=True)
    z = pd.DataFrame(rows)
    z["delta"] = z.atom_joint - z.atom_fixed
    z["delta_noPG"] = z.atom_joint_noPG - z.atom_fixed_noPG
    z["vs_charge"] = z.atom_joint - z.charge
    z["vs_awsem"] = z.atom_joint - z.awsem
    z.to_csv("packing_pairs.csv", index=False)
    np.savez_compressed("packing_matrices.npz", **arrays)
    s = ci(z, list(z.columns[4:]))
    print(s.round(4))
    s.to_csv("packing.csv")
