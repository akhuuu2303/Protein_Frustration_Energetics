"""Fixed-geometry AWSEM-derived contact potential, scoring and additive residuals."""

import hashlib
import json
import zipfile

import numpy as np

from mapping import D, structure

whl = D / "frustratometer-0.3.2-py3-none-any.whl"
assert (
    hashlib.sha256(whl.read_bytes()).hexdigest()
    == "02929f1e39a241dc72e01108aa6eb46d80e6e03a9079e9d39b8f350a46ecdf84"
)
param = json.loads(zipfile.ZipFile(whl).read("frustratometer/data/AWSEM_2015.json"))
B = "".join(param["alphabet"])
assert B == "ARNDCQEGHILKMFPSTWYV"
arr = np.array(param["gamma_array"])
bur = arr[:60].reshape(3, 20)
q = np.array([int(a in "KR") - int(a in "DE") for a in B])
G = np.concatenate([arr[60:].reshape(3, 20, 20), [-np.outer(q, q)]])
assert np.allclose(G, G.transpose(0, 2, 1))


def potential(seq, d, elec=True):
    x = np.array(list(map(B.index, seq)))
    sep = np.abs(np.subtract.outer(np.arange(len(x)), np.arange(len(x))))

    def gate(lo, hi):
        return 0.25 * (1 + np.tanh(5 * (d - lo))) * (1 + np.tanh(5 * (hi - d)))

    r = (gate(4.5, 6.5) * (sep >= 2)).sum(1)
    a = r[:, None] - np.arange(0, 9, 3)
    h = 2.092 * (np.tanh(4 * a) + np.tanh(4 * (3 - a))) @ bur
    water = np.outer(*([0.5 * (1 - np.tanh(7 * (r - 2.6)))] * 2))
    mask = 4.184 * ((sep >= 3) & (d <= 9.5))
    s = gate(6.5, 9.5) * mask
    coef = np.stack(
        [
            gate(4.5, 6.5) * mask,
            s * (1 - water),
            s * water,
            17.3636 * np.exp(-d / 10) / (d + 1e-6) * (sep >= 1) * elec,
        ],
        axis=-1,
    )
    fields = h + np.einsum("ijk,kaj->ia", coef, G[:, :, x])
    return x, h, coef, fields, r


def score(p, i, j):
    x, h, c, v, r = p
    J = np.einsum("k,kab->ab", c[i, j], G)
    return J + (v[i] - J[:, x[j]])[:, None] + (v[j] - J[x[i], :])[None, :]


def zval(m, ix, w):
    mu = (m * w).sum()
    return (m[ix] - mu) / np.sqrt(((m - mu) ** 2 * w).sum())


def residual(y, i, j, w=None):
    n = 20
    X = np.hstack((np.eye(n)[i], np.eye(n)[j]))
    if w is None:
        w = np.ones(len(y))
    Z = X.T * w
    return y - X @ (np.linalg.pinv(Z @ X, hermitian=True) @ (Z @ y))


def corr(x, y):
    a = x - x.mean()
    b = y - y.mean()
    return (a @ b) / np.sqrt((a @ a) * (b @ b))


def mid(x, wt):
    return (np.sum(x < wt) + 0.5 * np.sum(x == wt)) / len(x)


def chem(a):
    return next(
        str(i) for i, s in enumerate(["KR", "DE", "WYF", "ILVMAC", "GP", "HSTNQ"]) if a in s
    )


def classpair(a):
    return "".join(sorted(map(chem, a)))


def test():
    i, j = np.indices((20, 20)).reshape(2, -1)
    assert np.max(np.abs(residual(3 * i - j, i, j))) < 1e-9
    keep = (i + j) % 3 != 1
    assert np.max(np.abs(residual((3 * i - j)[keep], i[keep], j[keep]))) < 1e-9
    u = np.array([[10.0, 1], [1, 10]])
    assert np.isclose(residual(u.flatten(), np.array([0, 0, 1, 1]), np.array([0, 1, 0, 1]))[0], 4.5)
    assert zval(u, (0, 0), np.ones((2, 2)) / 4) > 0 and u[1, 1] - u[1, 0] - u[0, 1] + u[0, 0] == 18
    assert mid(np.array([1, 2, 2, 3]), 2) == 0.5
    seq, ids, d, conf = structure("2KCM.pdb")
    assert seq[7] + seq[37] == "YE" and ids[7] == "A:8"
    p = potential(seq, d)
    x, h, c, v, r = p

    def total(s):
        return h[np.arange(len(s)), s].sum() + 0.5 * np.einsum(
            "ijk,kij->", c, G[:, s[:, None], s[None, :]]
        )

    m = score(p, 7, 37)
    assert np.allclose(m, score(p, 37, 7).T)
    errs = []
    for a, b in np.ndindex(20, 20):
        y = x.copy()
        y[7] = a
        y[37] = b
        errs.append(abs(total(y) - total(x) - (m[a, b] - m[x[7], x[37]])))
    print("400 full-score differences max error", max(errs), flush=True)
    assert max(errs) < 1e-8


if __name__ == "__main__":
    test()
    np.save("fixed.npy", G)  # read by links2.py
