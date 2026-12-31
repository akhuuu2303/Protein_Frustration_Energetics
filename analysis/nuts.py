"""Independent slice-based NUTS, Hoffman & Gelman algorithm 6. Diagonal change of variables."""

import numpy as np
from numba import njit, set_num_threads

set_num_threads(6)
A = "QENHDRKTSAGMCLVIWYFP"


@njit
def lp(q, y, w):
    g = np.zeros(41)
    if abs(q[40]) > 300:
        return -np.inf, g
    s = np.exp(q[40] * 0.04)
    f = -s - (w.sum() - 1) * q[40] * 0.04
    for i in range(40):
        a = q[i] * 0.1 - 0.1
        f -= a * a / 18
        g[i] = -a / 90
    ss = 0.0
    for i in range(20):
        for j in range(20):
            b = (q[i] + q[j + 20]) * 0.1
            delta = y[i, j] - min(5.0, max(-1.0, b))
            v = w[i, j] * delta / (s * s)
            ss += v * delta
            if -1.0 < b < 5.0:
                g[i] += 0.1 * v
                g[j + 20] += 0.1 * v
    g[40] = 0.04 * (ss - s - (w.sum() - 1))
    return f - ss / 2, g


@njit
def stop(a, b, r, t):
    d = b - a
    return d @ r >= 0 and d @ t >= 0


@njit
def build(q, p, g, u, eps, depth, h, y, w):
    if depth == 0:
        t = p + 0.5 * eps * g
        b = q + eps * t
        f, j = lp(b, y, w)
        r = t + 0.5 * eps * j
        e = f - 0.5 * (r @ r)
        return (
            b,
            r,
            j,
            b,
            r,
            j,
            b,
            int(u <= e),
            u < e + 1000,
            np.exp(min(0.0, e - h)),
            1,
            int(e < h - 1000),
        )
    a, r, i, b, t, j, c, n, ok, al, m, div = build(q, p, g, u, eps, depth - 1, h, y, w)
    if ok:
        if eps < 0:
            a, r, i, _, _, _, z, n2, ok, al2, m2, d2 = build(a, r, i, u, eps, depth - 1, h, y, w)
        else:
            _, _, _, b, t, j, z, n2, ok, al2, m2, d2 = build(b, t, j, u, eps, depth - 1, h, y, w)
        if np.random.rand() < n2 / max(1, n + n2):
            c = z
        n += n2
        al += al2
        m += m2
        div += d2
        ok = ok and stop(a, b, r, t)
    return a, r, i, b, t, j, c, n, ok, al, m, div


@njit
def chain(y, w, seed, warm, draw):
    np.random.seed(seed)
    q = np.zeros(41)
    q[:20] = 5 * y.mean()
    q[20:40] = 5 * y.mean()
    out = np.empty((draw, 41))
    eps = 0.15
    avg = 0.0
    adapt = 0.0
    divs = 0
    for it in range(1, warm + draw + 1):
        f, g = lp(q, y, w)
        p = np.random.randn(41)
        h = f - 0.5 * (p @ p)
        u = h - np.random.exponential()
        a = b = q
        r = t = p
        i = j = g
        n = 1
        al = 0.0
        m = 0
        for level in range(9):
            if np.random.rand() < 0.5:
                a, r, i, _, _, _, z, n2, ok, al2, m2, d2 = build(a, r, i, u, -eps, level, h, y, w)
            else:
                _, _, _, b, t, j, z, n2, ok, al2, m2, d2 = build(b, t, j, u, eps, level, h, y, w)
            if ok and np.random.rand() < n2 / n:
                q = z
            n += n2
            al += al2
            m += m2
            if it > warm:
                divs += d2
            if not ok or not stop(a, b, r, t):
                break
        # exact conditional draw of nonidentified row/column shift
        shift = 30 / np.sqrt(40) * np.random.randn() - (q[:20].mean() - q[20:40].mean()) / 2
        q[:20] += shift
        q[20:40] -= shift
        if it <= warm:
            adapt += (0.82 - al / m - adapt) / (it + 10)
            leps = np.log(1.5) - np.sqrt(it) * adapt / 0.05
            avg += (leps - avg) * it ** (-0.75)
            eps = np.exp(avg if it == warm else leps)
        else:
            out[it - warm - 1] = q * 0.1
    return out, divs
