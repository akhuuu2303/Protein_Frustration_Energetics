"""Ray-trace the three illustrated AlphaFold constructs with open-source PyMOL.

Usage: python visualization/render_structures.py [path/to/AlphaFold_model_PDBs.zip]
Writes PNGs lit for a black background, with transparency, and the projected label anchors to visualization/_renders/.
"""

import csv
import json
import sys
import zipfile
from pathlib import Path

import numpy as np
from pymol2 import PyMOL

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "_renders"
ARCHIVE = Path.home() / "Downloads" / "AlphaFold_model_PDBs.zip"
FOV = 20.0
SITES = ((0.30, 0.62, 0.98), (1.00, 0.60, 0.20))  # first site blue, second site orange
FAVORED, NEUTRAL, DISFAVORED = np.array(
    [(0.08, 0.60, 0.60), (0.80, 0.80, 0.78), (0.86, 0.33, 0.22)]
)


def diverging(z, limit=1.7):
    """Teal for a favored native pair, rust for a disfavored one, grey at zero."""
    end = FAVORED if z >= 0 else DISFAVORED
    t = min(abs(z) / limit, 1)
    return [float(v) for v in NEUTRAL * (1 - t) + end * t]


def rotations(n, seed=1):
    """Uniform random rotation matrices."""
    q = np.random.default_rng(seed).normal(size=(n, 4))
    w, x, y, z = (q / np.linalg.norm(q, axis=1, keepdims=True)).T
    return np.array(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
        ]
    ).transpose(2, 0, 1)


def clear_view(targets, blockers, anchors, wide=None):
    """Pick the rotation that hides targets least and keeps the label anchors apart."""
    best = None
    for V in rotations(4000):
        t, b, a = targets @ V, blockers @ V, anchors @ V
        gap = np.linalg.norm(t[:, None, :2] - b[None, :, :2], axis=2)
        hidden = ((gap < 1.8) & (b[None, :, 2] > t[:, None, 2] + 1)).any(1).mean()
        d = np.linalg.norm(a[:, None, :2] - a[None, :, :2], axis=2)[np.triu_indices(len(a), 1)]
        score = 6 * hidden - np.minimum(d, 7).mean() / 7 - 1.5 * min(d.min(), 5) / 5
        if wide is not None:
            span = np.ptp(wide @ V, axis=0)
            score += abs(span[0] / span[1] - 1.1)
        if best is None or score < best[0]:
            best = score, V
    return best[1]


def coordinates(c, selection):
    return np.array(c.get_coords(selection), float).reshape(-1, 3)


def anchor(c, n):
    """C-beta position, or C-alpha for glycine."""
    s = f"resi {n} and name CB"
    return coordinates(c, s if c.count_atoms(s) else f"resi {n} and name CA")[0]


def scene(c, V, centre, half, size):
    """Set an orthographic camera and return a function from coordinates to image fractions."""
    c.set("orthoscopic", 1)
    c.set("field_of_view", FOV)
    D = half / np.tan(np.radians(FOV / 2))
    c.set_view([*V.flatten(), 0, 0, -D, *centre, D - 60, D + 60, FOV])
    aspect = size[0] / size[1]

    def project(x):
        p = (np.asarray(x) - centre) @ V
        return [float(0.5 + p[0] / (2 * half * aspect)), float(0.5 + p[1] / (2 * half))]

    return project


def dashes(c, a, b, color, name, radius):
    """Dashed cylinder between two points."""
    from pymol.cgo import CYLINDER

    n = max(3, int(np.linalg.norm(b - a) / 0.75))
    obj = []
    for k in range(n):
        p, q = (a + (b - a) * (k + f) / n for f in (0.12, 0.72))
        obj += [CYLINDER, *map(float, p), *map(float, q), radius, *color, *color]
    c.load_cgo(obj, name)


def style(c):
    c.set("auto_zoom", 0)
    c.hide("everything")
    c.remove("hydro")
    c.dss("all")
    c.show("cartoon")
    c.set_color("coil", [0.80, 0.84, 0.87])
    c.set_color("helix", [0.62, 0.72, 0.80])
    c.set_color("strand", [0.68, 0.77, 0.84])
    c.color("coil")
    c.color("helix", "ss h")
    c.color("strand", "ss s")
    for key, value in dict(
        cartoon_fancy_helices=1,
        cartoon_smooth_loops=0,
        cartoon_side_chain_helper=1,
        cartoon_loop_radius=0.22,
        cartoon_highlight_color="grey90",
        stick_radius=0.2,
        ray_opaque_background=0,
        ray_shadows=0,
        ray_trace_mode=1,
        ray_trace_gain=0.06,
        ambient=0.42,
        direct=0.42,
        specular=0.15,
        spec_reflect=0.2,
        depth_cue=1,
        fog_start=0.45,
        ray_trace_fog=1,
        antialias=2,
    ).items():
        c.set(key, value)
    c.set("ray_trace_color", "black")
    c.bg_color("black")


def save(c, name, size):
    c.png(str(OUT / f"{name}.png"), width=size[0], height=size[1], ray=1)


def contact_map(c, rows):
    """All scored contacts of one domain on the whole structure."""
    numbers = sorted({int(r[k]) for r in rows for k in "ij"})
    side = "+".join(map(str, numbers))
    c.show("sticks", f"resi {side} and (sidechain or name CA)")
    c.color("grey80", f"resi {side} and sidechain")
    ends = {n: anchor(c, n) for n in numbers}
    mids = np.array([(ends[int(r["i"])] + ends[int(r["j"])]) / 2 for r in rows])
    everything = coordinates(c, "all")
    V = clear_view(
        np.vstack([mids, *ends.values()]), coordinates(c, "backbone"), mids, wide=everything
    )
    p = everything @ V
    centre = V @ ((p.max(0) + p.min(0)) / 2)
    size = (1900, 1800)
    half = max(np.ptp(p[:, 1]) / 2, np.ptp(p[:, 0]) / 2 * size[1] / size[0]) + 2.5
    for k, r in enumerate(rows):
        a, b = ends[int(r["i"])], ends[int(r["j"])]
        dashes(c, a, b, diverging(float(r["Z"])), f"contact{k}", 0.3)
    project = scene(c, V, centre, half, size)
    save(c, "2KGT", size)
    return {r["aa"][0] + r["i"] + r["aa"][1] + r["j"]: project(m) for r, m in zip(rows, mids)}


def site_pair(c, row, name):
    """Whole fold and close-up of one site pair, seen from the same direction."""
    i, j = int(row["i"]), int(row["j"])
    a, b = anchor(c, i), anchor(c, j)
    for n, color, tag in zip((i, j), SITES, ("site1", "site2")):
        c.set_color(tag, list(color))
        c.show("sticks", f"resi {n} and (sidechain or name CA)")
        c.color(tag, f"resi {n}")
    c.set("stick_radius", 0.26)
    pair = coordinates(c, f"resi {i}+{j} and (sidechain or name CA)")
    blockers = coordinates(c, f"backbone and not resi {i}+{j}")
    everything = coordinates(c, "all")
    V = clear_view(pair, blockers, np.array([a, b]), wide=everything)
    dashes(c, a, b, [0.95, 0.95, 0.95], "distance", 0.09)

    out = {}
    p = everything @ V
    size = (1700, 1500)
    half = max(np.ptp(p[:, 1]) / 2, np.ptp(p[:, 0]) / 2 * size[1] / size[0]) + 2
    project = scene(c, V, V @ ((p.max(0) + p.min(0)) / 2), half, size)
    save(c, f"{name}_fold", size)
    out["fold"] = dict(centre=project((a + b) / 2), half=half)

    c.set("cartoon_transparency", 0.45)
    c.set("stick_radius", 0.2)
    near = f"byres (all within 4 of (resi {i}+{j} and sidechain)) and not resi {i}+{j}"
    c.show("lines", f"({near}) and (sidechain or name CA)")
    c.color("grey70", f"({near}) and sidechain")
    half = 7.5
    project = scene(c, V, (a + b) / 2, half, size)
    save(c, f"{name}_close", size)
    out["close"] = dict(
        half=half,
        middle=project((a + b) / 2),
        sites=[
            project(coordinates(c, f"resi {n} and (sidechain or name CA)").mean(0)) for n in (i, j)
        ],
    )
    return out


def main(archive=ARCHIVE):
    OUT.mkdir(exist_ok=True)
    with (ROOT / "data/selected_contacts.csv").open() as f:
        contacts = list(csv.DictReader(f))
    anchors = {}
    with zipfile.ZipFile(archive) as z:
        for domain in ("2KGT", "1CSQ", "2JTV"):
            rows = [r for r in contacts if r["domain"] == domain + ".pdb"]
            with PyMOL() as p:
                p.cmd.read_pdbstr(z.read(f"AlphaFold_model_PDBs/{domain}.pdb").decode(), "fold")
                style(p.cmd)
                if domain == "2KGT":
                    anchors[domain] = contact_map(p.cmd, rows)
                else:
                    anchors[domain] = site_pair(p.cmd, rows[0], domain)
    (OUT / "anchors.json").write_text(json.dumps(anchors, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:2])
