"""Render the original study AlphaFold constructs using PyMOL 2.x.
Run from the repository root with a Python environment that imports pymol2.
"""

import csv
import tempfile
import zipfile
from pathlib import Path

from pymol.cgo import COLOR, CYLINDER, SPHERE
from pymol2 import PyMOL

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "_renders"
OUT.mkdir(exist_ok=True)
ARCHIVE = Path.home() / "Downloads" / "AlphaFold_model_PDBs.zip"
with (ROOT / "data/selected_contacts.csv").open() as f:
    contacts = list(csv.DictReader(f))


def diverging(z):
    # Warm = negative preference; teal = positive preference.
    neutral = (0.83, 0.85, 0.85)
    end = (0.03, 0.45, 0.48) if z >= 0 else (0.75, 0.23, 0.14)
    t = min(abs(z) / 1.7, 1)
    return tuple(a * (1 - t) + b * t for a, b in zip(neutral, end))


def site(c, n):
    s = f"chain A and resi {n}"
    return list(
        c.get_atom_coords(
            s + " and name CB" if c.count_atoms(s + " and name CB") else s + " and name CA"
        )
    )


def render(domain, rows, multi=False):
    with tempfile.TemporaryDirectory() as tmp, PyMOL() as p:
        c = p.cmd
        f = Path(tmp) / domain
        with zipfile.ZipFile(ARCHIVE) as z:
            f.write_bytes(z.read("AlphaFold_model_PDBs/" + domain))
        c.load(str(f), "protein")
        c.remove("hydro")
        c.hide("everything")
        c.show("cartoon")
        c.set_color("backbone", [0.65, 0.73, 0.78])
        c.color("backbone")
        c.set("cartoon_fancy_helices", 1)
        c.set("cartoon_flat_sheets", 1)
        c.set("ray_shadows", 0)
        c.set("ambient", 0.45)
        c.set("specular", 0.18)
        c.set("ray_opaque_background", 0)
        c.bg_color("white")
        c.set("antialias", 2)
        objects = []
        points = set()
        for row in rows:
            i, j = int(row["i"]), int(row["j"])
            a, b = site(c, i), site(c, j)
            color = diverging(float(row["Z"])) if multi else (0.10, 0.29, 0.40)
            objects.extend([CYLINDER, *a, *b, 0.20 if multi else 0.16, *color, *color])
            points.update([i, j])
        c.load_cgo(objects, "mapped_pairs")
        obj = []
        for n in sorted(points):
            a = site(c, n)
            col = (0.10, 0.23, 0.32) if multi or n == int(rows[0]["i"]) else (0.82, 0.36, 0.16)
            obj.extend([COLOR, *col, SPHERE, *a, 0.36 if multi else 0.55])
        c.load_cgo(obj, "sites")
        if not multi:
            for n, col in [(int(rows[0]["i"]), "marine"), (int(rows[0]["j"]), "orange")]:
                s = f"chain A and resi {n}"
                c.show("sticks", s)
                c.color(col, s)
                c.set("stick_radius", 0.17, s)
        c.orient("protein")
        c.turn("y", 22)
        c.turn("x", 12)
        c.zoom("protein", buffer=3)
        for suffix in ["a", "b"] if multi else ["a"]:
            if suffix == "b":
                c.turn("y", 100)
            c.png(str(OUT / (domain[:-4] + "_" + suffix + ".png")), width=780, height=730, ray=1)


for domain in ("2KGT.pdb", "1CSQ.pdb", "2JTV.pdb"):
    render(domain, [r for r in contacts if r["domain"] == domain], domain == "2KGT.pdb")
