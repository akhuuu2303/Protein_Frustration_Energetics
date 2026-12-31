"""Compose exact structural figures and graphical abstract from selected archived values."""

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from PIL import Image

ROOT = Path(__file__).resolve().parent
OUT = ROOT.parent / "figures"
OUT.mkdir(exist_ok=True)
d = ROOT / "data"
t = pd.read_csv(d / "selected_contacts.csv")
g = pd.read_csv(d / "coupling_grid.csv")
w = pd.read_csv(d / "cycle.csv").iloc[0]
audit = pd.read_csv(d / "cycle_audit.csv").iloc[0]
AA = list("ARNDCQEGHILKMFPSTWYV")
navy = "#153247"
muted = "#526777"
teal = "#08787b"
rust = "#bf3b24"
light = "#eaf1f3"
cm = LinearSegmentedColormap.from_list(
    "pref", [(0.75, 0.23, 0.14), (0.83, 0.85, 0.85), (0.03, 0.45, 0.48)]
)
hm = LinearSegmentedColormap.from_list("energy", ["#ad3e2d", "#faf9f6", "#08787b"])
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "text.color": navy,
        "axes.labelcolor": navy,
        "axes.titlecolor": navy,
        "xtick.color": muted,
        "ytick.color": muted,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def header(fig, title, sub):
    fig.text(0.04, 0.95, title, fontsize=22, fontweight="bold", va="top")
    fig.text(0.04, 0.895, sub, fontsize=11.4, color=muted, va="top")


def foot(fig, text):
    fig.text(0.04, 0.035, text, fontsize=10, color=muted, va="bottom")


def img(ax, name):
    im = Image.open(ROOT / "_renders" / (name + ".png")).convert("RGBA")
    box = im.getchannel("A").getbbox()
    if box:
        im = im.crop(box)
    ax.imshow(im)
    ax.axis("off")


def save(fig, name):
    fig.savefig(OUT / name, dpi=145, facecolor="white", bbox_inches=None)
    plt.close(fig)


def matrix(col):
    return g.pivot(index="u", columns="v", values=col).reindex(index=AA, columns=AA)


def heat(ax, col, title, units, ticks=True):
    m = matrix(col)
    lim = np.nanmax(np.abs(m.values))
    im = ax.imshow(m, cmap=hm, norm=TwoSlopeNorm(vcenter=0, vmin=-lim, vmax=lim))
    ax.set_title(title, fontsize=12, fontweight="bold", pad=9)
    ax.set_xticks(range(20), AA, fontsize=7)
    ax.set_yticks(range(20), AA, fontsize=7)
    if ticks:
        ax.set_xlabel("Residue 63")
        ax.set_ylabel("Residue 28")
        cb = plt.colorbar(im, ax=ax, shrink=0.77, pad=0.035)
        cb.ax.set_title(units, fontsize=8, pad=5)
    else:
        ax.set_xticks([])
        ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    return im


# 1: all eligible mapped contacts for the richest example domain.
f = plt.figure(figsize=(12, 6.1))
header(
    f,
    "Native contact preference on a protein structure",
    "2KGT construct  |  All nine eligible double-mutant grids mapped onto the deposited AlphaFold coordinates",
)
a = f.add_axes([0.025, 0.20, 0.34, 0.61])
img(a, "2KGT_a")
b = f.add_axes([0.355, 0.22, 0.25, 0.57])
img(b, "2KGT_b")
f.text(0.19, 0.18, "View 1", ha="center", color=muted)
f.text(0.48, 0.18, "Rotated view", ha="center", color=muted)
ax = f.add_axes([0.70, 0.225, 0.265, 0.55])
p = t[t.domain == "2KGT.pdb"].sort_values("Z")
labs = [f"{r.aa[0]}{r.i} / {r.aa[1]}{r.j}" for r in p.itertuples()]
ax.barh(np.arange(len(p)), p.Z, color=cm(np.clip((p.Z + 1.7) / 3.4, 0, 1)), height=0.62)
ax.set_yticks(np.arange(len(p)), labs, fontsize=9)
ax.axvline(0, color=muted, lw=0.7)
ax.set_xlim(-1.85, 2.05)
ax.set_xlabel("Native preference Z")
for i, v in enumerate(p.Z):
    ax.text(
        v + (0.05 if v >= 0 else -0.05),
        i,
        f"{v:+.2f}",
        va="center",
        ha="left" if v >= 0 else "right",
        fontsize=9,
    )
ax.set_title("Contact-level scores", fontsize=12, fontweight="bold")
ax.grid(axis="x", alpha=0.15)
for s in ("left", "bottom"):
    ax.spines[s].set_visible(False)
ax.tick_params(axis="y", length=0)
foot(
    f,
    "Teal = favorable native preference; rust = unfavorable. Lines join native Cβ positions (Cα for glycine). Z is unitless, not a measured free energy.",
)
save(f, "structural_contact_map.png")

# 2: actual 20 x 20 score residuals compared with experimental coupling.
f = plt.figure(figsize=(12, 5.75))
header(
    f,
    "From a native contact to a mutational energy landscape",
    "1CSQ construct  |  V28 / V63  |  400 matched amino-acid combinations",
)
a = f.add_axes([0.035, 0.23, 0.29, 0.62])
img(a, "1CSQ_a")
f.text(0.18, 0.196, "V28 (blue)  •  V63 (orange)", ha="center", fontsize=11, fontweight="bold")
f.text(0.18, 0.148, "Contact distance 5.88 Å", ha="center", color=muted, fontsize=10)
a = f.add_axes([0.365, 0.26, 0.26, 0.55])
heat(a, "model_R", "Fixed-geometry model", "Model units")
a = f.add_axes([0.67, 0.26, 0.26, 0.55])
heat(a, "thermo_dynamics", "Experimental coupling", "kcal/mol")
f.text(
    0.65,
    0.155,
    "Within-grid Pearson r = 0.426     |     Charge-product comparator r = −0.004",
    ha="center",
    fontsize=11,
    fontweight="bold",
)
foot(
    f,
    "Selected illustrative grid; the benchmark average across domains was substantially lower (r = 0.165). Independent color limits and units.",
)
save(f, "structural_mutation_landscape.png")

# 3: true measured swap contrasts on highlighted native sites.
f = plt.figure(figsize=(12, 5.9))
header(
    f,
    "Residue-order asymmetry survives a stringent assay screen",
    "2JTV construct  |  R42 / T50 native sites  |  Illustrative N–G–M swap cycle",
)
a = f.add_axes([0.035, 0.20, 0.34, 0.63])
img(a, "2JTV_a")
f.text(0.20, 0.165, "R42 (blue)  •  T50 (orange)", ha="center", fontsize=11, fontweight="bold")
f.text(
    0.20, 0.122, "Native sites only; mutants not modelled", ha="center", color=muted, fontsize=10
)
a = f.add_axes([0.45, 0.29, 0.50, 0.46])
ys = np.arange(3)
tv = np.array([w[f"t{k}"] for k in range(1, 4)])
cv = np.array([w[f"c{k}"] for k in range(1, 4)])
te = np.array([w[f"t{k}_se"] for k in range(1, 4)])
ce = np.array([w[f"c{k}_se"] for k in range(1, 4)])
a.errorbar(tv, ys + 0.13, xerr=1.96 * te, fmt="o", color=teal, capsize=4, label="Trypsin")
a.errorbar(cv, ys - 0.13, xerr=1.96 * ce, fmt="s", color=rust, capsize=4, label="Chymotrypsin")
a.axvline(0, color=muted, lw=0.8)
a.set_yticks(ys, ["NG − GN", "GM − MG", "MN − NM"])
a.invert_yaxis()
a.set_xlabel("Swap difference in inferred stability (kcal/mol)")
a.set_xlim(-0.03, 0.95)
a.grid(axis="x", alpha=0.18)
a.legend(loc="lower left", frameon=False, fontsize=10)
a.set_title(
    "All three orientations favor the same cycle", loc="left", fontsize=12, fontweight="bold"
)
f.text(
    0.45,
    0.163,
    f"Minimum margin: {w.min_z:.2f} SE    |    Pre-conversion K50: {audit.minRaw:.2f} SE",
    fontsize=10.4,
    fontweight="bold",
)
foot(
    f,
    "Error bars are ±1.96 approximate SE, not independent confidence evidence. Both readouts derive from the same assay; no equilibrium validation.",
)
save(f, "structural_swap_cycle.png")

# Four-part overview, exact figures, no illustrative molecular asset.
f = plt.figure(figsize=(13.2, 4.6))
header(
    f,
    "Graphical abstract",
    "Do native contact energetics explain experimental non-additivity in protein stability?",
)
xs = [0.035, 0.28, 0.525, 0.77]
ws = 0.205
titles = [
    "1  Map native contacts",
    "2  Benchmark coupling",
    "3  Test swap asymmetry",
    "4  Audit & decide",
]
for x, title in zip(xs, titles):
    rect = FancyBboxPatch(
        (x, 0.145),
        ws,
        0.655,
        boxstyle="round,pad=0.012,rounding_size=.012",
        transform=f.transFigure,
        fc="#f4f8f9",
        ec="#cbd9dd",
        lw=1.1,
        zorder=-1,
    )
    f.add_artist(rect)
    f.text(x + 0.012, 0.76, title, fontsize=12, fontweight="bold")
for x in xs[:-1]:
    f.add_artist(
        FancyArrowPatch(
            (x + ws + 0.008, 0.47),
            (x + ws + 0.032, 0.47),
            transform=f.transFigure,
            arrowstyle="-|>",
            mutation_scale=17,
            color=muted,
            lw=1.5,
        )
    )
a = f.add_axes([xs[0] + 0.03, 0.345, 0.145, 0.35])
img(a, "2KGT_a")
f.text(
    xs[0] + ws / 2, 0.275, "282 grids • 112 domains", ha="center", fontweight="bold", fontsize=10
)
f.text(xs[0] + ws / 2, 0.205, "Native AWSEM-derived Z", ha="center", fontsize=9, color=muted)
for j, col in enumerate(["model_R", "thermo_dynamics"]):
    a = f.add_axes([xs[1] + 0.016 + j * 0.09, 0.39, 0.083, 0.24])
    a.imshow(matrix(col), cmap=hm)
    a.axis("off")
    f.text(
        xs[1] + 0.057 + j * 0.09,
        0.35,
        ["Model", "Experiment"][j],
        ha="center",
        fontsize=8.5,
        color=muted,
    )
f.text(xs[1] + ws / 2, 0.275, "Mean r = 0.165", ha="center", fontweight="bold", fontsize=10)
f.text(xs[1] + ws / 2, 0.205, "Charge baseline r = 0.164", ha="center", fontsize=9, color=muted)
a = f.add_axes([xs[2] + 0.045, 0.35, 0.117, 0.34])
a.set_xlim(-0.1, 1.1)
a.set_ylim(-0.1, 1.1)
a.axis("off")
coords = [(0.5, 0.91), (0.13, 0.18), (0.87, 0.18)]
for i, (x, y) in enumerate(coords):
    q = coords[(i + 1) % 3]
    a.add_patch(
        FancyArrowPatch(
            (x, y),
            q,
            arrowstyle="-|>",
            mutation_scale=13,
            lw=1.8,
            color=teal,
            shrinkA=15,
            shrinkB=15,
        )
    )
    a.text(
        x,
        y,
        "NGM"[i],
        ha="center",
        va="center",
        fontsize=13,
        fontweight="bold",
        bbox=dict(boxstyle="circle,pad=.25", fc="white", ec=teal),
    )
f.text(xs[2] + ws / 2, 0.275, "654 screened cycles", ha="center", fontweight="bold", fontsize=10)
f.text(xs[2] + ws / 2, 0.205, "Two protease readouts", ha="center", fontsize=9, color=muted)
f.text(xs[3] + ws / 2, 0.59, "654 → 50", ha="center", fontsize=22, fontweight="bold", color=teal)
f.text(xs[3] + ws / 2, 0.49, "conservative filters", ha="center", fontsize=9, color=muted)
f.text(
    xs[3] + ws / 2,
    0.39,
    "0 cycles with complete repeats",
    ha="center",
    fontsize=9.2,
    fontweight="bold",
)
f.text(
    xs[3] + ws / 2,
    0.275,
    "No reliable structural gain",
    ha="center",
    fontweight="bold",
    fontsize=9.5,
)
f.text(xs[3] + ws / 2, 0.205, "Archive exploratory findings", ha="center", fontsize=9, color=muted)
foot(
    f,
    "Study data: Tsuboyama et al. (2023). Assay-level observations are not independent thermodynamic validation.",
)
save(f, "graphical_abstract.png")
