"""Compose the structural figures and graphical abstract from archived values.

Run render_structures.py first. Nothing is refitted: every plotted value comes from data/.
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.font_manager import fontManager
from matplotlib.patches import FancyArrowPatch, Patch, Rectangle
from PIL import Image

ROOT = Path(__file__).resolve().parent
OUT = ROOT.parent / "figures"
DATA = ROOT / "data"
RENDERS = ROOT / "_renders"
contacts = pd.read_csv(DATA / "selected_contacts.csv")
grid = pd.read_csv(DATA / "coupling_grid.csv")
cycle = pd.read_csv(DATA / "cycle.csv").iloc[0]
audit = pd.read_csv(DATA / "cycle_audit.csv").iloc[0]
anchors = json.loads((RENDERS / "anchors.json").read_text())

navy, muted = "#153247", "#526777"
site_light = ["#7dbbff", "#ffb35c"]  # the same sites as text on black
site_text = ["#1f5c9e", "#a85207"]
diverging = LinearSegmentedColormap.from_list(
    "preference", [(0.75, 0.23, 0.14), (0.95, 0.95, 0.93), (0.03, 0.45, 0.48)]
)
contact_map = LinearSegmentedColormap.from_list(
    "contact", [(0.86, 0.33, 0.22), (0.80, 0.80, 0.78), (0.08, 0.60, 0.60)]
)
CLASSES = ["AVILMC", "FWY", "STNQHGP", "KR", "DE"]
AA = list("".join(CLASSES))
TITLE, LABEL, SMALL = 11, 10, 9

# Label positions for the fixed camera views: image fractions for 2KGT, pixel shifts for close-ups.
RESIDUE_LABELS = {
    "W9": (0.705, 0.215),
    "D10": (0.475, 0.078),
    "F11": (0.475, 0.335),
    "S13": (0.405, 0.362),
    "S20": (0.335, 0.245),
    "R22": (0.165, 0.135),
    "D25": (0.230, 0.350),
    "K32": (0.715, 0.707),
    "E33": (0.800, 0.672),
    "W37": (0.750, 0.566),
    "T40": (0.420, 0.700),
    "Q51": (0.325, 0.757),
    "Y53": (0.572, 0.675),
    "Y58": (0.662, 0.132),
}
SITE_SHIFT = {"1CSQ": [(-260, 20), (60, -110)], "2JTV": [(215, 0), (170, -85)]}
DISTANCE_SHIFT = {"1CSQ": (95, 75), "2JTV": (60, 65)}
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": LABEL,
        "text.color": navy,
        "axes.labelcolor": navy,
        "axes.titlecolor": navy,
        "axes.titlesize": TITLE,
        "axes.titlelocation": "left",
        "xtick.color": muted,
        "ytick.color": muted,
        "xtick.labelsize": SMALL,
        "ytick.labelsize": SMALL,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def render(fig, box, name, title="", crop=True, pad=0.0):
    """Show a render on a black panel; also return a map from image fractions to its pixels."""
    panel = fig.add_axes(box, facecolor="black", xticks=[], yticks=[])
    panel.spines[:].set_visible(False)
    panel.set_title(title)
    x, y, w, h = box
    ax = fig.add_axes([x + pad * w, y + pad * h, w * (1 - 2 * pad), h * (1 - 2 * pad)])
    im = Image.open(RENDERS / f"{name}.png").convert("RGBA")
    w, h = im.size
    x0, y0, x1, y1 = im.getchannel("A").getbbox() if crop else (0, 0, w, h)
    ax.imshow(im.crop((x0, y0, x1, y1)), interpolation="lanczos")
    ax.axis("off")
    return ax, lambda p: (p[0] * w - x0, (1 - p[1]) * h - y0)


def save(fig, name, dpi=220):
    fig.savefig(OUT / name, dpi=dpi, facecolor="white")
    return fig


def matrix(col):
    return grid.pivot(index="u", columns="v", values=col).reindex(index=AA, columns=AA)


def preference_legend(fig, x, y):
    """Color key for native preference, centered at the foot of a figure."""
    handles = [
        Patch(color=contact_map(1.0), label="Favored native contact"),
        Patch(color=contact_map(0.0), label="Disfavored native contact"),
    ]
    fig.legend(
        handles=handles, loc="center", bbox_to_anchor=(x, y), ncols=2, frameon=False, fontsize=LABEL
    )


def contact_figure():
    """2KGT: every scored contact on the fold, keyed by number to its score."""
    p = contacts[contacts.domain == "2KGT.pdb"].sort_values("Z", ascending=False)
    p = p.reset_index(drop=True)
    fig = plt.figure(figsize=(9, 5.3))
    title = "Where the nine scored contacts sit"
    ax, at = render(fig, [0.02, 0.10, 0.56, 0.82], "2KGT", title, pad=0.05)
    for label, place in RESIDUE_LABELS.items():
        ax.text(*at(place), label, ha="center", va="center", fontsize=SMALL, color="white", **HALO)
    for k, r in p.iterrows():
        x, y = at(anchors["2KGT"][f"{r.aa[0]}{r.i}{r.aa[1]}{r.j}"])
        ax.text(x, y, k + 1, **badge(r.Z, edge="white"))

    ax = fig.add_axes([0.70, 0.20, 0.28, 0.72])
    y = np.arange(len(p))
    ax.barh(y, p.Z, color=contact_map(np.clip((p.Z + 1.7) / 3.4, 0, 1)), height=0.66)
    ax.axvline(0, color=muted, lw=0.8)
    for k, r in p.iterrows():
        ax.text(-2.05, k, k + 1, **badge(r.Z))
    ax.set_yticks(y, [f"{r.aa[0]}{r.i}–{r.aa[1]}{r.j}" for r in p.itertuples()])
    ax.tick_params(axis="y", length=0, pad=26, colors=navy)
    ax.set(ylim=(8.6, -0.6), xlim=(-1.8, 1.8), xticks=[-1.5, -0.75, 0, 0.75, 1.5])
    ax.set_xlabel("Native preference Z (unitless)")
    ax.grid(axis="x", alpha=0.2)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)
    ax.set_title("Model score for each contact")
    preference_legend(fig, 0.5, 0.045)
    return save(fig, "structural_contact_map.png")


HALO = dict(bbox=dict(boxstyle="round,pad=0.12", fc="black", ec="none", alpha=0.65))


def badge(z, edge=navy):
    """Numbered disc in the contact's color, with legible text."""
    fc = contact_map(np.clip((z + 1.7) / 3.4, 0, 1))
    dark = np.dot(to_rgb(fc), (0.299, 0.587, 0.114)) < 0.5
    return dict(
        ha="center",
        va="center",
        fontsize=SMALL,
        fontweight="bold",
        color="white" if dark else navy,
        clip_on=False,
        bbox=dict(boxstyle="circle,pad=0.22", fc=fc, ec=edge, lw=0.8),
    )


def structure_row(fig, name, labels, boxes, title, zoom_title, shifts):
    """Whole fold with the close-up region boxed, beside the close-up."""
    fold, close = anchors[name]["fold"], anchors[name]["close"]
    ax, at = render(fig, boxes[0], f"{name}_fold", title, pad=0.04)
    height = Image.open(RENDERS / f"{name}_fold.png").height
    x, y = at(fold["centre"])
    r = close["half"] / fold["half"] * height / 2
    ax.add_patch(
        Rectangle(
            (x - r * 1.133, y - r), 2.267 * r, 2 * r, fill=False, ec="white", lw=1, clip_on=False
        )
    )
    ax2, at = render(fig, boxes[1], f"{name}_close", zoom_title, crop=False)
    for p, text, color, shift in zip(close["sites"], labels, site_light, shifts):
        x, y = np.array(at(p)) + shift
        ax2.text(x, y, text, color=color, fontweight="bold", ha="center", va="center", **HALO)
    return ax2, at


def heat(fig, box, cax, col, title, units, native):
    m = matrix(col)
    lim = np.nanmax(np.abs(m.values))
    ax = fig.add_axes(box)
    im = ax.imshow(m, cmap=diverging, vmin=-lim, vmax=lim, interpolation="nearest")
    edges = np.cumsum([len(c) for c in CLASSES])[:-1] - 0.5
    for e in edges:
        ax.axhline(e, color="white", lw=1.6)
        ax.axvline(e, color="white", lw=1.6)
    i, j = (AA.index(a) for a in native)
    ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec="black", lw=1.8, zorder=5))
    ax.set_xticks(range(20), AA)
    ax.set_yticks(range(20), AA)
    ax.tick_params(length=0, pad=2)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xlabel("Residue at site 63", color=site_text[1])
    ax.set_ylabel("Residue at site 28", color=site_text[0])
    ax.set_title(title)
    bar = fig.colorbar(im, cax=fig.add_axes(cax))
    bar.outline.set_visible(False)
    bar.set_label(units, fontsize=SMALL)


def landscape_figure():
    """1CSQ: one contact and its predicted and measured coupling grids."""
    r = np.corrcoef(grid.model_R, grid.thermo_dynamics)[0, 1]
    row = contacts[contacts.domain == "1CSQ.pdb"].iloc[0]
    assert abs(r - row.matrix_r) < 1e-6
    fig = plt.figure(figsize=(9, 8.6))
    ax, at = structure_row(
        fig,
        "1CSQ",
        ["V28", "V63"],
        ([0.06, 0.55, 0.40, 0.40], [0.5267, 0.55, 0.4333, 0.40]),
        "V28 and V63 in the 1CSQ fold",
        "Native side chains up close",
        SITE_SHIFT["1CSQ"],
    )
    x, y = np.array(at(anchors["1CSQ"]["close"]["middle"])) + DISTANCE_SHIFT["1CSQ"]
    ax.text(
        x,
        y,
        f"{row.distance:.2f} Å",
        ha="center",
        va="center",
        fontsize=SMALL,
        color="white",
        **HALO,
    )
    kw = dict(native=row.aa)
    heat(
        fig, [0.06, 0.07, 0.345, 0.361], [0.413, 0.07, 0.012, 0.361],
        "model_R", "Predicted coupling", "Model units", **kw,
    )  # fmt: skip
    heat(
        fig, [0.555, 0.07, 0.345, 0.361], [0.908, 0.07, 0.012, 0.361],
        "thermo_dynamics", f"Experimental coupling (r = {r:.2f})", "kcal/mol", **kw,
    )  # fmt: skip
    return save(fig, "structural_mutation_landscape.png")


def swap_figure():
    """2JTV: the native sites, the three swaps and their measured differences."""
    fig = plt.figure(figsize=(9, 7.6))
    ax, at = structure_row(
        fig,
        "2JTV",
        ["R42", "T50"],
        ([0.03, 0.49, 0.47, 0.45], [0.5393, 0.49, 0.4307, 0.45]),
        "Sites 42 and 50 in the 2JTV fold",
        "Native side chains up close",
        SITE_SHIFT["2JTV"],
    )
    row = contacts[contacts.domain == "2JTV.pdb"].iloc[0]
    x, y = np.array(at(anchors["2JTV"]["close"]["middle"])) + DISTANCE_SHIFT["2JTV"]
    ax.text(
        x,
        y,
        f"{row.distance:.2f} Å",
        ha="center",
        va="center",
        fontsize=SMALL,
        color="white",
        **HALO,
    )

    swaps = ["NG", "GM", "MN"]
    ax = fig.add_axes([0.03, 0.085, 0.36, 0.31])
    ax.set(xlim=(0, 10), ylim=(2.6, -0.75))
    ax.axis("off")
    ax.set_title("Each swap exchanges the two residues")
    for k, pair in enumerate(swaps):
        for x0, letters in ((1.0, pair), (6.4, pair[::-1])):
            ax.plot([x0 + 0.5, x0 + 2.1], [k, k], color=muted, lw=1.5, zorder=1)
            for dx, a, color in zip((0.4, 2.2), letters, site_text):
                ax.text(
                    x0 + dx, k, a, ha="center", va="center", color="white", fontweight="bold",
                    bbox=dict(boxstyle="circle,pad=0.32", fc=color, ec="none"),
                )  # fmt: skip
        ax.text(5.0, k, "minus", ha="center", va="center", fontsize=SMALL)
    for x0 in (1.0, 6.4):
        for dx, n, color in zip((0.4, 2.2), (42, 50), site_text):
            ax.text(x0 + dx, -0.52, n, ha="center", va="center", color=color, fontsize=SMALL)

    ax = fig.add_axes([0.45, 0.085, 0.52, 0.31])
    for key, name, marker, color, dy in (
        ("t", "Trypsin", "o", navy, -0.13),
        ("c", "Chymotrypsin", "s", "#8a4fa3", 0.13),
    ):
        v = np.array([cycle[f"{key}{k}"] for k in (1, 2, 3)])
        se = np.array([cycle[f"{key}{k}_se"] for k in (1, 2, 3)])
        y = np.arange(3) + dy
        ax.errorbar(v, y, xerr=1.96 * se, fmt=marker, color=color, ms=6, capsize=3, lw=1.5)
        ax.text(v[0], y[0] - 0.13, name, color=color, ha="center", va="bottom", fontsize=SMALL)
    ax.axvline(0, color=muted, lw=0.8)
    ax.set(ylim=(2.6, -0.75), xlim=(-0.04, 1.0), yticks=[], xticks=np.arange(0, 1.01, 0.2))
    ax.spines["left"].set_visible(False)
    ax.grid(axis="x", alpha=0.2)
    ax.set_xlabel("Stability difference, kcal/mol (bars: ±1.96 approximate SE)")
    ax.set_title("All three differences are positive with both proteases")
    return save(fig, "structural_swap_cycle.png")


def abstract_figure():
    """Visual summary at 183 mm width; every number is an archived result."""
    installed = {font.name for font in fontManager.ttflist}
    wanted = ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"]
    fonts = [name for name in wanted if name in installed]
    with plt.rc_context({"font.family": fonts, "font.size": 7, "axes.linewidth": 0.6}):
        return save(draw_abstract(), "graphical_abstract.png", dpi=400)


def draw_abstract():
    W, H = 7.2, 4.75
    f = plt.figure(figsize=(W, H))

    def box(x, y, w, h):
        return [x / W, y / H, w / W, h / H]

    def heading(letter, x, y, text):
        f.text(x / W, y / H, letter, fontsize=9, fontweight="bold", va="baseline")
        f.text((x + 0.16) / W, y / H, text, fontsize=8, va="baseline")

    f.text(
        0.5,
        4.52 / H,
        "Do native contact energetics explain non-additive stability in double mutants?",
        fontsize=10.5,
        fontweight="bold",
        ha="center",
        va="center",
    )

    # a: the native pair whose grids are shown in b
    heading("a", 0.12, 4.13, "One native contact")
    ax, at = render(f, box(0.12, 2.2, 2.096, 1.85), "1CSQ_close", crop=False)
    for p, text, color, shift in zip(
        anchors["1CSQ"]["close"]["sites"], ["V28", "V63"], site_light, [(-300, 20), (-40, -125)]
    ):
        x, y = np.array(at(p)) + shift
        ax.text(x, y, text, color=color, fontsize=8, fontweight="bold", ha="center", va="center")
    f.add_artist(
        FancyArrowPatch(
            (2.28 / W, 3.125 / H), (2.52 / W, 3.125 / H), transform=f.transFigure,
            arrowstyle="-|>", mutation_scale=9, color=muted, lw=1,
        )
    )  # fmt: skip

    # b: predicted and experimental coupling for all 400 residue pairs
    r = np.corrcoef(grid.model_R, grid.thermo_dynamics)[0, 1]
    heading("b", 2.72, 4.13, "Predicted coupling")
    f.text(5.12 / W, 4.13 / H, "Experimental coupling", fontsize=8)
    f.text(6.97 / W, 4.13 / H, f"r = {r:.2f}", fontsize=7, ha="right", color=muted)
    edges = np.cumsum([0] + [len(c) for c in CLASSES])
    centers = (edges[:-1] + edges[1:]) / 2 - 0.5
    for x, col in ((2.98, "model_R"), (5.12, "thermo_dynamics")):
        m = matrix(col)
        lim = np.nanmax(np.abs(m.values))
        ax = f.add_axes(box(x, 2.2, 1.85, 1.85))
        ax.imshow(m, cmap=diverging, vmin=-lim, vmax=lim, interpolation="nearest")
        for e in edges[1:-1] - 0.5:
            ax.axhline(e, color="white", lw=1)
            ax.axvline(e, color="white", lw=1)
        k = AA.index("V")
        ax.add_patch(Rectangle((k - 0.5, k - 0.5), 1, 1, fill=False, ec="black", lw=1, zorder=5))
        ax.set_xticks(centers, CLASSES, fontsize=7)
        ax.set_yticks(centers, CLASSES if col == "model_R" else [], fontsize=7, rotation=90)
        ax.tick_params(length=0, pad=2)
        for label in ax.get_yticklabels():
            label.set_va("center")
        ax.spines[:].set_visible(False)
        ax.set_xlabel("Residue at site 63", color=site_text[1], labelpad=2)
        if col == "model_R":
            ax.set_ylabel("Residue at site 28", color=site_text[0], labelpad=2)

    # c: the same comparison averaged over the benchmark
    summary = pd.read_csv(ROOT.parent / "results" / "summary.csv")
    summary = summary[(summary.scope == "expanded") & (summary.block == "cluster")]
    summary = summary.set_index("metric")
    heading("c", 0.12, 1.66, "No better than charge")
    ax = f.add_axes(box(0.55, 0.78, 1.45, 0.76))
    for x, (key, color) in enumerate((("matrix_r", navy), ("charge_r", "#9fb1bb"))):
        v = summary.loc[key]
        ax.bar(x, v.estimate, color=color, width=0.56)
        ax.errorbar(
            x, v.estimate, [[v.estimate - v.lo], [v.hi - v.estimate]],
            color="black", capsize=2.5, lw=0.8, capthick=0.8,
        )  # fmt: skip
    ax.set(xlim=(-0.55, 1.55), ylim=(0, 0.21), yticks=[0, 0.05, 0.1, 0.15, 0.2])
    ax.set_xticks([0, 1], ["Contact model", "Charge only"], fontsize=7, color=navy)
    ax.tick_params(axis="y", labelsize=7, length=2, width=0.6)
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel("Mean r, 282 grids", labelpad=2)

    # d: a swap cycle
    heading("d", 2.72, 1.66, "Residue swaps form cycles")
    ax = f.add_axes(box(2.86, 0.55, 1.45, 1.05), xlim=(0, 1.45), ylim=(0, 1.05))
    ax.axis("off")
    corners = [(0.725, 0.86), (0.27, 0.17), (1.18, 0.17)]
    for a, b in zip(corners, corners[1:] + corners[:1]):
        ax.add_patch(
            FancyArrowPatch(
                a,
                b,
                arrowstyle="-|>",
                mutation_scale=10,
                lw=1.3,
                color=muted,
                shrinkA=11,
                shrinkB=11,
            )
        )
    for (x, y), letter in zip(corners, "NGM"):
        ax.text(
            x, y, letter, fontsize=8, fontweight="bold", color="white", ha="center", va="center",
            bbox=dict(boxstyle="circle,pad=0.32", fc=navy, ec="none"),
        )  # fmt: skip

    # e: cycles left after each cumulative filter, from docs/closeout.md
    heading("e", 4.72, 1.66, "Few survive, none fully repeated")
    ax = f.add_axes(box(5.72, 0.55, 1.2, 1.03))
    steps = [
        ("Both proteases", 654),
        ("K50 agrees", 433),
        ("High quality", 272),
        ("Small correction", 135),
        ("No K, R, F, W, Y", 50),
        ("Fully repeated", 0),
    ]
    n = np.array([v for _, v in steps])
    ax.barh(range(len(n)), n, height=0.66, color=["#9fb1bb"] * 4 + [navy] * 2)
    for y, v in enumerate(n):
        ax.text(v + 14, y, v, va="center", fontsize=7)
    ax.set(xlim=(0, 760), ylim=(5.5, -0.5), xticks=[])
    ax.set_yticks(range(len(n)), [t for t, _ in steps], fontsize=7, color=navy)
    ax.tick_params(length=0, pad=3)
    ax.spines["bottom"].set_visible(False)

    # shared color key for the grids
    ax = f.add_axes(box(W / 2 - 0.6, 0.2, 1.2, 0.09))
    ax.imshow(np.linspace(-1, 1, 256)[None], cmap=diverging, aspect="auto")
    ax.axis("off")
    f.text((W / 2 - 0.68) / W, 0.245 / H, "Disfavored pair", ha="right", va="center")
    f.text((W / 2 + 0.68) / W, 0.245 / H, "Favored pair", ha="left", va="center")
    return f


if __name__ == "__main__":
    contact_figure()
    landscape_figure()
    swap_figure()
    abstract_figure()
