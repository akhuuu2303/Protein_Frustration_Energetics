"""Draw the example swap matrices and native-placement figure."""

import matplotlib
import numpy as np
import pandas as pd
from PIL import Image

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

navy = "#142f47"
teal = "#007d79"
clay = "#c45330"
gray = "#51687b"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "text.color": navy,
        "axes.labelcolor": navy,
        "xtick.color": gray,
        "ytick.color": gray,
        "axes.edgecolor": "#d0dee4",
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)
z = np.load("example.npz")
fig, ax = plt.subplots(1, 2, figsize=(10, 4.7))
B = str(z["B"])
cmap = LinearSegmentedColormap.from_list("two", [clay, "#f5f6f4", teal])
for a, y, title in zip(ax, z["M"], ["Trypsin", "Chymotrypsin"]):
    im = a.imshow(y, cmap=cmap, vmin=-0.35, vmax=0.35, interpolation="nearest")
    a.set_xticks(range(20), list(B), fontsize=8)
    a.set_yticks(range(20), list(B), fontsize=8)
    a.tick_params(length=0)
    a.set_title(title, weight="bold", loc="left", pad=9)
    a.set_xlabel("Identity at site 56")
    a.set_ylabel("Identity at site 31")
    for x, y in [("E", "K"), ("K", "E")]:
        a.add_patch(
            Rectangle((B.index(x) - 0.5, B.index(y) - 0.5), 1, 1, ec=navy, lw=1.6, fc="none")
        )
fig.subplots_adjust(left=0.07, right=0.89, wspace=0.22, top=0.90, bottom=0.13)
cb = fig.colorbar(
    im,
    cax=fig.add_axes([0.915, 0.22, 0.016, 0.58]),
    extend="both",
    ticks=[-0.3, -0.15, 0, 0.15, 0.3],
)
cb.set_label("Half the swap difference (kcal/mol)")
fig.savefig("swap.png", dpi=160, bbox_inches="tight", pad_inches=0.15)
plt.close(fig)
r = pd.read_csv("placement_pairs.csv")
b = pd.read_csv("bridge_pairs.csv")
b = b[b["mode"].eq("all")].groupby("domain").gap_shift.mean().dropna().sort_values()
fig, (a, c) = plt.subplots(1, 2, figsize=(10, 4.5), gridspec_kw=dict(wspace=0.41))
a.axline((0, 0), slope=1, ls="--", lw=1, color=gray, zorder=1)
a.scatter(r.reverse, r.forward, s=18, c=np.where(r.gap > 0, teal, clay), alpha=0.72, lw=0)
lim = min(r.reverse.min(), r.forward.min()) - 0.12, max(r.reverse.max(), r.forward.max()) + 0.12
a.set(xlim=lim, ylim=lim, xlabel="Swapped residual (kcal/mol)", ylabel="Native residual (kcal/mol)")
a.set_title("Native exceeds swapped in 186 of 221", fontsize=11, loc="left", pad=13, weight="bold")
c.axvline(0, color=gray, lw=1)
c.barh(
    [k.replace(".pdb", "").replace("EHEE_rd2_0152", "EHEE 0152") for k in b.index],
    b,
    color=np.where(b > 0, teal, clay),
    height=0.58,
)
c.tick_params(axis="y", length=0, labelsize=9)
c.set_xlabel("Decrease in native advantage (kcal/mol)")
c.set_title("Third-site alanine effect by domain", loc="left", fontsize=11, pad=13, weight="bold")
fig.savefig("placement.png", dpi=160, bbox_inches="tight", pad_inches=0.15)
plt.close(fig)

for p in ["swap", "placement"]:
    im = Image.open(p + ".png")
    im.thumbnail((660, 360))
    im.save(p + "_preview.png")
