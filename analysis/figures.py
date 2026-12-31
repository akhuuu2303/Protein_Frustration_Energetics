"""Draw the pilot support, benchmark and anchor-grid figures."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from matplotlib.ticker import PercentFormatter

navy = "#152F46"
teal = "#00766B"
blue = "#3265a4"
gold = "#B44B21"
grey = "#536878"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": navy,
        "axes.labelcolor": navy,
        "axes.edgecolor": "#b6c5cc",
        "xtick.color": grey,
        "ytick.color": grey,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 12,
        "figure.facecolor": "white",
    }
)
o = pd.read_csv("extended.csv")
b = pd.read_csv("background.csv.gz")
su = pd.read_csv("summary.csv")


def save(f, n):
    f.savefig(n + ".png", dpi=155, bbox_inches="tight", pad_inches=0.12)
    plt.close(f)


f, axes = plt.subplots(1, 2, figsize=(11, 3.8), layout="constrained")
ax = axes[0]
for g, tag, c in [
    (b[~b.selected].Z, "Other contacts", grey),
    (b[b.selected].Z, "Selected contacts", gold),
    (o.Z, "Eligible pairs", teal),
]:
    ax.ecdf(g, label=tag, color=c, lw=2.2)
ax.set(
    xlabel="Native preference Z  ·  higher is more favourable",
    ylabel="Cumulative fraction",
    xlim=(-3.25, 3.3),
    ylim=(0, 1.04),
)
ax.legend(frameon=False, fontsize=9, loc="upper left")
ax.set_title("A    Selection changes the sample")
ax = axes[1]
for name, c in [("hnet", teal), ("dmutv5", gold)]:
    v = o[o.stratum == name]
    ax.scatter(v.Z, v.exp_pct, s=17, alpha=0.62, edgecolors="none", c=c, label=name)
ax.set(xlabel="Native preference Z", ylabel="Experimental native percentile", ylim=(0.68, 1.018))
ax.yaxis.set_major_formatter(PercentFormatter(1))
ax.legend(frameon=False, loc="lower left")
ax.set_title("B    Native stability ranks near the ceiling")
for ax in axes:
    ax.grid(axis="y", alpha=0.18)
    ax.set_axisbelow(True)
save(f, "support")
f, ax = plt.subplots(figsize=(9.6, 3.05), layout="constrained")
s = su[(su.scope == "expanded") & (su.block == "cluster")].set_index("metric")
items = [
    ("empirical_r", "Other-cluster amino-acid table"),
    ("matrix_r", "AWSEM-derived model"),
    ("charge_r", "Opposite-charge preference"),
    ("direct_r", "Fixed direct potential"),
    ("noelec_r", "Model without electrostatics"),
]
for y, (k, name) in enumerate(items):
    r = s.loc[k]
    co = teal if y == 1 else navy
    ax.plot([r.lo, r.hi], [y, y], color=co, lw=2.5, solid_capstyle="round")
    ax.scatter(r.estimate, y, color=co, s=48)
    ax.text(
        0.242, y, f"{r.estimate:.3f}   [{r.lo:.3f}, {r.hi:.3f}]", va="center", color=co, fontsize=10
    )
ax.set_yticks(range(len(items)), [k for _, k in items])
ax.set_ylim(4.55, -0.6)
ax.set_xlim(0, 0.337)
ax.set_xticks(np.arange(0, 0.24, 0.05))
ax.set_xlabel("Mean within-pair Pearson r    ·    95% cluster bootstrap interval")
ax.grid(axis="x", alpha=0.22)
ax.set_axisbelow(True)
ax.spines["bottom"].set_bounds(0, 0.23)
save(f, "benchmark")
a = pd.read_pickle("scored.pkl")
f, axs = plt.subplots(1, 4, figsize=(12.6, 3.7), layout="constrained")
cm = LinearSegmentedColormap.from_list("couple", ["#ac421e", "#f9f8f4", "#00746a"])
A = "QENHDRKTSAGMCLVIWYFP"
for ix, n in enumerate(["2KCM.pdb_hnet0", "1QKX.pdb_dmutv5_10Y:52Y"]):
    t = o[o.pair == n].iloc[0]
    for k, (col, lab) in enumerate([("thermo_dynamics", "Experiment"), ("model_R", "Model")]):
        ax = axs[ix * 2 + k]
        g = a[a.pair_name == n].pivot(index="aa1", columns="aa2", values=col).values
        norm = g / g.std()
        ax.imshow(norm, cmap=cm, vmin=-3, vmax=3, interpolation="nearest")
        ax.set_xticks(range(20), list(A), fontsize=7)
        ax.set_yticks(range(20), list(A), fontsize=7)
        ax.tick_params(length=0, pad=2)
        ax.add_patch(
            Rectangle(
                (A.index(t.aa[1]) - 0.5, A.index(t.aa[0]) - 0.5),
                1,
                1,
                fill=False,
                lw=1.6,
                color="black",
            )
        )
        ax.set_xlabel("Site " + str(t.j), fontsize=9)
        ax.set_ylabel("Site " + str(t.i), fontsize=9)
        ax.set_title(t.domain[:4] + "  /  " + lab, fontsize=11)
save(f, "anchors")
