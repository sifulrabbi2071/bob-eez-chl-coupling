"""
Figures 2 and 3 of the manuscript, prepared for Thalassas
(174 mm wide, 600 dpi, lettering of 8-9 pt, no titles inside the figures).

Run bob_analysis.py first, then:   python bob_figures.py
Input:    output/fig1_*.csv, output/fig2_*.csv
Output:   figures/Fig2.png, figures/Fig3.png
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

HERE = Path(__file__).resolve().parent
OUT, FIG = HERE / "output", HERE / "figures"
BLUE, ORANGE, GREY, DARK = "#1F6FA8", "#B5521B", "#6B6B6B", "#333333"
WIDTH = 174 / 25.4                                       # inches

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                     "font.size": 9, "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "savefig.dpi": 600, "savefig.bbox": "standard", "mathtext.default": "regular"})


def save(fig, name):
    """PNG without a transparency channel (the journal asks for RGB)."""
    fig.savefig(FIG / name)
    with Image.open(FIG / name) as im:
        im.convert("RGB").save(FIG / name, dpi=(600, 600))


def letter(ax, text, x=0.0, y=1.03):
    ax.text(x, y, text, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")


def figure_latitude():
    d = pd.read_csv(OUT / "fig1_latitude_profile.csv")
    fig, ax = plt.subplots(1, 4, figsize=(WIDTH, 3.9), sharey=True, gridspec_kw={"width_ratios": [1, 1, 1, .7]})
    fig.subplots_adjust(left=.085, right=.985, wspace=.12, bottom=.235, top=.93)
    panels = [("SW monsoon", "SSS", "Partial correlation with\nsalinity, SW monsoon", BLUE),
              ("post-monsoon", "SSS", "Partial correlation with\nsalinity, post-monsoon", BLUE),
              ("winter", "SST", "Partial correlation with\ntemperature, winter", ORANGE)]
    for i, (season, var, label, color) in enumerate(panels):
        a, s = ax[i], d[d.season == season]
        o, g = s[s.chl == "OCCCI"], s[s.chl == "GlobColour"]
        sig = (o[f"{var}_hi"] < 0) | (o[f"{var}_lo"] > 0)
        a.axvline(0, color=GREY, lw=.8)
        a.fill_betweenx(o.lat, o[f"{var}_lo"], o[f"{var}_hi"], color=color, alpha=.18, lw=0)
        a.plot(o[f"r_{var}"], o.lat, color=color, lw=1.6)
        a.plot(g[f"r_{var}"], g.lat, color=DARK, lw=1, ls="--")
        a.scatter(o[f"r_{var}"][sig], o.lat[sig], s=18, color=color, zorder=4)
        a.scatter(o[f"r_{var}"][~sig], o.lat[~sig], s=18, facecolor="white", edgecolor=color, zorder=4)
        a.set_xlim(-1, .7)
        a.set_xticks([-.8, -.4, 0, .4], ["−0.8", "−0.4", "0", "0.4"])
        a.set_xlabel(label)
    ag = d.drop_duplicates("lat")
    ax[3].plot(ag.agreement, ag.lat, color=DARK, lw=1.4, marker="s", ms=3)
    ax[3].set_xlim(0, 1)
    ax[3].set_xticks([0, .5, 1], ["0", "0.5", "1"])
    ax[3].set_xlabel("Correlation of the\ntwo products")
    for a, k in zip(ax, "abcd"):
        a.axhspan(21.125, 22.5, color="black", alpha=.07, lw=0)       # agreement below 0.6
        a.set_ylim(18.3, 22.5)
        a.set_yticks(range(19, 23), [f"{y}° N" for y in range(19, 23)])
        letter(a, k)
    ax[0].set_ylabel("Latitude")
    # one key for all panels, in neutral grey because the panels use two colors
    line = plt.Line2D
    keys = [(plt.Rectangle((0, 0), 1, 1, color=GREY, alpha=.25, lw=0), "95% interval, OC-CCI"),
            (line([], [], color=GREY, lw=1.6, marker="o", ms=4.5), "OC-CCI, interval excludes 0"),
            (line([], [], color=GREY, lw=1.6, marker="o", ms=4.5, mfc="white"), "OC-CCI, interval includes 0"),
            (line([], [], color=DARK, lw=1, ls="--"), "GlobColour")]
    fig.legend(*zip(*keys), ncol=4, loc="lower center", bbox_to_anchor=(.53, 0), columnspacing=1.6, handletextpad=.6)
    save(fig, "Fig2.png")
    return fig


def figure_winter():
    d, q = pd.read_csv(OUT / "fig2_winter_structure.csv"), pd.read_csv(OUT / "fig2_carry_over.csv", index_col=0)
    names = {"SST": "Sea surface\ntemperature", "SSS": "Sea surface\nsalinity", "mld": "Mixed-layer\ndepth", "strat": "Stratification,\n0–30 m"}
    fig, ax = plt.subplots(1, 3, figsize=(WIDTH, 3.3))
    for a, box in zip(ax, ([.125, .285, .235, .645], [.385, .285, .235, .645], [.765, .285, .22, .645])):
        a.set_position(box)
    for i, zone in enumerate(("middle", "offshore")):
        a = ax[i]
        a.axvline(0, color=GREY, lw=.8)
        for chl, shift, marker, face, label in (("OCCCI", -.14, "o", BLUE, "OC-CCI"), ("GlobColour", .14, "s", "white", "GlobColour")):
            w = d[(d.chl == chl) & (d.zone == zone)].set_index("variable").loc[list(names)]
            y = np.arange(4) + shift
            a.hlines(y, w.lo, w.hi, color=BLUE, lw=1.2)
            a.scatter(w.r, y, s=26, marker=marker, facecolor=face, edgecolor=BLUE, zorder=3, label=label)
        a.set_ylim(3.5, -.5)
        a.set_yticks(range(4), list(names.values()) if i == 0 else [""]*4)
        a.set_xlim(-.75, .8)
        a.set_xticks([-.6, -.3, 0, .3, .6], ["−0.6", "−0.3", "0", "0.3", "0.6"])
        a.set_xlabel(f"Correlation with winter\nchlorophyll-a, {zone} zone")
        letter(a, "ab"[i])
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, ncol=2, loc="lower center", bbox_to_anchor=(.37, 0), handletextpad=.3)
    a, last = ax[2], q.index == 2020
    a.scatter(q.autumn_SSS[~last], q.winter_chl[~last], s=22, color=BLUE, edgecolor="white", lw=.4, zorder=3)
    a.scatter(q.autumn_SSS[last], q.winter_chl[last], s=26, facecolor="white", edgecolor=BLUE, zorder=3)
    a.annotate("2019–20", (q.autumn_SSS[2020], q.winter_chl[2020]), xytext=(6, 0), textcoords="offset points", va="center", fontsize=8)
    x = np.array([q.autumn_SSS.min(), q.autumn_SSS.max()])
    a.plot(x, np.polyval(np.polyfit(q.autumn_SSS, q.winter_chl, 1), x), color=DARK, lw=1.2)
    a.margins(.07)
    a.set_xticks([-4, -2, 0, 2], ["−4", "−2", "0", "2"])
    a.set_yticks([-.05, 0, .05, .1, .15, .2], ["−0.05", "0", "0.05", "0.10", "0.15", "0.20"])
    a.set_xlabel("October–November\nsalinity anomaly")
    a.set_ylabel("Chlorophyll-a anomaly in the\nnext winter (log$_{10}$ mg m$^{-3}$)")
    letter(a, "c")
    save(fig, "Fig3.png")
    return fig


if __name__ == "__main__":
    if not (OUT / "fig1_latitude_profile.csv").exists():
        raise SystemExit("Run bob_analysis.py first.")
    FIG.mkdir(exist_ok=True)
    plt.close(figure_latitude())
    plt.close(figure_winter())
    print(f"Figures are in {FIG}")
