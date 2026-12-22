"""
Figure 1: map of the study area (174 mm wide, 600 dpi, RGB).

Run:      python bob_map.py --data <folder with the .nc files>
          (after bob_insitu_check.py, which writes the positions of the chlorophyll-a samples)
Input:    eez/EEZ.shp, map/*.geojson, GLORYS_TS_0_200m_BoB_1998_2025.nc, output/insitu_chlorophyll.csv
Output:   figures/Fig1.png

Coastline, rivers and land borders: Natural Earth 1:10m (public domain, naturalearthdata.com).
Water depth: deepest level with data in the GLORYS12V1 grid, which was downloaded down to 186 m.
"""
import argparse
from pathlib import Path

import geopandas as gpd
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shapely
import xarray as xr
from matplotlib.colors import BoundaryNorm, ListedColormap

import bob_figures as style                              # same fonts, sizes and saving as Figs. 2 and 3
from bob_insitu_check import STATIONS

HERE = Path(__file__).resolve().parent
LAND, COAST, RIVER, EEZ_COLOR = "#E9E4DA", "#7A7468", "#4F8FBF", "#B5521B"
BLUES = ["#EAF3F9", "#CBE1EF", "#A3CAE1", "#74AED0", "#4A8DB7"]
BOUNDS = [0, 20, 50, 100, 180, 1000]
LABELS = ["< 20", "20–50", "50–100", "100–180", "> 180"]


def text(ax, x, y, s, **kw):
    """Map label with a white outline."""
    kw = {"ha": "center", "va": "center", "fontsize": 8, **kw}
    return ax.text(x, y, s, path_effects=[pe.withStroke(linewidth=2, foreground="white")], **kw)


def bottom_depth(path):
    ds = xr.open_dataset(path)
    v = np.isfinite(ds.thetao.isel(time=0).values)
    z = np.where(v, ds.depth.values[:, None, None], np.nan)
    deepest = np.where(v.any(0), np.nanmax(np.where(v, z, 0), 0), np.nan)
    return ds.longitude.values, ds.latitude.values, deepest


def figure(data, out):
    layer = lambda name: gpd.read_file(HERE / "map" / f"{name}.geojson")
    eez = gpd.read_file(HERE / "eez" / "EEZ.shp").to_crs("EPSG:4326").union_all()
    fig = plt.figure(figsize=(style.WIDTH, 5.0))
    ax = fig.add_axes([.065, .06, .61, .92])
    x0, x1, y0, y1 = 87.6, 93.0, 17.5, 23.0

    lon, lat, z = bottom_depth(data / "GLORYS_TS_0_200m_BoB_1998_2025.nc")
    cmap, norm = ListedColormap(BLUES), BoundaryNorm(BOUNDS, len(BLUES))
    ax.set_facecolor("white")
    mesh = ax.pcolormesh(lon, lat, np.ma.masked_invalid(z), cmap=cmap, norm=norm, shading="nearest", rasterized=True)
    layer("land").plot(ax=ax, facecolor=LAND, edgecolor=COAST, lw=.5, zorder=2)
    layer("rivers").query("scalerank < 5").plot(ax=ax, color=RIVER, lw=1, zorder=2.5)
    layer("borders").plot(ax=ax, color=COAST, lw=.7, ls=(0, (4, 2)), zorder=2.6)

    # only the limit at sea: the polygon also follows every channel and island of the delta
    near_land = layer("land").union_all().buffer(.09)
    sea = shapely.line_merge(shapely.boundary(eez).difference(near_land))
    parts = [g for g in shapely.get_parts(sea) if g.length > .3]
    gpd.GeoSeries(parts).plot(ax=ax, color=EEZ_COLOR, lw=1.5, zorder=4)
    for y in (20, 21):                                   # limits between the zones, inside the EEZ only
        line = shapely.LineString([(x0, y), (x1, y)]).intersection(eez)
        gpd.GeoSeries([line]).plot(ax=ax, color=EEZ_COLOR, lw=1.3, ls="--", zorder=4)

    s = pd.read_csv(HERE / "output" / "insitu_chlorophyll.csv")
    ax.scatter(s.lon, s.lat, s=9, marker="o", facecolor="white", edgecolor=style.DARK, lw=.6, zorder=5)
    p = np.array([(v[2], v[1]) for v in STATIONS.values()])
    ax.scatter(p[:, 0], p[:, 1], s=26, marker="^", color=style.DARK, edgecolor="white", lw=.5, zorder=6)

    bold = {"fontweight": "bold", "color": EEZ_COLOR, "zorder": 7}
    text(ax, 90.15, 21.52, "Coastal zone", **bold)
    text(ax, 90.55, 20.62, "Middle zone", **bold)
    text(ax, 90.55, 19.45, "Offshore zone", **bold)
    text(ax, 88.25, 22.75, "INDIA", color=style.GREY, zorder=7)
    text(ax, 89.75, 22.8, "BANGLADESH", color=style.GREY, zorder=7)
    text(ax, 92.72, 20.95, "MYANMAR", color=style.GREY, zorder=7, rotation=-62)
    text(ax, 88.45, 18.2, "Bay of Bengal", style="italic", color="#2B5F80", fontsize=9, zorder=7)

    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect(1 / np.cos(np.deg2rad(20.3)))
    ax.set_xticks(range(88, 94), [f"{v}° E" for v in range(88, 94)])
    ax.set_yticks(range(18, 24), [f"{v}° N" for v in range(18, 24)])
    ax.set(xlabel="", ylabel="")
    for side in ax.spines.values():
        side.set_visible(True)
    km = 100 / (111.32 * np.cos(np.deg2rad(17.8)))       # scale bar at 17.8 N
    ax.plot([91.75, 91.75 + km], [17.72, 17.72], color=style.DARK, lw=2, solid_capstyle="butt", zorder=7)
    text(ax, 91.75 + km / 2, 17.86, "100 km", zorder=7)

    # position of the map in the region
    inset = fig.add_axes([.745, .68, .245, .29])
    layer("land_wide").plot(ax=inset, facecolor=LAND, edgecolor=COAST, lw=.4)
    inset.set_facecolor(BLUES[1])
    inset.add_patch(plt.Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, edgecolor=EEZ_COLOR, lw=1.5))
    text(inset, 80.4, 21.5, "INDIA", color=style.GREY)
    text(inset, 87.2, 12.5, "Bay of\nBengal", style="italic", color="#2B5F80")
    inset.set_xlim(76, 100)
    inset.set_ylim(5, 27)
    inset.set_aspect(1 / np.cos(np.deg2rad(16)))
    inset.set_xticks([80, 90], ["80° E", "90° E"])
    inset.set_yticks([10, 20], ["10° N", "20° N"])
    inset.set(xlabel="", ylabel="")
    for side in inset.spines.values():
        side.set_visible(True)

    line = plt.Line2D
    keys = [line([], [], color=EEZ_COLOR, lw=1.5, label="EEZ limit at sea"),
            line([], [], color=EEZ_COLOR, lw=1.3, ls="--", label="Limit between zones"),
            line([], [], color=RIVER, lw=1, label="River"),
            line([], [], color=COAST, lw=.7, ls=(0, (4, 2)), label="Land border"),
            line([], [], marker="^", ls="", ms=5.5, color=style.DARK, label="Temperature and\nsalinity profile, 2016"),
            line([], [], marker="o", ls="", ms=3.6, mfc="white", mec=style.DARK, mew=.6, label="Chl-a sample, 2016")]
    fig.legend(handles=keys, loc="upper left", bbox_to_anchor=(.70, .62), handletextpad=.7, labelspacing=.55)
    depth = [plt.Rectangle((0, 0), 1, 1, facecolor=c, edgecolor=COAST, lw=.4) for c in BLUES]
    fig.legend(depth, LABELS, loc="upper left", bbox_to_anchor=(.70, .29), title="Water depth (m)",
               title_fontsize=8, alignment="left", handletextpad=.7, labelspacing=.4)
    style.FIG = out
    style.save(fig, "Fig1.png")
    return fig


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Map of the study area")
    ap.add_argument("--data", type=Path, default=HERE.parent / "bob_eez_data")
    a = ap.parse_args()
    if not (HERE / "output" / "insitu_chlorophyll.csv").exists():
        raise SystemExit("Run bob_insitu_check.py first.")
    (HERE / "figures").mkdir(exist_ok=True)
    plt.close(figure(a.data, HERE / "figures"))
    print(f"The map is in {HERE / 'figures'}")
