"""
Salinity, temperature and satellite chlorophyll-a in the Bangladesh EEZ
=======================================================================
Produces every number in the Methods and Results, and the data behind Figs 1-2.

Run:      python bob_analysis.py
Input:    ../bob_eez_data/*.nc   (from download_bob_data.py)
          eez/EEZ.shp            (Marine Regions, version 12; from prepare_eez.py)
Output:   output/*.csv and a comparison with the numbers in the manuscript

Steps
  1  read the grids and average them over three latitude zones
  2  remove the seasonal cycle and trend, then correlate season by season
  3  test the winter signal against the structure of the water column
  4  compare the results with the numbers written in the manuscript
"""
import argparse
import warnings
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
import xarray as xr
from scipy import stats

warnings.filterwarnings("ignore", category=RuntimeWarning)   # means over empty (land) cells

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"
ZONES = {"coast": (21, 90), "middle": (20, 21), "offshore": (0, 20)}      # degrees north
SEASONS = ["pre-monsoon", "SW monsoon", "post-monsoon", "winter"]
SEASON_OF = {12: "winter", 1: "winter", 2: "winter", 3: "pre-monsoon", 4: "pre-monsoon",
             5: "pre-monsoon", 6: "SW monsoon", 7: "SW monsoon", 8: "SW monsoon",
             9: "SW monsoon", 10: "post-monsoon", 11: "post-monsoon"}
FIRST, LAST = 1998, 2020                                                   # main period
KEY = [("offshore", "SW monsoon", "SSS"), ("middle", "SW monsoon", "SSS"),
       ("middle", "post-monsoon", "SSS"), ("offshore", "winter", "SST"),
       ("middle", "winter", "SST")]                                        # bold in Table 2

NOT_REACHED = {}                                                           # filled by water_column


# ---------------------------------------------------------------- 1. grids and zone means
def eez_mask(lon, lat, polygon):
    """True where the centre of a grid cell lies inside the EEZ."""
    x, y = np.meshgrid(lon, lat)
    return shapely.contains_xy(polygon, x, y)


def read_grid(path, name, polygon, log=False):
    ds = xr.open_dataset(path).sortby("latitude")
    v = ds[name].squeeze(drop=True).values.astype("float64")
    if log:
        v = np.log10(np.where(v > 0, v, np.nan))
    lat, lon = ds.latitude.values, ds.longitude.values
    return {"v": v, "lat": lat, "mask": eez_mask(lon, lat, polygon),
            "time": pd.to_datetime(ds.time.values)}


def band_mean(g, south, north):
    """Cosine-latitude weighted mean over the valid EEZ cells between two latitudes."""
    in_band = ((g["lat"] >= south) & (g["lat"] < north))[:, None]
    w = (g["mask"] & in_band) * np.cos(np.deg2rad(g["lat"]))[:, None]
    ok = np.isfinite(g["v"])
    return np.nansum(np.where(ok, g["v"], 0) * w, (1, 2)) / (ok * w).sum((1, 2))


def density(s, t):
    """Sea water density at the surface (UNESCO 1980 equation of state), kg m-3."""
    pure = (999.842594 + 6.793952e-2*t - 9.09529e-3*t**2 + 1.001685e-4*t**3
            - 1.120083e-6*t**4 + 6.536332e-9*t**5)
    return (pure + s*(0.824493 - 4.0899e-3*t + 7.6438e-5*t**2 - 8.2467e-7*t**3 + 5.3875e-9*t**4)
            + s**1.5*(-5.72466e-3 + 1.0227e-4*t - 1.6546e-6*t**2) + 4.8314e-4*s**2)


def depth_where(x, threshold, depth, bottom, rising):
    """Depth at which x first passes the threshold; the sea floor (or 186 m) if it never does."""
    hit = (x >= threshold[:, None]) if rising else (x <= threshold[:, None])
    i = np.clip(hit.argmax(1), 1, None)
    x1 = np.take_along_axis(x, i[:, None], 1)[:, 0]
    x0 = np.take_along_axis(x, i[:, None] - 1, 1)[:, 0]
    part = np.clip((threshold - x0) / (x1 - x0), 0, 1)
    return np.where(hit.any(1), depth[i-1] + part*(depth[i] - depth[i-1]), bottom[None])


def water_column(path, polygon):
    """Mixed-layer depth, barrier-layer thickness and 0-30 m stratification."""
    ds = xr.open_dataset(path).sortby("latitude")
    z, t, s = ds.depth.values, ds.thetao.values.astype("f8"), ds.so.values.astype("f8")
    rho = density(s, t)
    t0, s0, rho0 = t[:, 0], s[:, 0], rho[:, 0]
    bottom = np.nanmax(np.where(np.isfinite(t[0]), z[:, None, None], np.nan), 0)
    mld = depth_where(rho, density(s0, t0 - 0.2), z, bottom, True)
    ild = depth_where(t, t0 - 0.2, z, bottom, False)
    level = np.abs(z - 30).argmin()
    print(f"stratification uses the level at {z[level]:.1f} m")
    colder = (t <= (t0 - 0.2)[:, None]).any(1)               # is the isothermal-layer threshold reached?
    blt = np.clip(ild - mld, 0, None)
    fields = {"mld": mld, "blt": blt, "blt_reached": np.where(colder, blt, np.nan), "strat": rho[:, level] - rho0}
    deep = np.where(bottom >= 30, 1.0, np.nan)
    base = {"lat": ds.latitude.values, "mask": eez_mask(ds.longitude.values, ds.latitude.values, polygon)}
    out = {k: dict(base, v=np.where(np.isfinite(t0), v, np.nan) * deep) for k, v in fields.items()}
    when = pd.to_datetime(ds.time.values)
    winter = np.isin(when.month, [12, 1, 2]) & (when.year >= FIRST) & (when.year <= LAST)
    for zone, (a, b) in ZONES.items():
        cells = base["mask"] & ((base["lat"] >= a) & (base["lat"] < b))[:, None] & np.isfinite(t0[0])
        print(f"{zone:9s} median depth {np.median(bottom[cells]):4.0f} m, "
              f"cells with 30 m of water {100*np.isfinite(deep[cells]).mean():.0f}%")
        NOT_REACHED[zone] = 100 * (1 - colder[winter][:, cells & np.isfinite(deep)].mean())
        print(f"{'':9s} winter values without a 0.2 C temperature fall above the sea floor {NOT_REACHED[zone]:.0f}%")
    return out


# ---------------------------------------------------------------- 2. anomalies and statistics
def anomaly(d, column, detrend=True):
    """Remove the mean (and linear trend) of each calendar month."""
    out = pd.Series(np.nan, index=d.index)
    for _, rows in d.groupby("month").groups.items():
        q = d.loc[rows, ["year", column]].dropna()
        fit = np.polyval(np.polyfit(q.year, q[column], 1), q.year) if detrend else q[column].mean()
        out.loc[q.index] = q[column] - fit
    return out


def partial_pair(x):
    """x has columns SST, SSS, Chl. Returns r(SST,Chl | SSS) and r(SSS,Chl | SST)."""
    c = np.corrcoef(x.T)
    tc, sc, ts = c[0, 2], c[1, 2], c[0, 1]
    return np.array([(tc - sc*ts) / np.sqrt((1 - sc**2)*(1 - ts**2)),
                     (sc - tc*ts) / np.sqrt((1 - tc**2)*(1 - ts**2))])


def p_boot(v):
    """Two-sided p-value: how often the bootstrap values fall on the other side of zero."""
    return max(2*min((v <= 0).mean(), (v >= 0).mean()), 2/len(v))


def seasonal_partials(df, chl, first, last, detrend=True, min_valid=0.0, n_boot=5000, seed=7):
    """Partial correlations by zone and season, resampling whole years."""
    d = df[(df.year >= first) & (df.year <= last)]
    data = {}
    for z in ZONES:
        e = d.assign(C=d[f"{chl}_{z}"].where(d[f"valid_{chl}_{z}"] >= min_valid))
        q = pd.DataFrame({"y": d.year, "s": d.season, "T": anomaly(e, f"SST_{z}", detrend),
                          "S": anomaly(e, f"SSS_{z}", detrend), "C": anomaly(e, "C", detrend)}).dropna()
        for s in SEASONS:
            data[z, s] = {y: g[["T", "S", "C"]].values for y, g in q[q.s == s].groupby("y")}
    years, rng, none = np.arange(first, last + 1), np.random.default_rng(seed), np.empty((0, 3))

    def estimate(sample):
        return np.array([[partial_pair(np.vstack([data[z, s].get(y, none) for y in sample]))
                          for s in SEASONS] for z in ZONES])

    obs = estimate(years)
    boot = np.array([estimate(rng.choice(years, len(years))) for _ in range(n_boot)])
    rows = []
    for i, z in enumerate(ZONES):
        for j, s in enumerate(SEASONS):
            lo, hi = np.quantile(boot[:, i, j], [.025, .975], axis=0)
            rows.append({"zone": z, "season": s, "n": sum(map(len, data[z, s].values())),
                         "r_SST": obs[i, j, 0], "SST_lo": lo[0], "SST_hi": hi[0], "p_SST": p_boot(boot[:, i, j, 0]),
                         "r_SSS": obs[i, j, 1], "SSS_lo": lo[1], "SSS_hi": hi[1], "p_SSS": p_boot(boot[:, i, j, 1]),
                         "p_difference": p_boot(np.abs(boot[:, i, j, 1]) - np.abs(boot[:, i, j, 0]))})
    return pd.DataFrame(rows)


def benjamini_hochberg(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    adj = np.minimum.accumulate((p[order]*len(p)/np.arange(1, len(p)+1))[::-1])[::-1]
    out = np.empty(len(p))
    out[order] = np.minimum(adj, 1)
    return out


def latitude_profile(df, grids, n_boot=2000, seed=11):
    """The same partial correlations in overlapping 0.5-degree bands (Fig. 2)."""
    keep = ((df.year >= FIRST) & (df.year <= LAST)).values
    years = np.arange(FIRST, LAST + 1)
    rng = np.random.default_rng(seed)
    samples = [rng.choice(years, len(years)) for _ in range(n_boot)]
    rows, none = [], np.empty((0, 3))
    for lat in np.arange(18.5, 22.26, .25):
        d = df.loc[keep, ["year", "month", "season"]].copy()
        for k in ("SST", "SSS", "OCCCI", "GlobColour"):
            d[k] = band_mean(grids[k], lat - .25, lat + .25)[keep]
        a = pd.DataFrame({k: anomaly(d, k) for k in ("SST", "SSS", "OCCCI", "GlobColour")})
        agree = a.OCCCI.corr(a.GlobColour)
        for chl in ("OCCCI", "GlobColour"):
            q = pd.DataFrame({"y": d.year, "s": d.season, "T": a.SST, "S": a.SSS, "C": a[chl]}).dropna()
            for s in SEASONS[1:]:
                g = {y: v[["T", "S", "C"]].values for y, v in q[q.s == s].groupby("y")}
                r = partial_pair(np.vstack(list(g.values())))
                row = {"lat": lat, "chl": chl, "season": s, "r_SST": r[0], "r_SSS": r[1], "agreement": agree}
                if chl == "OCCCI":
                    b = np.array([partial_pair(np.vstack([g.get(y, none) for y in smp])) for smp in samples])
                    lo, hi = np.quantile(b, [.025, .975], axis=0)
                    row.update(SST_lo=lo[0], SST_hi=hi[0], SSS_lo=lo[1], SSS_hi=hi[1])
                rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- 3. winter
def partial(d, y, x, control):
    m = np.column_stack([np.ones(len(d))] + [d[c] for c in control])
    rest = lambda v: v - m @ np.linalg.lstsq(m, v, rcond=None)[0]
    return np.corrcoef(rest(d[y].values), rest(d[x].values))[0, 1]


def winter_structure(df, n_boot=2000, seed=5):
    """Winter Chl-a against the water column, resampling whole winters (Fig. 3a, b)."""
    d, rows = df[df.year <= LAST], []
    names = ("SST", "SSS", "mld", "blt", "blt_reached", "strat")
    for chl in ("OCCCI", "GlobColour"):
        for z in ("middle", "offshore"):
            q = pd.DataFrame({"winter": d.winter, "month": d.month, "C": anomaly(d, f"{chl}_{z}"),
                              **{k: anomaly(d, f"{k}_{z}") for k in names}})
            q = q[q.month.isin([12, 1, 2])].dropna()
            ids = q.winter.unique()
            part, rng = {w: q[q.winter == w] for w in ids}, np.random.default_rng(seed)
            boots = [pd.concat([part[w] for w in rng.choice(ids, len(ids))]) for _ in range(n_boot)]
            tests = {k: (lambda h, k=k: np.corrcoef(h.C, h[k])[0, 1]) for k in names}
            tests["SST | strat"] = lambda h: partial(h, "C", "SST", ["strat"])
            tests["SST with strat"] = lambda h: np.corrcoef(h.SST, h.strat)[0, 1]      # without Chl-a
            for k, f in tests.items():
                v = np.array([f(h) for h in boots])
                rows.append({"chl": chl, "zone": z, "variable": k, "n": len(q), "r": f(q),
                             "lo": np.quantile(v, .025), "hi": np.quantile(v, .975), "p": p_boot(v),
                             "r_SST_SSS": np.corrcoef(q.SST, q.SSS)[0, 1]})
    return pd.DataFrame(rows)


def winter_blocks(df, n_boot=5000, seed=7):
    """Winter partial correlations again, resampling whole winters (December with the next
    January and February) and not calendar years (Section 3.6)."""
    d, rows = df[df.year <= LAST], []
    for z in ("middle", "offshore"):
        q = pd.DataFrame({"winter": d.winter, "month": d.month, "T": anomaly(d, f"SST_{z}"),
                          "S": anomaly(d, f"SSS_{z}"), "C": anomaly(d, f"OCCCI_{z}")})
        q = q[q.month.isin([12, 1, 2])].dropna()
        g = {w: v[["T", "S", "C"]].values for w, v in q.groupby("winter")}
        ids, rng = list(g), np.random.default_rng(seed)
        r = partial_pair(np.vstack(list(g.values())))
        b = np.array([partial_pair(np.vstack([g[w] for w in rng.choice(ids, len(ids))])) for _ in range(n_boot)])
        lo, hi = np.quantile(b, [.025, .975], axis=0)
        rows.append({"zone": z, "winters": len(ids), "n": len(q), "r_SST": r[0], "SST_lo": lo[0], "SST_hi": hi[0],
                     "p_SST": p_boot(b[:, 0]), "r_SSS": r[1], "SSS_lo": lo[1], "SSS_hi": hi[1], "p_SSS": p_boot(b[:, 1]),
                     "p_difference": p_boot(np.abs(b[:, 1]) - np.abs(b[:, 0]))})
    return pd.DataFrame(rows)


def leave_one_out(df):
    """The five main associations without each year (or winter) in turn, and with ranks (Section 3.6)."""
    d, rows = df[(df.year >= FIRST) & (df.year <= LAST)], []
    for z, s, x in KEY:
        q = pd.DataFrame({"y": d.winter if s == "winter" else d.year, "s": d.season, "T": anomaly(d, f"SST_{z}"),
                          "S": anomaly(d, f"SSS_{z}"), "C": anomaly(d, f"OCCCI_{z}")}).dropna()
        q, k = q[q.s == s], ("SST", "SSS").index(x)
        r = lambda h: partial_pair(h[["T", "S", "C"]].values)[k]
        out = {y: r(q[q.y != y]) for y in q.y.unique()}
        weakest = min(out, key=lambda y: abs(out[y]))
        rows.append({"zone": z, "season": s, "variable": x, "r": r(q), "weakest_r": out[weakest], "without": weakest,
                     "reduction": abs(r(q)) - abs(out[weakest]), "rank_r": r(q[["T", "S", "C"]].rank())})
    return pd.DataFrame(rows)


def carry_over(df, chl, z):
    """Oct-Nov salinity and mean Chl-a of the next December-February (Fig. 3c)."""
    d = df[df.year <= LAST]
    s, c = anomaly(d, f"SSS_{z}"), anomaly(d, f"{chl}_{z}")
    w = pd.DataFrame({"winter": d.winter, "month": d.month, "C": c})
    w = w[w.month.isin([12, 1, 2])].groupby("winter").C.agg(["mean", "count"])
    w = w[w["count"] == 3]["mean"]                       # complete winters only
    autumn = s[d.month.isin([10, 11])].groupby(d.year).mean()
    return pd.DataFrame({"autumn_SSS": autumn.reindex(w.index - 1).values, "winter_chl": w.values},
                        index=w.index).dropna()


# ---------------------------------------------------------------- 4. comparison with the text
def check(results):
    """Numbers as written in the manuscript against the numbers just computed."""
    bad = 0
    print("\nCOMPARISON WITH THE MANUSCRIPT")
    for label, written, computed in results:
        three_decimals = abs(written*100 - round(written*100)) > 1e-6
        ok = abs(written - computed) <= (0.00051 if three_decimals else 0.0051)
        bad += not ok
        print(f"  {'ok ' if ok else 'DIFFERS'}  {label:58s} text {written:+.3f}   computed {computed:+.3f}")
    print(f"\n{len(results) - bad} of {len(results)} numbers agree."
          + ("" if not bad else "  Correct the text where it says DIFFERS."))


def main():
    ap = argparse.ArgumentParser(description="Bangladesh EEZ chlorophyll analysis")
    ap.add_argument("--data", type=Path, default=HERE.parent / "bob_eez_data", help="folder with the .nc files")
    ap.add_argument("--eez", type=Path, default=HERE / "eez" / "EEZ.shp", help="EEZ shapefile")
    a = ap.parse_args()
    files = {"SST": ("GLORYS_SST_BoB_1998_2025.nc", "thetao"), "SSS": ("GLORYS_SSS_BoB_1998_2025.nc", "so"),
             "OCCCI": ("OCCCI_CHL_BoB_1998_2025.nc", "CHL"), "GlobColour": ("GlobColour_CHL_BoB_1998_2025.nc", "CHL")}
    profiles = a.data / "GLORYS_TS_0_200m_BoB_1998_2025.nc"
    missing = [str(p) for p in [a.eez, profiles, *(a.data / f for f, _ in files.values())] if not p.exists()]
    if missing:
        raise SystemExit("These files were not found:\n  " + "\n  ".join(missing))
    OUT.mkdir(exist_ok=True)

    print("[1/4] reading the grids")
    eez = gpd.read_file(a.eez).to_crs("EPSG:4326")
    polygon = eez.union_all()
    shapely.prepare(polygon)
    area = eez.to_crs("+proj=aea +lat_1=15 +lat_2=23 +lon_0=90").area.sum() / 1e6
    grids = {k: read_grid(a.data / f, v, polygon, log=(v == "CHL")) for k, (f, v) in files.items()}
    t = grids["SST"]["time"]
    for k, g in grids.items():
        if not g["time"].to_period("M").equals(t.to_period("M")):
            raise SystemExit(f"{k} does not cover the same months as SST")
    df = pd.DataFrame({"year": t.year, "month": t.month})
    df["season"] = df.month.map(SEASON_OF)
    df["winter"] = np.where(df.month == 12, df.year + 1, df.year)
    column = water_column(profiles, polygon)
    for z, (s, n) in ZONES.items():
        for k, g in {**grids, **column}.items():
            df[f"{k}_{z}"] = band_mean(g, s, n)
        for k in ("OCCCI", "GlobColour"):
            g = grids[k]
            sea = np.isfinite(g["v"]).any(0) & g["mask"] & ((g["lat"] >= s) & (g["lat"] < n))[:, None]
            df[f"valid_{k}_{z}"] = np.isfinite(g["v"][:, sea]).mean(1)
    df.to_csv(OUT / "zone_series.csv", index=False)
    main_years = df.year.between(FIRST, LAST)
    print(f"EEZ area {area:,.0f} km2; main period {main_years.sum()} months")
    print("mean share of valid OC-CCI cells:")
    print(df[main_years].groupby("season")[[f"valid_OCCCI_{z}" for z in ZONES]].mean().round(2).to_string())

    print("\n[2/4] seasonal partial correlations (a few minutes)")
    versions = {"OC-CCI 1998-2020 (main)": dict(chl="OCCCI", first=1998, last=2020),
                "GlobColour 1998-2020": dict(chl="GlobColour", first=1998, last=2020),
                "OC-CCI not detrended": dict(chl="OCCCI", first=1998, last=2020, detrend=False),
                "OC-CCI 1998-2025": dict(chl="OCCCI", first=1998, last=2025),
                "OC-CCI 2005-2020": dict(chl="OCCCI", first=2005, last=2020),
                "OC-CCI 1998-2004": dict(chl="OCCCI", first=1998, last=2004),
                "OC-CCI half of cells valid": dict(chl="OCCCI", first=1998, last=2020, min_valid=.5)}
    parts = []
    for name, kw in versions.items():
        print("   ", name)
        r = seasonal_partials(df, **kw)
        r.insert(0, "version", name)
        parts.append(r)
    table2 = parts[0].copy()
    adj = benjamini_hochberg(np.r_[table2.p_SST, table2.p_SSS])
    table2["p_SST_adjusted"], table2["p_SSS_adjusted"] = adj[:12], adj[12:]
    table2.to_csv(OUT / "table2_main.csv", index=False)
    pd.concat(parts).to_csv(OUT / "sensitivity.csv", index=False)
    print("    latitude bands")
    prof = latitude_profile(df, grids)
    prof.to_csv(OUT / "fig1_latitude_profile.csv", index=False)

    print("\n[3/4] winter")
    winter = winter_structure(df)
    winter.to_csv(OUT / "fig2_winter_structure.csv", index=False)
    blocks = winter_blocks(df)
    blocks.to_csv(OUT / "winter_blocks.csv", index=False)
    loo = leave_one_out(df)
    loo.to_csv(OUT / "leave_one_out.csv", index=False)
    carry = {(c, z): carry_over(df, c, z) for c in ("OCCCI", "GlobColour") for z in ("middle", "offshore")}
    carry["OCCCI", "middle"].to_csv(OUT / "fig2_carry_over.csv")

    print("\n[4/4] summary")
    print(table2.round(3).to_string(index=False))
    sens = pd.concat(parts).set_index(["version", "zone", "season"])
    print("\nThe five associations in bold (r / p):")
    for v in versions:
        print(f"  {v:28s}" + "  ".join(f"{sens.loc[(v, z, s), 'r_'+x]:+.2f}/{sens.loc[(v, z, s), 'p_'+x]:.3f}" for z, s, x in KEY))
    print("\n" + winter.round(3).to_string(index=False))
    print("\nwhole winters resampled:\n" + blocks.round(4).to_string(index=False))
    print("\none year or winter left out at a time:\n" + loo.round(3).to_string(index=False))

    m = table2.set_index(["zone", "season"])
    w = winter.set_index(["chl", "zone", "variable"])
    ag = prof.drop_duplicates("lat").set_index("lat").agreement
    pear = lambda q: stats.pearsonr(q.autumn_SSS, q.winter_chl)
    cm, cg, co = carry["OCCCI", "middle"], carry["GlobColour", "middle"], carry["OCCCI", "offshore"]
    res = []
    text = {("offshore", "pre-monsoon"): (.05, -.27, .31, -.01, -.39, .35), ("offshore", "SW monsoon"): (.14, -.11, .36, -.47, -.59, -.35),
            ("offshore", "post-monsoon"): (-.31, -.60, .05, -.14, -.41, .17), ("offshore", "winter"): (-.33, -.53, -.10, .04, -.15, .24),
            ("middle", "pre-monsoon"): (-.21, -.46, .08, .08, -.14, .30), ("middle", "SW monsoon"): (.33, -.003, .56, -.38, -.50, -.18),
            ("middle", "post-monsoon"): (-.38, -.68, .01, -.67, -.84, -.31), ("middle", "winter"): (-.31, -.52, -.04, -.05, -.29, .13),
            ("coast", "pre-monsoon"): (-.07, -.47, .28, .08, -.37, .36), ("coast", "SW monsoon"): (.20, -.12, .44, .01, -.22, .21),
            ("coast", "post-monsoon"): (.27, -.18, .60, -.01, -.38, .32), ("coast", "winter"): (.08, -.18, .40, .18, -.23, .50)}
    for k, vals in text.items():
        for col, v in zip(("r_SST", "SST_lo", "SST_hi", "r_SSS", "SSS_lo", "SSS_hi"), vals):
            res.append((f"Table 2, {k[0]}, {k[1]}, {col}", v, m.loc[k, col]))
    res += [("3.2 offshore SW monsoon, p difference", .006, m.loc[("offshore", "SW monsoon"), "p_difference"]),
            ("3.2 middle SW monsoon, p salinity", .001, m.loc[("middle", "SW monsoon"), "p_SSS"]),
            ("3.2 middle SW monsoon, p difference", .74, m.loc[("middle", "SW monsoon"), "p_difference"]),
            ("3.2 middle post-monsoon, p temperature", .056, m.loc[("middle", "post-monsoon"), "p_SST"]),
            ("3.2 middle post-monsoon, p difference", .24, m.loc[("middle", "post-monsoon"), "p_difference"]),
            ("3.2 offshore post-monsoon, p salinity", .37, m.loc[("offshore", "post-monsoon"), "p_SSS"]),
            ("3.3 offshore winter, p temperature", .004, m.loc[("offshore", "winter"), "p_SST"]),
            ("3.3 middle winter, p temperature", .027, m.loc[("middle", "winter"), "p_SST"]),
            ("3.3 offshore winter, p difference", .039, m.loc[("offshore", "winter"), "p_difference"]),
            ("3.3 middle winter, p difference", .24, m.loc[("middle", "winter"), "p_difference"]),
            ("3.3 middle winter, adjusted p", .13, m.loc[("middle", "winter"), "p_SST_adjusted"]),
            ("3.1 agreement, lowest 18.5-21 N", .72, ag[ag.index <= 21].min()), ("3.1 agreement, highest 18.5-21 N", .91, ag[ag.index <= 21].max()),
            ("3.1 agreement at 21.25 N", .53, ag[21.25])]
    for z, var, r, lo, hi in (("middle", "strat", .44, .22, .61), ("offshore", "strat", .40, .10, .62), ("middle", "mld", -.20, -.35, -.03),
                              ("offshore", "mld", -.28, -.46, -.02), ("middle", "SST | strat", -.21, -.44, -.01), ("offshore", "SST | strat", -.22, -.44, -.02),
                              ("middle", "blt", -.38, -.65, .18), ("offshore", "blt", -.17, -.44, .23), ("middle", "blt_reached", -.35, -.63, .19),
                              ("middle", "SST with strat", -.48, -.72, -.12), ("offshore", "SST with strat", -.49, -.67, -.20)):
        for col, v in (("r", r), ("lo", lo), ("hi", hi)):
            res.append((f"3.4 {z}, winter{'' if 'with' in var else ' Chl-a and'} {var}, {col}", v, w.loc[("OCCCI", z, var), col]))
    res += [("3.4 middle, winter Chl-a and SST, r", -.38, w.loc[("OCCCI", "middle", "SST"), "r"]),
            ("3.4 offshore, winter Chl-a and SST, r", -.38, w.loc[("OCCCI", "offshore", "SST"), "r"]),
            ("3.4 temperature-salinity r, middle", .50, w.loc[("OCCCI", "middle", "SST"), "r_SST_SSS"]),
            ("3.4 temperature-salinity r, offshore", .62, w.loc[("OCCCI", "offshore", "SST"), "r_SST_SSS"]),
            ("3.5 carry-over r, OC-CCI", -.53, pear(cm)[0]), ("3.5 carry-over p, OC-CCI", .010, pear(cm)[1]),
            ("3.5 carry-over r, GlobColour", -.54, pear(cg)[0]), ("3.5 carry-over p, GlobColour", .010, pear(cg)[1]),
            ("3.5 r without 2019-20, OC-CCI", -.39, pear(cm.drop(2020))[0]), ("3.5 p without 2019-20, OC-CCI", .085, pear(cm.drop(2020))[1]),
            ("3.5 r without 2019-20, GlobColour", -.40, pear(cg.drop(2020))[0]), ("3.5 p without 2019-20, GlobColour", .071, pear(cg.drop(2020))[1]),
            ("3.5 offshore r", -.12, pear(co)[0]), ("3.5 offshore p", .59, pear(co)[1]),
            ("3.6 middle winter, not detrended, r", -.24, sens.loc[("OC-CCI not detrended", "middle", "winter"), "r_SST"]),
            ("3.6 middle winter, not detrended, p", .088, sens.loc[("OC-CCI not detrended", "middle", "winter"), "p_SST"]),
            ("3.6 1998-2004 offshore SW monsoon, r", -.48, sens.loc[("OC-CCI 1998-2004", "offshore", "SW monsoon"), "r_SSS"]),
            ("3.6 1998-2004 offshore SW monsoon, p", .025, sens.loc[("OC-CCI 1998-2004", "offshore", "SW monsoon"), "p_SSS"])]
    wb = blocks.set_index("zone")
    res += [("3.6 middle winter, whole winters, p temperature", .009, wb.loc["middle", "p_SST"]),
            ("3.6 offshore winter, whole winters, p temperature", .006, wb.loc["offshore", "p_SST"]),
            ("3.6 offshore winter, whole winters, p difference", .10, wb.loc["offshore", "p_difference"]),
            ("2.4 middle winter, threshold not reached (share)", .31, NOT_REACHED["middle"] / 100),
            ("3.6 one year left out, largest reduction", .10, loo.reduction.max()),
            ("3.6 rank correlation, weakest", -.32, loo.rank_r.max()), ("3.6 rank correlation, strongest", -.64, loo.rank_r.min())]
    check(res)
    print(f"\nTables are in {OUT}")


if __name__ == "__main__":
    main()
