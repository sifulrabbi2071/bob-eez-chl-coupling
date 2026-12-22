"""
Check of GLORYS12V1 salinity against satellite salinity (SMOS and SMAP), from June 2010
=======================================================================================
Questions
  1  Do the two salinities rise and fall together from year to year?
  2  Do the chlorophyll-a results stay the same when satellite salinity replaces GLORYS12V1?

Run:     python bob_satellite_salinity.py --data <folder with the .nc files>
         (after download_satellite_salinity.py and bob_analysis.py)
Input:   SMOS_SMAP_SSS_BoB_2010_2025.nc, GLORYS_SSS_BoB_1998_2025.nc, output/zone_series.csv
Output:  output/satellite_salinity_agreement.csv, output/satellite_salinity_partials.csv

Both salinities are averaged over the same satellite grid cells. Anomalies are prepared as in the
main analysis (seasonal cycle and trend removed for each calendar month within the period used).
"""
import argparse
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import xarray as xr

from bob_analysis import SEASONS, SEASON_OF, ZONES, anomaly, eez_mask, p_boot, partial, seasonal_partials

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"
PERIODS = {"2010-2020": 2020, "2010-2025": 2025}
KEY = [("offshore", "SW monsoon", "SSS"), ("middle", "SW monsoon", "SSS"), ("middle", "post-monsoon", "SSS"),
       ("offshore", "winter", "SST"), ("middle", "winter", "SST")]


def monthly_satellite(path):
    """Monthly means of the weekly fields; a month needs at least three weeks."""
    ds = xr.open_dataset(path)[["sss", "sss_isas"]].load()
    month = pd.to_datetime(ds.time.values).to_period("M")
    ds = ds.assign_coords(month=("time", month.year * 100 + month.month))
    g = ds.groupby("month")
    return g.mean().where(g.count() >= 3)


def glorys_on_satellite_grid(path, lat, lon, months):
    """Mean of the GLORYS12V1 cells whose centres fall in each satellite cell."""
    ds = xr.open_dataset(path)
    v = ds.so.squeeze(drop=True)
    t = pd.to_datetime(ds.time.values)
    v = v.assign_coords(time=t.year * 100 + t.month).sel(time=months).values
    dy, dx = np.diff(lat).mean() / 2, np.diff(lon).mean() / 2
    out = np.full((len(months), len(lat), len(lon)), np.nan)
    for i, y in enumerate(lat):
        for j, x in enumerate(lon):
            rows, cols = np.abs(ds.latitude.values - y) <= dy, np.abs(ds.longitude.values - x) <= dx
            block = v[:, rows][:, :, cols].reshape(len(months), -1)
            if block.size and np.isfinite(block[0]).any():
                out[:, i, j] = np.nanmean(block, 1)
    return out


def zone_mean(v, cells, lat):
    w = cells * np.cos(np.deg2rad(lat))[:, None]
    ok = np.isfinite(v)
    return (np.where(ok, v, 0) * w).sum((1, 2)) / (ok * w).sum((1, 2))


def agreement(d, z, last, other, n_boot=5000, seed=7):
    """Correlation of the anomalies, all months and by season, resampling whole years."""
    e = d[(d.year <= last) & d[f"{other}_{z}"].notna()]
    q = pd.DataFrame({"y": e.year, "s": e.season, "a": anomaly(e, f"glorys_{z}"), "b": anomaly(e, f"{other}_{z}")}).dropna()
    years, rows = q.y.unique(), []
    for s in ["all months"] + SEASONS:
        h = q if s == "all months" else q[q.s == s]
        part = {y: g[["a", "b"]].values for y, g in h.groupby("y")}
        rng, none = np.random.default_rng(seed), np.empty((0, 2))
        r = lambda ys: np.corrcoef(np.vstack([part.get(y, none) for y in ys]).T)[0, 1]
        boot = np.array([r(rng.choice(years, len(years))) for _ in range(n_boot)])
        rows.append({"zone": z, "compared_with": other, "season": s, "n": len(h), "r": r(years),
                     "lo": np.quantile(boot, .025), "hi": np.quantile(boot, .975), "p": p_boot(boot),
                     "sd_glorys": h.a.std(), "sd_other": h.b.std()})
    return rows


def main():
    ap = argparse.ArgumentParser(description="GLORYS12V1 salinity against satellite salinity")
    ap.add_argument("--data", type=Path, default=HERE.parent / "bob_eez_data")
    a = ap.parse_args()
    if not (OUT / "zone_series.csv").exists():
        raise SystemExit("Run bob_analysis.py first.")
    base = pd.read_csv(OUT / "zone_series.csv")

    sat = monthly_satellite(a.data / "SMOS_SMAP_SSS_BoB_2010_2025.nc")
    lat, lon, months = sat.latitude.values, sat.longitude.values, sat.month.values
    glorys = glorys_on_satellite_grid(a.data / "GLORYS_SSS_BoB_1998_2025.nc", lat, lon, months)
    polygon = gpd.read_file(HERE / "eez" / "EEZ.shp").to_crs("EPSG:4326").union_all()
    inside = eez_mask(lon, lat, polygon)

    s = pd.DataFrame({"year": months // 100, "month": months % 100})
    s["season"] = s.month.map(SEASON_OF)
    print("CELLS WITH BOTH SALINITIES")
    for z in ("middle", "offshore"):
        south, north = ZONES[z]
        zone = inside & ((lat >= south) & (lat < north))[:, None]
        both = zone & np.isfinite(sat.sss.values).any(0) & np.isfinite(glorys).any(0)
        print(f"  {z:9s} {both.sum()} of {zone.sum()} satellite cells")
        s[f"glorys_{z}"] = zone_mean(glorys, both, lat)
        s[f"satellite_{z}"] = zone_mean(sat.sss.values, both, lat)
        s[f"insitu_{z}"] = zone_mean(sat.sss_isas.values, both, lat)      # in situ analysis used by the product

    print("\nMEAN SALINITY, June 2010 to December 2020")
    m = s[s.year <= 2020]
    for z in ("middle", "offshore"):
        for season in SEASONS:
            q = m[m.season == season]
            print(f"  {z:9s}{season:13s} GLORYS12V1 {q[f'glorys_{z}'].mean():5.1f}   satellite {q[f'satellite_{z}'].mean():5.1f}")

    rows = []
    for name, last in PERIODS.items():
        for z in ("middle", "offshore"):
            for other in ("satellite", "insitu"):
                rows += [dict(r, period=name) for r in agreement(s, z, last, other)]
    agree = pd.DataFrame(rows)
    agree.round(4).to_csv(OUT / "satellite_salinity_agreement.csv", index=False)
    print("\n1. AGREEMENT OF THE ANOMALIES (GLORYS12V1 and satellite)")
    for r in agree[(agree.compared_with == "satellite")].itertuples():
        print(f"  {r.period}  {r.zone:9s}{r.season:13s} n = {r.n:3d}   r = {r.r:+.2f} [{r.lo:+.2f}, {r.hi:+.2f}]   SD {r.sd_glorys:.2f} and {r.sd_other:.2f}")

    print("\n   Part that is independent of the in situ data used by the satellite product, 2010-2020")
    m = s[s.year <= 2020]
    for z in ("middle", "offshore"):
        q = pd.DataFrame({k: anomaly(m, f"{k}_{z}") for k in ("glorys", "satellite", "insitu")}).dropna()
        print(f"  {z:9s} GLORYS12V1 with in situ analysis r = {q.glorys.corr(q.insitu):+.2f};  GLORYS12V1 with satellite, in situ held constant r = {partial(q, 'glorys', 'satellite', ['insitu']):+.2f}")

    # the main analysis again, on the same months, with each salinity in turn
    d = base.merge(s.drop(columns="season"), on=["year", "month"], how="left")
    for k in ("SST", "OCCCI", "GlobColour"):             # keep only months that have satellite salinity
        for z in ZONES:
            d.loc[d.satellite_offshore.isna(), f"{k}_{z}"] = np.nan
    parts = []
    for name, last in PERIODS.items():
        for source in ("glorys", "satellite"):
            for chl in ("OCCCI", "GlobColour"):
                e = d[d.year >= 2010].copy()
                for z in ("middle", "offshore"):
                    e[f"SSS_{z}"] = e[f"{source}_{z}"]
                r = seasonal_partials(e, chl, 2010, last)
                parts.append(r[r.zone != "coast"].assign(period=name, salinity=source, chl=chl))
    part = pd.concat(parts)
    part.round(4).to_csv(OUT / "satellite_salinity_partials.csv", index=False)
    print("\n2. THE FIVE MAIN ASSOCIATIONS WITH EACH SALINITY (partial r [95% interval], p)")
    t = part.set_index(["period", "salinity", "chl", "zone", "season"])
    for z, season, x in KEY:
        print(f"  {z}, {season}, Chl-a and {'salinity' if x == 'SSS' else 'temperature'}")
        for name in PERIODS:
            for chl in ("OCCCI", "GlobColour"):
                text = []
                for source in ("glorys", "satellite"):
                    r = t.loc[(name, source, chl, z, season)]
                    text.append(f"{source} {r['r_'+x]:+.2f} [{r[x+'_lo']:+.2f}, {r[x+'_hi']:+.2f}] p = {r['p_'+x]:.3f}")
                print(f"     {name}  {chl:11s}" + "    ".join(text))
    print("\n  winter, offshore, Chl-a and salinity with temperature held constant, 2010-2020 OC-CCI")
    for source in ("glorys", "satellite"):
        r = t.loc[("2010-2020", source, "OCCCI", "offshore", "winter")]
        print(f"     {source} {r.r_SSS:+.2f} [{r.SSS_lo:+.2f}, {r.SSS_hi:+.2f}] p = {r.p_SSS:.3f}")
    print(f"\nTables are in {OUT}")


if __name__ == "__main__":
    main()
