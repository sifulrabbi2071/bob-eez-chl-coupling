"""
Comparison with published in situ measurements, January-February 2016
=====================================================================
In situ data: Mili et al. (2021) Data in Brief 35:106947 (CC BY 4.0),
              https://doi.org/10.1016/j.dib.2021.106947  (supplementary zip file, mmc2)

Run:     python bob_insitu_check.py --insitu <the zip file> --data <folder with the .nc files>
Output:  output/insitu_ctd.csv, output/insitu_chlorophyll.csv and a summary on the screen

Each station is compared with the monthly mean of the nearest valid grid cell, so differences
include real changes within the month as well as errors of the products.
"""
import argparse
import io
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy import stats

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"
# CTD stations: date, latitude, longitude (Table 1 of Mili et al. 2021)
STATIONS = {
    1: ("2016-01-20", 20.950017, 91.630750), 2: ("2016-01-27", 20.628950, 91.958400),
    3: ("2016-01-27", 20.614917, 91.957133), 4: ("2016-01-29", 20.857500, 91.868400),
    5: ("2016-01-29", 20.585917, 91.966400), 6: ("2016-01-30", 20.768967, 91.835967),
    7: ("2016-02-02", 20.582983, 91.945500), 8: ("2016-02-03", 20.977667, 91.797000),
    9: ("2016-02-04", 21.054617, 90.963900), 10: ("2016-02-05", 21.308500, 89.665333),
    11: ("2016-02-05", 21.279933, 89.789183), 12: ("2016-02-06", 21.131333, 90.399500),
    13: ("2016-02-07", 21.144283, 90.267517), 14: ("2016-02-08", 21.088250, 90.589333),
    15: ("2016-02-11", 20.941117, 91.722650)}


def open_insitu(path):
    """All csv files of the archive (and of the archive inside it) as {file name: table}."""
    tables = {}
    with zipfile.ZipFile(path) as z:
        for name in z.namelist():
            if name.endswith(".zip"):
                tables.update(open_insitu(io.BytesIO(z.read(name))))
            elif name.endswith(".csv"):
                tables[name.split("/")[-1]] = pd.read_csv(io.BytesIO(z.read(name)), encoding="latin1")
    return tables


def nearest(field, lat, lon, limit=8):
    """Value of the nearest valid cell within `limit` km."""
    la, lo = np.meshgrid(field.latitude, field.longitude, indexing="ij")
    km = 111.2 * np.hypot(la - lat, (lo - lon) * np.cos(np.deg2rad(lat)))
    km = np.where(np.isfinite(field.values), km, np.inf)
    k = np.unravel_index(km.argmin(), km.shape)
    return float(field.values[k]) if km[k] <= limit else np.nan


def compare(measured, product, name):
    ok = measured.notna() & product.notna()
    a, b = measured[ok], product[ok]
    print(f"  {name:34s} n = {ok.sum():2d}   r = {stats.pearsonr(a, b)[0]:+.2f}   rank r = {stats.spearmanr(a, b)[0]:+.2f}"
          f"   mean difference (product - measured) = {(b - a).mean():+.2f}   range {(b - a).min():+.2f} to {(b - a).max():+.2f}")


def main():
    ap = argparse.ArgumentParser(description="Comparison with in situ data of 2016")
    ap.add_argument("--insitu", type=Path, required=True)
    ap.add_argument("--data", type=Path, default=HERE.parent / "bob_eez_data")
    a = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    tables = open_insitu(a.insitu)

    # ---- temperature and salinity profiles
    glorys = xr.open_dataset(a.data / "GLORYS_TS_0_200m_BoB_1998_2025.nc")
    rows = []
    for i, (date, lat, lon) in STATIONS.items():
        d = tables[f"Station {i}.csv"].iloc[:, [0, 5, 6]]
        d.columns = ["T", "z", "S"]
        top, deep = d[d.z <= 10], d[(d.z >= 20) & (d.z <= 30)]
        g = glorys.sel(time=date[:7]).squeeze()
        g_top = g.sel(depth=slice(0, 10)).mean("depth")
        g_deep = g.sel(depth=slice(20, 30)).mean("depth", skipna=False)
        rows.append({"station": i, "date": date, "lat": lat, "lon": lon,
                     "T_ctd": top["T"].median(), "T_glorys": nearest(g_top.thetao, lat, lon),
                     "S_ctd": top["S"].median(), "S_glorys": nearest(g_top.so, lat, lon),
                     "inversion_ctd": deep["T"].median() - top["T"].median() if len(deep) > 1 else np.nan,
                     "inversion_glorys": nearest(g_deep.thetao - g_top.thetao, lat, lon)})
    ctd = pd.DataFrame(rows)
    ctd.round(3).to_csv(OUT / "insitu_ctd.csv", index=False)
    print("\nTEMPERATURE AND SALINITY, median of the upper 10 m")
    compare(ctd.T_ctd, ctd.T_glorys, "temperature, GLORYS12V1")
    compare(ctd.S_ctd, ctd.S_glorys, "salinity, GLORYS12V1")
    x = ctd[~ctd.station.isin([4, 5, 8])]
    compare(x.S_ctd, x.S_glorys, "salinity, without stations 4, 5, 8")
    x = ctd[ctd.station != 13]
    compare(x.S_ctd, x.S_glorys, "salinity, without station 13")
    print("\nTEMPERATURE AT 20-30 m MINUS UPPER 10 m (positive = warmer below)")
    for c in ("inversion_ctd", "inversion_glorys"):
        v = ctd[c].dropna()
        print(f"  {c:18s} warmer below at {(v > 0).sum()} of {len(v)} stations, median {v.median():+.2f} C, range {v.min():+.2f} to {v.max():+.2f}")

    # ---- chlorophyll-a
    c = tables["Chlorophyll.csv"]
    c.columns = ["sample", "date", "depth", "lat", "lon", "measured"]
    c["month"] = pd.to_datetime(c.date.str.strip(), dayfirst=True, format="mixed").dt.strftime("%Y-%m")
    s = c[c.depth <= 5].copy()
    for name, file in (("OCCCI", "OCCCI_CHL_BoB_1998_2025.nc"), ("GlobColour", "GlobColour_CHL_BoB_1998_2025.nc")):
        chl = xr.open_dataset(a.data / file).CHL
        month = {m: chl.sel(time=m).squeeze() for m in s.month.unique()}
        s[name] = [nearest(month[m], y, x) for m, y, x in zip(s.month, s.lat, s.lon)]
    s.round(3).to_csv(OUT / "insitu_chlorophyll.csv", index=False)
    print(f"\nCHLOROPHYLL-A, {len(s)} samples from 5 m or shallower, mg m-3")
    print(f"  measured     median {s.measured.median():.2f}, middle half {s.measured.quantile(.25):.2f}-{s.measured.quantile(.75):.2f}, zero in {(s.measured == 0).sum()} samples")
    for name in ("OCCCI", "GlobColour"):
        rho = stats.spearmanr(s.measured, s[name], nan_policy="omit")
        print(f"  {name:12s} median {s[name].median():.2f}, middle half {s[name].quantile(.25):.2f}-{s[name].quantile(.75):.2f}, rank r with measured {rho[0]:+.2f} (p = {rho[1]:.2f})")
    print(f"\nTables are in {OUT}")


if __name__ == "__main__":
    main()
