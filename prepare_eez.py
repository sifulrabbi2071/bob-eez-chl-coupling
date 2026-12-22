"""
Save the EEZ of Bangladesh as eez/EEZ.shp, the file that the other programs read.

1. Download "World EEZ v12" (shapefile) from https://www.marineregions.org/downloads.php and unzip it.
2. Run:   python prepare_eez.py --world <path of eez_v12.shp>
"""
import argparse
from pathlib import Path

import geopandas as gpd

BANGLADESH = 8481                       # MRGID of the Bangladeshi EEZ in Marine Regions
TARGET = Path(__file__).resolve().parent / "eez" / "EEZ.shp"


def main():
    ap = argparse.ArgumentParser(description="Select the EEZ of Bangladesh")
    ap.add_argument("--world", type=Path, required=True, help="World EEZ v12 shapefile")
    a = ap.parse_args()
    world = gpd.read_file(a.world)
    column = next((c for c in world.columns if c.upper() == "MRGID"), None)
    if column is None:
        raise SystemExit("This file has no MRGID column. Is it the World EEZ v12 shapefile?")
    eez = world[world[column].astype(float) == BANGLADESH]
    if len(eez) != 1:
        raise SystemExit(f"Expected one polygon for Bangladesh, found {len(eez)}.")
    TARGET.parent.mkdir(exist_ok=True)
    eez.to_file(TARGET)
    print(f"Saved {TARGET}")


if __name__ == "__main__":
    main()
