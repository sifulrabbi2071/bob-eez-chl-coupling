"""
Satellite sea surface salinity for the check of GLORYS12V1 (one file)
=====================================================================
Data:    SSS SMOS/SMAP L4 OI (LOPS), weekly, from June 2010
         Copernicus Marine product MULTIOBS_GLO_PHY_SSS_L4_MY_015_015
         https://doi.org/10.48670/mds-00369

Run:     python download_satellite_salinity.py
Output:  bob_eez_data/SMOS_SMAP_SSS_BoB_2010_2025.nc (beside this file, or one folder above
         if the data folder is there)

Needs the same free Copernicus Marine account as download_bob_data.py. If you are not
logged in, the program asks for the username and password in this window only.
"""
import sys
from pathlib import Path

import copernicusmarine as cm

HERE = Path(__file__).resolve().parent
BESIDE = HERE / "bob_eez_data"                          # where download_bob_data.py saves its files
OUT = BESIDE if BESIDE.exists() else HERE.parent / "bob_eez_data"
NAME = "SMOS_SMAP_SSS_BoB_2010_2025.nc"


def main():
    target = OUT / NAME
    if target.exists():
        print(f"{NAME} is already there: {target}")
        return
    OUT.mkdir(exist_ok=True)
    if not cm.login(check_credentials_valid=True):
        print("Please log in to Copernicus Marine:")
        if not cm.login():
            sys.exit("Login failed. Check your username and password, then run again.")
    cm.subset(dataset_id="cmems_obs-mob_glo_phy-sal_my_multi-oi_P7D-c",
              dataset_version="202607",
              variables=["sss", "sss_isas"],              # satellite analysis and its in situ reference
              minimum_longitude=87.5, maximum_longitude=93.0,
              minimum_latitude=15.0, maximum_latitude=23.0,
              start_datetime="2010-06-01", end_datetime="2025-12-31",
              output_directory=str(OUT), output_filename="part_" + NAME, overwrite=True)
    (OUT / ("part_" + NAME)).rename(target)              # only a complete file gets the final name
    print(f"\nOK  {NAME}  {target.stat().st_size / 1e6:.1f} MB\nFolder: {OUT}")


if __name__ == "__main__":
    main()
