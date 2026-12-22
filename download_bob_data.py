"""
Bangladesh EEZ paper: download every Copernicus Marine file in one go.

How to run (Anaconda Prompt):
    pip install -U copernicusmarine
    cd %USERPROFILE%\\Downloads
    python download_bob_data.py

- Needs a free Copernicus Marine account. If you are not logged in, the
  program asks for your username and password in this window only.
- Files go to Downloads\\bob_eez_data. If the internet drops, run it again:
  finished files are skipped.
"""
import sys
from pathlib import Path

try:
    import copernicusmarine as cm
except ImportError:
    sys.exit("copernicusmarine is not installed. Run:  pip install -U copernicusmarine")

if int(cm.__version__.split(".")[0]) < 2:
    sys.exit(f"copernicusmarine {cm.__version__} is too old. Run:  pip install -U copernicusmarine")

OUT = Path(__file__).resolve().parent / "bob_eez_data"
START, END = "1998-01-01", "2025-12-31"
BOX = dict(minimum_longitude=87.5, maximum_longitude=93.0,
           minimum_latitude=15.0, maximum_latitude=23.0)      # same box as the paper

GLORYS = "cmems_mod_glo_phy_my_0.083deg_P1M-m"
FILES = [
    # file name, dataset id, variables, depth range
    ("GLORYS_SST_BoB_1998_2025.nc", GLORYS, ["thetao"], (0, 1)),
    ("GLORYS_SSS_BoB_1998_2025.nc", GLORYS, ["so"], (0, 1)),
    ("GLORYS_MLD_BoB_1998_2025.nc", GLORYS, ["mlotst"], None),
    ("GLORYS_TS_0_200m_BoB_1998_2025.nc", GLORYS, ["thetao", "so"], (0, 200)),
    ("GlobColour_CHL_BoB_1998_2025.nc",
     "cmems_obs-oc_glo_bgc-plankton_my_l4-multi-4km_P1M", ["CHL"], None),
    ("OCCCI_CHL_BoB_1998_2025.nc",
     "c3s_obs-oc_glo_bgc-plankton_my_l4-multi-4km_P1M", ["CHL"], None),
]


def main():
    OUT.mkdir(exist_ok=True)
    if not cm.login(check_credentials_valid=True):
        print("Please log in to Copernicus Marine:")
        if not cm.login():
            sys.exit("Login failed. Check your username and password, then run again.")

    failed = []
    for name, dataset, variables, depth in FILES:
        target = OUT / name
        if target.exists():
            print(f"[skip] {name} is already there")
            continue
        print(f"\n[get ] {name}")
        args = dict(BOX, dataset_id=dataset, variables=variables,
                    start_datetime=START, end_datetime=END,
                    output_directory=str(OUT), output_filename="part_" + name,
                    overwrite=True)
        if depth:
            args.update(minimum_depth=depth[0], maximum_depth=depth[1])
        try:
            cm.subset(**args)
            (OUT / ("part_" + name)).rename(target)      # only complete files get the final name
        except Exception as err:                          # keep going with the other files
            print(f"[FAIL] {name}: {type(err).__name__}: {err}")
            failed.append(name)

    print("\n" + "=" * 60)
    for name, *_ in FILES:
        f = OUT / name
        print(f"{'OK  ' if f.exists() else 'MISSING'} {name}"
              + (f"  {f.stat().st_size / 1e6:.1f} MB" if f.exists() else ""))
    print(f"\nFolder: {OUT}")
    if failed:
        sys.exit("Some files failed. Run the program again, or copy the [FAIL] lines to the chat.")


if __name__ == "__main__":
    main()
