# Salinity, temperature and satellite chlorophyll-a in the Bangladesh EEZ

Analysis code and results for the manuscript "Monsoon salinity and winter temperature signals in satellite chlorophyll-a across the Exclusive Economic Zone of Bangladesh, 1998–2020".

**Version 2.0.0 is a new analysis.** It uses another main chlorophyll-a product, another period and other methods than version 1.2.0, which belongs to an earlier manuscript. The two versions should not be mixed.

| File | Purpose |
| --- | --- |
| `download_bob_data.py` | downloads the input data from the Copernicus Marine Service (free account) |
| `bob_analysis.py` | computes all results and compares them with the numbers in the manuscript |
| `bob_figures.py` | draws Figures 2 and 3 |
| `bob_map.py` | draws Figure 1, the map of the study area |
| `bob_insitu_check.py` | compares the data with published measurements from January–February 2016 (Section 3.7) |
| `download_satellite_salinity.py` | downloads satellite salinity (SMOS and SMAP) from the Copernicus Marine Service |
| `bob_satellite_salinity.py` | compares GLORYS12V1 with satellite salinity and repeats the main correlations (Section 3.8) |
| `map/` | coastline, rivers and land borders for the map (Natural Earth 1:10m, public domain) |
| `prepare_eez.py`, `eez/` | prepares the Bangladesh EEZ boundary (Flanders Marine Institute 2023, version 12), which is not included; see `eez/README.md` |
| `output/` | results as CSV files |
| `figures/` | Figures 1–3 |

## How to run

```
pip install -r requirements.txt
python prepare_eez.py --world eez_v12.shp
python download_bob_data.py
python bob_analysis.py --data bob_eez_data
python bob_figures.py
python bob_insitu_check.py --data bob_eez_data --insitu 1-s2.0-S2352340921002316-mmc2.zip
python bob_map.py --data bob_eez_data
python download_satellite_salinity.py
python bob_satellite_salinity.py --data bob_eez_data
```

`bob_insitu_check.py` needs the supplementary zip file of the in situ data article (https://doi.org/10.1016/j.dib.2021.106947).

`download_bob_data.py` saves the data in `bob_eez_data` beside itself. If the data are elsewhere, give that folder after `--data`. Without `--data`, the program looks for `bob_eez_data` one folder above this one.

## Input

| Variable | Copernicus Marine dataset | Version used |
| --- | --- | --- |
| Chlorophyll-a, OC-CCI v6 (main) | `c3s_obs-oc_glo_bgc-plankton_my_l4-multi-4km_P1M` | 202207 |
| Chlorophyll-a, GlobColour (comparison) | `cmems_obs-oc_glo_bgc-plankton_my_l4-multi-4km_P1M` | 202611 |
| Satellite salinity, SMOS/SMAP L4 OI | `cmems_obs-mob_glo_phy-sal_my_multi-oi_P7D-c` | 202607 |
| Temperature and salinity, GLORYS12V1 | `cmems_mod_glo_phy_my_0.083deg_P1M-m` | 202311 |

Downloaded on 22 December 2026. A later version of a dataset can change the results slightly.

## Output

| File | Used in |
| --- | --- |
| `output/table2_main.csv` | Table 2, Sections 3.2–3.3 |
| `output/sensitivity.csv` | Section 3.6 |
| `output/fig1_latitude_profile.csv` | Fig. 2, Sections 3.1–3.3 |
| `output/fig2_winter_structure.csv` | Fig. 3a, b, Section 3.4 |
| `output/fig2_carry_over.csv` | Fig. 3c, Section 3.5 |
| `output/winter_blocks.csv` | Section 3.6, whole winters resampled |
| `output/leave_one_out.csv` | Section 3.6, one year left out at a time |
| `output/insitu_ctd.csv`, `output/insitu_chlorophyll.csv` | Section 3.7 (not included; written by `bob_insitu_check.py`) |
| `output/satellite_salinity_agreement.csv`, `output/satellite_salinity_partials.csv` | Section 3.8 |
| `output/zone_series.csv` | monthly zone means of all variables |

The file names `fig1_*` and `fig2_*` are older than the final numbering of the figures; the table gives the figure in the manuscript.

Random resampling uses fixed seeds, so repeated runs give the same numbers.

## Use of AI

The analysis code was written with the help of Claude (Anthropic). The authors ran the code, checked the results and are responsible for them.

## Data sources and license

The code is under the MIT License. The results were generated using E.U. Copernicus Marine Service Information (https://doi.org/10.48670/moi-00021, https://doi.org/10.48670/moi-00281, https://doi.org/10.48670/moi-00283, https://doi.org/10.48670/mds-00369). The coastline, rivers and land borders are from Natural Earth (public domain).
