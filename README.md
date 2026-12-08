# frost-watch-za

**How often does a Free State winter night freeze?** This project re-runs my MSc dissertation (GIS & Remote Sensing, Wits, 2020), *Detection of Winter Frost in Cropland Areas using MODIS-derived LST for the Free State Province*. It uses the original data, with open tools instead of ArcMap and SAS, and corrects the method. It asks three questions:
- Can night-time land surface temperature (LST) from MODIS pick out frost nights?
- Where in the Free State, and in which winters, does frost happen most?
- Can satellite greenness (NDVI) show frost damage?

**Explore it:** [seabilwe.github.io/map-frost-watch-za.html](https://seabilwe.github.io/map-frost-watch-za.html), a scrolling story map.

![Share of clear winter nights below 0 °C, 2009–2018](docs/fig1_frost_nights_jja.png)

## Findings

| | |
|---|---|
| Clear winter nights with night LST below 0 °C (province, Jun–Aug 2009–2018) | 43% (July 52%, June 46%, August 32%) |
| Most and least frost-prone winters | 2011 (52%) and 2016 (33%) |
| Frostiest station / least frosty | Frankfort, 69 air-frost nights per winter / Warden, 18 |
| LST vs screen minimum temperature | r = 0.71, RMSE 2.9 °C, 5,936 station-nights |
| Frost-night detection, LST only, tested on stations left out | AUC 0.80 (Tmin < 2 °C), 0.78 (Tmin < 0 °C) |
| Odds of a frost night per 1 °C colder night LST | × 1.5 (OR per 1 °C warmer = 0.66) |

- **The 2020 headline mostly stands.** LST alone separates frost nights from others with an AUC of about 0.8.
- **The 2020 "best model" leaked the answer.** Its frost and growing degree days are calculated from Tmin, the variable that defines a frost night, so it scores a perfect 1.00.
- **NDVI can't show frost damage.** NDVI fell from June to August at every station in every winter, by the same amount in mild and harsh winters (Spearman ρ = 0.10, p = 0.36).
- **The satellite date is a day behind.** MODIS dates files in UTC, so the ~01:10 overpass belongs with the next morning's SAWS minimum. Correcting this raised r from 0.62 to 0.71.

## What changed from 2020

| | 2020 dissertation | This re-run |
|---|---|---|
| Unit | 10-year average for each calendar day | Each real night: 9 stations × 920 nights |
| LST | Monthly composites, no quality filter | Daily, `QC_Night` filtered |
| Degree days | FDD = Tmin − 2 (counted warm days); HDD sign reversed; GDD not floored | FDD = max(0, 2 − Tmin); HDD = max(0, 19 − Tavg); GDD = max(0, Tavg − base), base 10 °C and 0 °C |
| Predictors | LST + FDD + GDD (leakage) | LST alone; LST + elevation + month |
| Testing | 70/30 split within the same stations; AUC reported as "accuracy" | Leave-one-station-out and leave-one-year-out |
| Odds ratios | Did not equal e^β | e^β with 90% and 95% CIs |
| Station name | "Verde" | **Vrede** |

The 2020 working spreadsheets also had typing errors, which re-reading the raw SAWS extracts avoids. Two examples: Welkom's maximum on 1 June 2009 was entered as 31.5 °C instead of 18.2 °C, and a mean Tmin of −1.54 °C was entered as +1.54 °C.

## How it works

```
scripts/parse_saws.py          SAWS extracts -> data/stations_daily.csv (daily Tmin/Tmax, 9 stations)
scripts/01_extract_modis.py    MODIS HDF -> QC-filtered daily night LST and NDVI at stations; frost-night rasters (QGIS console)
scripts/02_degree_days.py      corrected FDD / GDD / HDD and frost-night counts
scripts/03_frost_models.py     logistic models, odds ratios, leave-one-station-out and leave-one-year-out tests
scripts/04_build_qgis_project.py  frost_watch_za.qgz, with a Temporal Controller layer per winter (QGIS console)
scripts/05_figures.py          figures in docs/ and outputs/vector/saws_stations_frost_stats.gpkg
scripts/06_ndvi_check.py       does the NDVI decline follow frost?
scripts/07_web_export.py       the story map's data in web/
```

`01` and `04` run in the QGIS Python console and use only what ships with QGIS (GDAL, NumPy, PyQGIS). `01` takes about 15 minutes and freezes QGIS while it runs. To keep QGIS usable, run it in a thread: `import threading; threading.Thread(target=run_safe).start()`. The other scripts need `pandas statsmodels scikit-learn scipy rasterio geopandas matplotlib pillow`:

```
python scripts/02_degree_days.py data/stations_daily.csv outputs/results
python scripts/03_frost_models.py outputs/results/station_daily_indices.csv data/station_lst_daily.csv outputs/results
python scripts/05_figures.py outputs/rasters data/boundaries.gpkg outputs/results docs
python scripts/06_ndvi_check.py data/station_ndvi_16day.csv outputs/results/station_month_indices.csv outputs/results
python scripts/07_web_export.py
```

**The web page** (`web/index.html`) uses plain JavaScript with Leaflet. It is a scrolling story: the map changes chapter by chapter, and each chapter has its own interaction:
- a month switch;
- a winter-by-winter player;
- a click-anywhere record for each square kilometre;
- station panels;
- model ROC curves you can switch between;
- a what-if slider for a colder or warmer night;
- a swipe across the satellite seam.

The rasters are packed three to a lossless PNG, so the browser can recolour and query every pixel without a server. To host it inside another folder, set `<meta name="data-base">` to that folder's path.

## Limits

- **Tile seam at 30° S.** On clear, cold nights the southern MODIS tile (h20v12) is missing retrievals that the northern tile (h20v11) has. Pixels just south of 30° S get about 98 fewer usable nights, which makes them look about 7 points less frosty and 0.8 °C warmer. Values agree across the seam whenever both tiles have data. All nine stations are north of it.
- **Overpass time.** Aqua passes at about 01:10 local solar time, hours before the pre-dawn minimum.
- **1 km pixels** blend fields, slopes and hollows. A station can sit warmer or colder than its pixel (from −2.1 °C at Warden to +5.2 °C at Fauresmith).
- **Nine stations** is too few to separate terrain effects from station siting.
- **MODIS v6** was decommissioned in July 2023; v6.1 replaces it.

## Better data for next time

| Need | Dataset |
|---|---|
| Night LST | MYD11A1 / MOD11A1 **v6.1** (Aqua ~01:30 and Terra ~22:30), or MYD21A1N |
| The real pre-dawn minimum | **LSA SAF MLST**, Meteosat SEVIRI LST every 15 minutes |
| After MODIS | **VIIRS** LST (VNP21 / VJ121) |
| Gridded air temperature | **ERA5-Land** hourly 2 m temperature |
| More ground truth | SAWS plus the **ARC agro-climate** station network |
| Frost hollows | **ECOSTRESS** (70 m) and the **Copernicus DEM GLO-30** |
| Where the wheat is | **SANLC 2022** (DFFE) and the **ESA WorldCereal 2021** winter-cereal map |

## Data

- MODIS MYD11A1 and MYD13A2 Collection 6, NASA LP DAAC. The raw HDF files (about 5 GB) stay with the MSc data in `D:\School\Year 5\GEOG 7000\Datasets\Raw_Data`; `scripts/01_extract_modis.py` points there.
- Daily minimum and maximum temperatures, South African Weather Service. **Licensed: `data/stations_daily.csv` and `data/station_lst_daily.csv` must not be published.** The web page and figures carry only aggregates.
- District boundaries, Municipal Demarcation Board.

## Licence

Code under the MIT licence. Maps and figures © Seabilwe P.L. Tilodi: please credit when reusing. Data under its providers' terms.
