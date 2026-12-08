# Validation against the Madison, WI WSC network

Record of how the InVEST Urban Cooling Model (UCM) and its water-body
extension are compared with air temperatures from the Water Sustainability
and Climate (WSC) network in Madison, Wisconsin, and the adaptations made for
this dataset.

**Status (2026-12-07):** the scripts are written. The validation output folder
(`Workspace/ucm_madisonwi/invest/validation`) is empty, so there are no
results yet.

| File | Role |
| --- | --- |
| [scripts/madisonwi.py](../scripts/madisonwi.py) | Builds the Madison UCM inputs and runs the model |
| [scripts/validate_madisonwi.py](../scripts/validate_madisonwi.py) | Scores the model against the WSC observations |
| [configs/madisonwi.yml](../configs/madisonwi.yml) | Workspaces, model and post-processing settings, validation settings |

```text
python scripts/validate_madisonwi.py               # run the model, then score
python scripts/validate_madisonwi.py --skip-run    # re-score existing model outputs
```

The model run needs the `NCI_COOKBOOK_*` environment variables, as for
FAIRUrbTemp.

## The dataset

The WSC network (Schatz, Ziter, Kucharik & Berg; EDI `knb-lter-ntl.324`,
doi:10.6073/pasta/c081cf30530984ef2a96c3202655ab9f): 151 HOBO temperature and
relative-humidity loggers on poles 3.5 m above the ground in and around
Madison, logging every 15 minutes from 2012 to 2025. There is one CSV per
year (`WSC_TempC<year>*.csv`) and a station location table
(`WSC_Station_locations.csv`). Times are Central Standard Time.

## Method

The same spatial comparison as for FAIRUrbTemp
([validation_fairurbtemp.md](validation_fairurbtemp.md)): the UCM gives one
temperature map, so the test is whether it ranks places correctly.

1. **Model run.** The AOI is the bounding box of the stations plus 3 km, in
   UTM zone 16N (EPSG:32616). Land cover is ESA WorldCover 2021 (10 m).
   `t_ref`, `uhi_max` and ET0 come from `nci_data_library`; ET0 gaps (e.g.
   over the lakes) are filled with the nearest value. The water-body
   post-processing uses the README defaults.
2. **Observations.** Summers (June–August) of 2019–2023, at 15-minute time
   steps. Values outside −50 to 60 °C are dropped.
3. **Observed anomaly.** For each time step in a period, each station's
   temperature minus the median of all stations at that time step, averaged
   over the time steps. Periods (CST) are day (12:00–17:00), night
   (00:00–05:00) and all hours. Stations reporting in less than 50% of the
   period's time steps are dropped.
4. **Modelled anomaly.** The model raster at each station's pixel, minus the
   mean over the stations being scored.
5. **Scores** for the stock UCM and the extension, each with and without air
   mixing: Pearson r, Spearman rho, RMSE, MAE, the slope of observed on
   modelled anomaly, and the RMSE after a linear fit. Stations within 500 m
   of water are also scored on their own, and so are those beyond 500 m.

### Outputs

In `<target_folder>/validation/`: `station_values.csv`, `metrics.csv`,
`station_type_means.csv` (mean centred anomaly per station type),
`scatter_<period>.png` and `residual_vs_water_<period>.png`.

## Adaptations for this dataset

| Issue | Adaptation |
| --- | --- |
| The 2024 and 2025 files have exactly 1,048,576 rows, the Excel sheet limit, so they are cut off part-way (about 30 of 151 stations missing) | Only 2019–2023 are used. The reader logs a warning for any file at the limit |
| Yearly file names vary (`WSC_TempC2012.csv`, `WSC_TempC2017_UPDATED.csv`, `WSC_Temp2024_v2.csv`, `WSC_Temp_2025.csv`) | The year is read from the file name with a regular expression |
| Station IDs end in a type code that the dataset does not define | Kept as `station_type`. From the locations they appear to be R rural (37), U urban (93), P park (7), W wetland (5), and L/LU/LR lakeshore (9). These codes are inferred, not documented |
| Station IDs have stray spaces | Stripped before matching |
| Stations report on different days, and the network changes over time | Anomalies are taken from the network median at each time step, so gaps don't bias the station mean |
| Times are CST, all year (no daylight saving) | Periods are in CST |
| The biophysical table may not have a `water_area` column | If it is missing, a copy is written with `water_area = 1` for WorldCover class 80 (permanent water) |
| Madison sits between Lakes Mendota and Monona, so many stations are near large water bodies | The near-water (≤ 500 m) and far-from-water subsets are scored separately, and residuals are plotted against distance to water |

## Points to check

- **Biophysical table path.** `configs/madisonwi.yml` points to
  `Data/ucm_esa_worldcover.csv`, which no longer exists; the `Data` folder now
  has `ucm_esa_worldcover_EU.csv`. The workspace has a copy with
  `water_area` (`Workspace/ucm_madisonwi/data/ucm_esa_worldcover_water_area.csv`)
  from an earlier run. The two tables differ (e.g. urban kc 0.1 vs 0.3, tree
  kc 1.0 vs 1.37, wetland `water_area` 0 vs 1). Decide which table Madison
  should use, and whether the European kc values suit Wisconsin.
- **Land cover year.** ESA WorldCover 2021 sits in the middle of the
  2019–2023 observations. For a closer match per year, the Esri annual 10 m
  maps (2017 on) are an option. The USGS National Land Cover Database (NLCD,
  30 m) also has tree canopy and impervious fraction layers that could set
  `shade` and `building_intensity`.

## References

- Schatz, J., Ziter, C., Kucharik, C., & Berg, J. WSC – Temperature and
  relative humidity data from 150 locations in and around Madison, Wisconsin
  from 2012–2025. Environmental Data Initiative, knb-lter-ntl.324.
  doi:10.6073/pasta/c081cf30530984ef2a96c3202655ab9f
