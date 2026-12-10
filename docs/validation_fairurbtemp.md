# Validation against FAIRUrbTemp (12 European cities)

Record of how the InVEST Urban Cooling Model (UCM) and its water-body
extension are compared with the FAIRUrbTemp street-level air temperatures, and
the adaptations made for each city.

**Status (2026-12-08):** all 12 cities have been run with both scenarios
(see [Day and night scenarios](#day-and-night-scenarios)): the `day`
scenario with `water_cooling_capacity` 0.95, and the `night` scenario with
building intensity and `water_cooling_capacity` −0.1. The results are in
[results_fairurbtemp.md](results_fairurbtemp.md). An earlier day-only run
at 0.7 is no longer reported there.

| File | Role |
| --- | --- |
| [scripts/fairurbtemp.py](../scripts/fairurbtemp.py) | Reads the FAIRUrbTemp stations and SEF files; builds each city's UCM inputs and runs the model |
| [scripts/validate_fairurbtemp.py](../scripts/validate_fairurbtemp.py) | Scores the model against the observations, per city and pooled |
| [configs/fairurbtemp.yml](../configs/fairurbtemp.yml) | Workspaces, day and night scenarios (UCM args, datasets, post-processing settings), validation settings, per-city time zones |

```text
python scripts/validate_fairurbtemp.py                         # run every city and scenario, then score
python scripts/validate_fairurbtemp.py --cities Bern Zurich    # a subset of cities
python scripts/validate_fairurbtemp.py --scenarios night       # one scenario
python scripts/validate_fairurbtemp.py --skip-run              # re-score existing model outputs
python scripts/fairurbtemp.py --scenarios night                # run the model only
```

The model run needs the `NCI_COOKBOOK_ENDPOINT`, `NCI_COOKBOOK_ACCESS_KEY` and
`NCI_COOKBOOK_SECRET_KEY` environment variables (used by `nci_data_library`).

## The dataset

FAIRUrbTemp (Amini et al. 2025, CC-BY) compiles street-level (2–4 m) air
temperature networks from 12 European cities, converted to the Station
Exchange Format (SEF) and run through a 7-step quality control (QC): gross
errors, out of range, time consistency, temporal persistence, climatic
outliers, spatial consistency and spatio-temporal consistency.

Each city folder has `SEF_output/` with `RAW`, `QC` (native interval, 1 to 30
minutes), `Hourly`, `DailyMax` and `DailyMin`. Station locations are in
`_Final_Metadata/<city>/station_metadata_<city>.tsv`. All times are UTC.

## Day and night scenarios

The UCM gives one map with no time of day, but the observations show that
the drivers differ: by day, shade and evapotranspiration matter and water
cools; at night, built-up mass releases heat and water is warmer than its
surroundings. Each city is therefore run once per scenario, set in the
`scenarios` block of the config, into `<target_folder>/<city>/<scenario>`.
Downloads in `<data_folder>/<city>` are shared.

| | `day` | `night` |
| --- | --- | --- |
| Scored against (`validation_periods`) | day, all hours | night, all hours |
| UCM `cc_method` | `factors`: shade 0.6, albedo 0.2, ET 0.2 | `intensity`: CC = 1 − `building_intensity` |
| UHI magnitude (`data_index_keys`) | YCEO summer daytime 2018 | YCEO summer night-time 2018 |
| Reference temperature | WorldClim August mean (no night-time product) | same |
| `t_ref`, `uhi_max` | min, max of their rasters over the AOI | same |
| `water_cooling_capacity` | 0.7 (cooling) | −0.1 (warming; to be tuned) |

Each scenario has its own `ucm_args` (any InVEST UCM arg), `postprocessing`
args, `data_index_keys`, `t_ref` and `uhi_max` (`min`, `median`, `mean`,
`max` or a number) and, optionally, its own `biophysical_table_path`. The
args of each run, including the `t_ref` and `uhi_max` used, are saved in
`<workspace>/run_args.yml`.

Notes for the night scenario:

- **Negative water capacity.** A negative `water_cooling_capacity` lowers HM
  near water, so water warms its surroundings. HM is no longer floored at 0,
  so built-up pixels (CC = 0) can warm too, above `t_ref + uhi_max`. On
  Ghent's inputs, −0.1 raises `T_air` by up to 0.14 °C near water.
- **Building intensity.** In `ucm_esa_worldcover_EU.csv`, `building_intensity`
  is 1 for built-up and 0 for every other class, so CC is 0 or 1. Water,
  trees, grass and cropland all count as fully cool at night. A night-time
  biophysical table could grade it, e.g. give water a non-zero intensity
  (heat storage) or bare ground and cropland intermediate values.

## Method

The UCM produces one temperature map, not a time series, and its absolute
level is set by `t_ref` and `uhi_max`. The comparison is therefore
**spatial**: does the model rank places within a city correctly? It is the
same method as the Madison validation ([validation_madisonwi.md](validation_madisonwi.md)),
and reuses its functions.

1. **Model run per city.** The AOI is the bounding box of the city's
   stations plus 3 km, in the city's UTM zone (found from the stations).
   Land cover is ESA WorldCover 2021 (10 m), with the European biophysical
   table `ucm_esa_worldcover_EU.csv` (it already has a `water_area` column:
   water and wetland = 1). `t_ref`, `uhi_max` and ET0 come from
   `nci_data_library`, as for Madison; ET0 gaps are filled with the nearest
   value. The UCM and post-processing settings come from the scenario
   (see [Day and night scenarios](#day-and-night-scenarios)).
2. **Observations.** The hourly QC files are read. Hourly time stamps are
   converted from UTC to local clock time with each city's time zone.
   By default the months are June–August and every available year is used.
3. **Observed anomaly.** For each hour in a time-of-day period, each
   station's temperature minus the median of the city's stations reporting at
   that hour, averaged over the hours. Periods are day (12:00–17:00 local),
   night (00:00–05:00) and all hours. Stations reporting in less than 50% of
   the period's hours are dropped.
4. **Modelled anomaly.** The model raster at each station's 10 m pixel,
   minus the mean over the stations being scored.
5. **Scores** for the stock UCM and the extension, each with and without air
   mixing (`T_air`, `T_air_nomix`): Pearson r, Spearman rho, RMSE and MAE of
   the anomalies, the slope of observed on modelled anomaly (1 = the model's
   spatial range is right), and the RMSE left after a linear fit (the best
   that any `t_ref`/`uhi_max` could give). Stations within 500 m of water are
   also scored on their own, and so are those beyond 500 m.
6. **Pooled scores.** Every city's stations together, after centring each
   city's observed and modelled anomalies on that city's own mean. They
   measure ranking within cities, not differences between cities.
7. **Stock UCM vs extension.** The change in Pearson r (extension minus
   stock) per city, pooled, period and station subset, with a 95% confidence
   interval from a paired bootstrap over stations (`bootstrap_samples`,
   default 4,000; `bootstrap_seed`). Also the mean centred anomaly in bands
   of distance to water (`distance_bands_m`, default 0–50, 50–150, 150–300,
   300–500, 500–1000 and > 1000 m).
8. **Actual temperatures.** The modelled `T_air` against each station's
   mean temperature over the period, without removing any mean: bias, MAE,
   RMSE, the RMSE once the bias is removed, r and slope. Per city, pooled
   over every station, and over the city means. Each city's `t_ref`,
   `uhi_max` and the median WorldClim temperature in the AOI are recorded
   with it.

### Outputs

Every table has a `scenario` column.

Per city and scenario, in `<target_folder>/<city>/<scenario>/validation/`:
`station_values.csv`, `metrics.csv`, `absolute_metrics.csv`,
`scatter_<period>.png` (points coloured by the WorldCover class at the
station) and `residual_vs_water_<period>.png`, for the scenario's periods.

All cities, per scenario, in `<target_folder>/validation/<scenario>/`:
`metrics.csv` (every city plus `city = pooled`), `lulc_class_means.csv`
(mean centred anomaly by WorldCover class), `summary_pearson_r.png`,
`delta_r_bootstrap.csv`, `anomaly_by_water_distance.csv` and `.png`,
`absolute_metrics.csv` and `absolute_city_means.png`.

Every scenario together, in `<target_folder>/validation/`:
`station_values.csv`, `metrics.csv`, `delta_r_bootstrap.csv` and
`absolute_metrics.csv`.

## Adaptations for the dataset

These apply to every city:

| Issue | Adaptation |
| --- | --- |
| QC-flagged values keep their value in the files; the flag is only in the `Meta` column (`qc=...`) | Rows with a `qc=` flag are dropped. Values outside −50 to 60 °C are also dropped |
| macOS stores file names in Unicode NFD (`Su` + combining `¨`); the metadata is NFC (`Sü`) | Station IDs from file names and metadata are NFC-normalised before matching. Without this, 6 Basel and 6 Turku stations did not match |
| SEF headers give coordinates to only 2–3 decimals (up to ~600 m off in Novi Sad) | Metadata coordinates are used. The header is the fallback, and a warning is logged if the metadata does not round to the header |
| Hourly files are not always in `Hourly/`, and the `Hourly` in their names is not always capitalised the same way | Any `*_AirTemp_hourly_UTC.tsv` (case-insensitive) under `SEF_output/` is used, except in `RAW/` |
| Metadata file names differ (`Freibourg`, `Novi Sad`) | The metadata file is found with `station_metadata_*.tsv` |
| SEF times are UTC | Converted to local clock time per city (`timezone` in the config), so "day" and "night" mean the same local hours everywhere |

## Adaptations per city

| City | Time zone | Adaptations and notes |
| --- | --- | --- |
| Amsterdam | Europe/Amsterdam | Long record (2014–2023), but only about half the stations report after 2019 |
| Basel | Europe/Zurich | 215 hourly files, 217 metadata entries. 198 stations report in summer, and only 132 reach the 50% coverage threshold over 2020–2022 |
| Berlin | Europe/Berlin | No QC flags in the hourly files |
| Bern | Europe/Zurich | Summer campaigns only (mid-May to mid-September) |
| Biel | Europe/Zurich | One summer (2023). Station `X201` is not in the metadata, so its location comes from the SEF header (3 decimals, about ±50 m) |
| Birmingham | Europe/London | Summer 2022 has only 13 of 23 stations |
| Freiburg | Europe/Berlin | Metadata file is named `Freibourg`. The QC folder holds 1-minute data; only the hourly files are used |
| Ghent | Europe/Brussels | No `Hourly/` folder: the hourly files are in `QC/`. Only 6 stations, so its scores alone are weak |
| Novi Sad | Europe/Belgrade | Metadata file is named `Novi Sad`. SEF headers are rounded to 2 decimals, 270–600 m from the metadata locations, so the metadata is used. About 5% of hourly values are QC-flagged (mostly gross errors) |
| Rennes | Europe/Paris | No `Hourly/` folder: the hourly files are in `QC/` beside the 10-minute files. Only one summer (2018) |
| Turku | Europe/Helsinki | Station names with `ä` needed the Unicode fix |
| Zurich | Europe/Zurich | Largest network (276 stations) |

## Data available per city

From the hourly QC files after removing flagged values. "Summer" is
June–August in local time; the counts are stations with any summer value that
year. "Scored" is the number of stations passing the 50% coverage threshold
for all hours over every summer year, with the default settings.

| City | Stations | First – last value | Months | Summer years (stations reporting) | Scored | Land-cover year matching the data |
| --- | --- | --- | --- | --- | --- | --- |
| Amsterdam | 23 | 2014-05-31 – 2023-03-13 | all | 2014 (22), 2015 (23), 2016 (23), 2017 (22), 2018 (23), 2019 (22), 2020 (11), 2021 (11), 2022 (1) | 23 | 2016–2018 |
| Basel | 215 | 2020-01-01 – 2022-12-31 | all | 2020 (184), 2021 (165), 2022 (166) | 132 | 2021 |
| Berlin | 11 | 2020-01-01 – 2024-01-01 | all | 2020 (11), 2021 (10), 2022 (8), 2023 (8) | 11 | 2021 |
| Bern | 55 | 2019-05-14 – 2022-09-15 | May–Sep | 2019–2022 (55 each) | 55 | 2020–2021 |
| Biel | 40 | 2023-05-14 – 2023-09-15 | May–Sep | 2023 (39) | 39 | 2023 |
| Birmingham | 23 | 2019-10-28 – 2022-08-26 | all | 2020 (23), 2021 (21), 2022 (13) | 20 | 2021 |
| Freiburg | 44 | 2022-04-05 – 2023-12-31 | all | 2022 (39), 2023 (43) | 38 | 2022–2023 |
| Ghent | 6 | 2016-07-01 – 2023-10-12 | all | 2016–2021 (6 each), 2022 (5), 2023 (5) | 6 | 2018–2021 |
| Novi Sad | 26 | 2014-05-30 – 2018-02-08 | all | 2014 (26), 2015 (26), 2016 (24), 2017 (22) | 24 | 2015–2016 |
| Rennes | 23 | 2017-12-31 – 2019-01-01 | all | 2018 (22) | 18 | 2018 |
| Turku | 67 | 2018-12-31 – 2021-12-31 | all | 2019–2021 (67 each) | 67 | 2020 |
| Zurich | 276 | 2019-06-11 – 2021-11-30 | all | 2019 (272), 2020 (273), 2021 (258) | 248 | 2020 |

The model uses ESA WorldCover 2021 for every city. That is close for Basel,
Berlin, Birmingham, Bern, Turku and Zurich. It is 5–7 years after the Novi Sad
data and 3–5 years after most of the Amsterdam data. Within each city, the
`years` and `months` keys in the config can restrict the observations to years
nearer the land cover.

## Land cover alternatives

ESA WorldCover has only two years (2020, 2021) and lumps all of a city's
built-up land into one class, so the UCM gives every built-up pixel the same
shade, albedo, ET and building intensity. Most stations are on streets, where
that is the main limitation. Options, roughly in order of how much they would
add:

| Dataset | Resolution | Years | What it adds for the UCM | Notes |
| --- | --- | --- | --- | --- |
| [Copernicus Urban Atlas](https://land.copernicus.eu/en/products/urban-atlas) + Street Tree Layer | Vector, MMU 0.25 ha (urban); street trees from 500 m² | 2006, 2012, 2018, 2021 | Urban fabric split by sealing density (continuous, 80–100%, 50–80%, ...), green urban areas, roads, water; street trees inside built-up areas | Built for Functional Urban Areas, so it covers all 12 cities (EEA38 + UK, including the Western Balkans). The closest to a "built-up intensity" input. Check that each city's FUA covers its whole station network |
| [CLMS Tree Cover Density](https://land.copernicus.eu/api/en/products/high-resolution-layer-tree-cover-density) | 10 m | Annual from 2018 | Tree canopy fraction for the `shade` term, per pixel, including street trees | Good to combine with WorldCover or Urban Atlas: fill `shade` from the canopy fraction instead of a per-class value |
| [CLMS Imperviousness Density](https://land.copernicus.eu/en/products/high-resolution-layer-imperviousness/imperviousness-density-2018) | 10 m (2018 on); 20 m before | 2006, 2009, 2012, 2015, 2018, 2021 | Sealed-surface fraction; a proxy for building intensity, and for ET | Three-yearly. 2015 (20 m) suits Novi Sad and Amsterdam |
| [CLC+ Backbone](https://land.copernicus.eu/api/en/products/clc-backbone/clc-backbone-2021) | 10 m, 11 classes | 2018, 2021, 2023 | Like WorldCover, with more years and a European calibration | UK excluded in 2021. Still one sealed class |
| [Esri / Impact Observatory LULC](https://registry.opendata.aws/io-lulc/) | 10 m, 9 classes | Annual 2017 – 2024 (2025 announced) | Matches each city's data year | Same single built-up class as WorldCover |
| Dynamic World (Google) | 10 m, class probabilities | Mid-2015 to present, any date range | Composites for exactly the summers observed; the tree and built-up probabilities can be used as fractions | Only option for the 2015–2016 summers; needs Earth Engine |
| Local Climate Zones (European LCZ map, Demuzere et al. 2019) | 100 m | ~2018 | Urban form classes with typical albedo, building height and impervious fraction | Already in the project (`Data/lcz`; see the "LCZ overlay" TODO). Useful for `building_intensity` and albedo, too coarse alone |
| National and city maps | 0.5–5 m vector or raster | Varies | Tree crowns, buildings and surface type at street scale | Swiss Amtliche Vermessung (Basel, Bern, Biel, Zurich), Dutch BGT (Amsterdam), Flemish land cover map (Ghent), French OCS GE (Rennes), German ALKIS (Berlin, Freiburg), UKCEH Land Cover Map or OS MasterMap (Birmingham). Each needs its own lookup table, so results are harder to compare across cities |

**Suggested option:** Urban Atlas 2018 for its classes, with CLMS Tree
Cover Density for `shade`. It covers all 12 cities with one class scheme,
splits built-up land by sealing density (which maps onto `building_intensity`
and ET), and the canopy layer captures the street trees that WorldCover
misses. Urban Atlas 2018 is closer to most of the summers than WorldCover
2021. If matching the year matters more than urban detail, use the Esri
annual maps or Dynamic World composites for each city's summers.

## References

- Amini, S., Huerta, A., Franke, J., Brugnara, Y., Caluwaerts, S., Anet, J.,
  Savić, S., Gubler, M., Steeneveld, G.J., Chapman, L., Meier, F., Dubreuil, V.,
  Christen, A., Zeeman, M., Lalić, B., Schlögl, S., Käyhkö, J., Azadfar, A., &
  Brönnimann, S. (2025). Comprehensive compilation and quality assessment of
  street-level urban air temperature measurements across European networks.
  Dataset: FAIRUrbTemp, CC-BY.
- Demuzere, M., Bechtel, B., Middel, A., & Mills, G. (2019). Mapping Europe
  into local climate zones. *PLOS ONE*, 14(4), e0214474.
