# Day and night Urban Cooling Model runs with the water-body extension: FAIRUrbTemp results

How well the InVEST Urban Cooling Model (UCM) reproduces summer air
temperature in 12 European cities, with a separate model for day and for
night, each with and without the water-body extension. The method and the
per-city data handling are in
[validation_fairurbtemp.md](validation_fairurbtemp.md).

Run of 2026-12-08, with [configs/fairurbtemp.yml](../configs/fairurbtemp.yml).
Outputs are in `Workspace/ucm_fairurbtemp/invest/validation/<scenario>/` and
`Workspace/ucm_fairurbtemp/invest/<city>/<scenario>/validation/`.

| | Day model | Night model |
| --- | --- | --- |
| Cooling capacity (`cc_method`) | `factors`: shade 0.6, albedo 0.2, evapotranspiration 0.2 | `intensity`: CC = 1 − `building_intensity` (built-up 1, all other classes 0) |
| UHI magnitude (`uhi_max`, AOI maximum) | YCEO summer daytime 2018: 1.9–5.7 °C | YCEO summer night-time 2018: 1.3–3.8 °C |
| `t_ref` | WorldClim August mean, AOI minimum | the same |
| `water_cooling_capacity` | **0.95** (water cools) | **−0.1** (water warms) |
| Scored against | day (12–17 h) and all hours | night (00–05 h) and all hours |

All other settings are shared and at their defaults. The day model ran with
`water_cooling_capacity` 0.95, not the 0.7 of the previous report; its
results match the earlier 0.95 run.

## Summary

- **The night model is a much better night-time model.** Scored against
  observed night-time anomalies, pooled over 682 stations, its correlation
  is 0.74 without the water term and 0.76 with it. The day model scores 0.63
  without its water term and 0.50 with it. Switching to building intensity
  gains +0.11 (95% CI +0.07 to +0.16) on the stock model, and +0.25 (+0.20
  to +0.31) over the day model with water cooling.
- **The gain holds in almost every city.** It is largest where the day
  model failed: Bern (r 0.25 → 0.79), Biel (0.06 → 0.71), Novi Sad (0.24 →
  0.73) and Rennes (0.45 → 0.86), comparing the stock models. Only in
  Amsterdam is the night model weaker than the stock day model at night
  (0.64 → 0.52, not significant).
- **Night-time warming by water helps, and hurts no city.** It raises pooled
  night-time r from 0.74 to 0.76 (Δr +0.013, CI +0.009 to +0.018). The gain
  is significant in Basel, Bern, Biel, Novi Sad, Turku and Zurich, and no
  city gets significantly worse. The day model's water cooling, by
  contrast, lowered night-time r in every water-rich city.
- **The warming is too weak at −0.1.** It adds 0.02 °C at the average
  station and at most 0.29 °C (Amsterdam). Within 50 m of water, observed
  nights are 0.27 °C warmer than the city mean; the night model gives
  +0.09 °C. On the 9 stations whose pixel is water it still has the wrong
  sign: −0.25 °C, against +0.35 °C observed, because the intensity method
  treats water as a fully cool class.
- **The day model is unchanged.** Water cooling at 0.95 raises daytime r
  from 0.18 to 0.25 (Δr +0.06, CI +0.02 to +0.12), with significant gains
  in Turku and Biel. Over all hours it still lowers r, from 0.62 to 0.55.
- **For a daily-mean map, the night model is also the better one.**
  Against the observed all-hours anomaly it scores 0.71 with water warming,
  against 0.62 for the stock day model and 0.55 with water cooling.
- **The night model gets the level of night temperatures right on average,
  but not per city.** Against each station's mean night-time temperature,
  the pooled bias is −0.0 °C (RMSE 1.8 °C), but per city it ranges from
  −4.2 °C (Biel) to +2.4 °C (Berlin, Ghent). Most of the spread comes from
  `t_ref`, as in the day model. See [Actual temperatures](#actual-temperatures).

**Recommendation.** Use the two models for what they score best on: the day
model (with water cooling) for daytime maps, and the night model (with water
warming) for night-time and daily-mean temperature patterns. Before relying
on the night water term, make it stronger and stop the night model from
cooling water pixels; see [Next steps](#next-steps).

## How the comparison works

The UCM produces one temperature map with no time dimension, and its absolute
level is set by `t_ref` and `uhi_max`. The main test is therefore spatial:
within each city, are the stations the model makes warmer actually warmer?

- **Observed anomaly:** each station's hourly temperature minus the city's
  median at that hour, averaged over June–August. Day is 12:00–17:00 local
  time, night 00:00–05:00.
- **Modelled anomaly:** the model's `T_air` at the station's 10 m pixel,
  minus the city mean.
- **Scores:** Pearson r is the main score here. The 95% confidence intervals
  of the change in r come from a paired bootstrap: 4,000 resamples of
  stations, with both models scored on each resample
  (`delta_r_bootstrap.csv`). In the pooled score, each city is centred on
  its own mean, so it measures ranking within cities, not differences
  between them.
- **Day model against night model:** the validation script scores each
  model only on its own periods. The comparisons between the two models were
  computed in the same way from `station_values.csv`, which holds both
  models' values at every station.
- **Actual temperatures** are compared separately, without removing any
  mean (`absolute_metrics.csv`); see
  [Actual temperatures](#actual-temperatures).

The per-scenario numbers are produced by
[scripts/validate_fairurbtemp.py](../scripts/validate_fairurbtemp.py)
(`--skip-run` re-scores without re-running the model).

## Pooled results

`T_air` (with air mixing), each city centred on its own mean. "Stock" is the
UCM without the water-body extension. Bold: the best score in each period.

| Model | Water term | Day r | Night r | All hours r |
| --- | --- | ---: | ---: | ---: |
| Day model | none (stock) | 0.18 | 0.63 | 0.62 |
| Day model | cooling, 0.95 | **0.25** | 0.50 | 0.55 |
| Night model | none (stock) | 0.24 | 0.74 | 0.70 |
| Night model | warming, −0.1 | 0.24 | **0.76** | **0.71** |

Changes in r, with 95% bootstrap confidence intervals. All are significant
except the last row.

| Comparison | Period | Δr (95% CI) |
| --- | --- | --- |
| Day model: water cooling vs stock | day | +0.06 (+0.02, +0.12) |
| Day model: water cooling vs stock | all hours | −0.06 (−0.09, −0.04) |
| Night model: water warming vs stock | night | +0.013 (+0.009, +0.018) |
| Night model: water warming vs stock | all hours | +0.008 (+0.005, +0.011) |
| Stock: night model vs day model | night | +0.11 (+0.07, +0.16) |
| With water: night model vs day model | night | +0.25 (+0.20, +0.31) |
| With water: night model vs day model | all hours | +0.15 (+0.11, +0.20) |
| With water: night model vs day model | day | −0.01 (−0.05, +0.04) |

![Night-time r per city: day model vs night model](figures/fairurbtemp_night_model_comparison.png)

Other scores for the night model at night (pooled):

| Model output | Pearson r | Spearman ρ | RMSE (°C) | Slope | Modelled SD (°C) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Stock `T_air` | 0.74 | 0.75 | 0.59 | 1.18 | 0.55 |
| Extension `T_air` | 0.76 | 0.77 | 0.58 | 1.20 | 0.55 |
| Stock `T_air_nomix` | 0.58 | 0.57 | 0.92 | 0.47 | 1.08 |
| Extension `T_air_nomix` | 0.59 | 0.59 | 0.90 | 0.48 | 1.07 |

The observed standard deviation is 0.87 °C. With air mixing, the night
model's spread is about two thirds of the observed (slope 1.2), so a
somewhat larger night-time `uhi_max` would fit better. Mixing matters: without
it, r drops to 0.58.

## Results by city

`T_air`. **Bold** Δr: the 95% confidence interval excludes zero. Intervals
shown as −0.00 or +0.00 are bold or not according to the unrounded value.

### Night model

| City | Stations | Within 500 m of water | Summers | Night r, day model with water | Night r: stock → water | Δr night (95% CI) | All hours r: stock → water | Δr all hours (95% CI) |
| --- | ---: | ---: | --- | ---: | --- | --- | --- | --- |
| Amsterdam | 23 | 22 | 2014–2022 | 0.22 | 0.52 → 0.56 | +0.04 (−0.00, +0.08) | 0.81 → 0.81 | +0.00 (−0.02, +0.04) |
| Basel | 133 | 71 | 2020–2022 | 0.56 | 0.70 → 0.71 | **+0.01** (+0.00, +0.01) | 0.66 → 0.66 | +0.00 (−0.00, +0.01) |
| Berlin | 11 | 5 | 2020–2023 | 0.91 | 0.93 → 0.93 | −0.00 (−0.01, +0.00) | 0.93 → 0.94 | +0.00 (−0.01, +0.01) |
| Bern | 55 | 27 | 2019–2022 | 0.15 | 0.79 → 0.80 | **+0.01** (+0.00, +0.01) | 0.65 → 0.66 | +0.00 (−0.00, +0.01) |
| Biel | 39 | 20 | 2023 | −0.06 | 0.71 → 0.75 | **+0.05** (+0.02, +0.08) | 0.75 → 0.76 | +0.01 (−0.03, +0.05) |
| Birmingham | 20 | 5 | 2020–2022 | 0.48 | 0.76 → 0.76 | +0.00 (−0.00, +0.00) | 0.78 → 0.78 | +0.00 (−0.00, +0.00) |
| Freiburg | 37 | 11 | 2022–2023 | 0.71 | 0.79 → 0.79 | +0.00 (−0.00, +0.00) | 0.78 → 0.79 | **+0.00** (+0.00, +0.01) |
| Ghent | 6 | 5 | 2016–2023 | 0.37 | 0.97 → 0.98 | +0.01 (−0.00, +0.07) | 0.90 → 0.91 | +0.00 (−0.01, +0.06) |
| Novi Sad | 25 | 3 | 2014–2017 | 0.09 | 0.73 → 0.75 | **+0.02** (+0.00, +0.03) | 0.72 → 0.73 | +0.02 (−0.00, +0.03) |
| Rennes | 18 | 5 | 2018 | 0.42 | 0.86 → 0.86 | +0.00 (−0.00, +0.01) | 0.85 → 0.85 | +0.00 (−0.00, +0.00) |
| Turku | 67 | 45 | 2019–2021 | 0.33 | 0.72 → 0.77 | **+0.05** (+0.02, +0.09) | 0.81 → 0.83 | **+0.02** (+0.00, +0.04) |
| Zurich | 248 | 87 | 2019–2021 | 0.64 | 0.82 → 0.83 | **+0.01** (+0.01, +0.02) | 0.73 → 0.74 | **+0.01** (+0.00, +0.01) |
| **All cities (pooled)** | 682 | 306 | — | 0.50 | 0.74 → 0.76 | **+0.01** (+0.01, +0.02) | 0.70 → 0.71 | **+0.01** (+0.00, +0.01) |

Station counts are for the night period; Freiburg has 38 and Novi Sad 24
stations over all hours.

![Pearson r per city, night model](figures/fairurbtemp_night_summary_pearson_r.png)

- **Every city scores above 0.5 at night**, against eight cities below 0.5
  for the day model with water cooling. Bern, Biel, Ghent, Novi Sad, Rennes
  and Turku gain 0.4–0.8 over it.
- **Water warming helps most where there is most water:** Turku and Biel
  (+0.05 each) and Amsterdam (+0.04, just short of significant). These are
  the same cities where water cooling helped most by day.
- **Amsterdam** is the one city where the night model is weaker than the
  stock day model at night (0.52 against 0.64). With 22 of 23 stations
  within 500 m of canals, it is probably the city most affected by the
  night model treating water as cool (see [Distance to
  water](#distance-to-water)).

### Day model

| City | Stations | Day r: stock → water | Δr day (95% CI) | All hours r: stock → water | Δr all hours (95% CI) |
| --- | ---: | --- | --- | --- | --- |
| Amsterdam | 23 | −0.06 → 0.68 | +0.74 (−0.26, +1.31) | 0.50 → 0.63 | +0.13 (−0.42, +0.72) |
| Basel | 133 | 0.00 → −0.02 | −0.03 (−0.12, +0.07) | 0.63 → 0.53 | **−0.11** (−0.18, −0.04) |
| Berlin | 11 | 0.25 → 0.15 | −0.10 (−0.35, +0.03) | 0.96 → 0.95 | −0.01 (−0.07, +0.03) |
| Bern | 55 | 0.21 → 0.18 | −0.03 (−0.10, +0.06) | 0.33 → 0.24 | **−0.09** (−0.16, −0.02) |
| Biel | 39 | −0.06 → 0.54 | **+0.60** (+0.05, +1.09) | 0.10 → 0.27 | +0.17 (−0.27, +0.63) |
| Birmingham | 20 | 0.23 → 0.22 | −0.01 (−0.04, +0.03) | 0.39 → 0.40 | +0.00 (−0.02, +0.04) |
| Freiburg | 38 | 0.53 → 0.51 | **−0.02** (−0.04, −0.00) | 0.82 → 0.80 | −0.01 (−0.03, +0.00) |
| Ghent | 6 | 0.26 → 0.37 | +0.11 (−0.61, +0.77) | 0.70 → 0.47 | −0.23 (−1.34, +0.03) |
| Novi Sad | 24 | 0.01 → −0.05 | −0.06 (−0.30, +0.14) | 0.51 → 0.34 | −0.17 (−0.30, +0.08) |
| Rennes | 18 | 0.61 → 0.60 | −0.01 (−0.06, +0.03) | 0.59 → 0.55 | **−0.03** (−0.10, −0.00) |
| Turku | 67 | 0.13 → 0.67 | **+0.54** (+0.23, +0.86) | 0.61 → 0.57 | −0.05 (−0.19, +0.09) |
| Zurich | 248 | 0.22 → 0.27 | +0.05 (−0.02, +0.12) | 0.70 → 0.63 | **−0.07** (−0.11, −0.03) |
| **All cities (pooled)** | 682 | 0.18 → 0.25 | **+0.06** (+0.02, +0.12) | 0.62 → 0.55 | **−0.06** (−0.09, −0.04) |

Zurich has 247 stations by day.

![Pearson r per city, day model](figures/fairurbtemp_day_summary_pearson_r.png)

These match the earlier 0.95 run: water cooling helps by day in the
water-rich cities (Turku, Biel, and Amsterdam with a wide interval) and
costs over all hours in Basel, Bern, Zurich and Rennes.

## Distance to water

![Observed and modelled night-time anomalies by distance to water](figures/fairurbtemp_night_anomaly_by_water_distance.png)

Anomalies (°C) centred on each city's mean, for the 671 stations with both
day and night observations.

| Distance to water | Stations | Observed, day | Day model, stock | Day model, water cooling | Observed, night | Night model, stock | Night model, water warming |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0–50 m | 47 | −0.25 | +0.35 | −0.27 | +0.27 | +0.04 | +0.09 |
| 50–150 m | 60 | +0.04 | +0.24 | +0.08 | +0.24 | +0.14 | +0.15 |
| 150–300 m | 88 | +0.09 | +0.15 | +0.07 | +0.19 | +0.15 | +0.15 |
| 300–500 m | 107 | +0.12 | +0.12 | +0.12 | +0.25 | +0.12 | +0.12 |
| 500–1000 m | 223 | +0.10 | −0.04 | +0.07 | −0.04 | +0.01 | +0.01 |
| > 1000 m | 123 | −0.07 | −0.24 | −0.08 | −0.37 | −0.19 | −0.20 |

Within 50 m, split by the class of the station's pixel:

| Stations within 50 m of water | Stations | Observed, day | Day model, water cooling | Observed, night | Night model, stock | Night model, water warming |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Pixel classed as water | 9 | −0.66 | −1.17 | +0.35 | −0.40 | −0.25 |
| Land pixel | 38 | −0.16 | −0.06 | +0.25 | +0.14 | +0.17 |

- **The night model follows the observed shape from 50 m outwards**: warm up
  to 500 m, about average at 500–1000 m, cool beyond 1 km. It underestimates
  the near-water excess in every band up to 500 m, by 0.04–0.13 °C from
  50 m on and 0.18 °C within 50 m.
- **On water pixels it has the wrong sign.** In the intensity method, CC
  depends only on `building_intensity`, which is 0 for water. So water
  pixels count as fully cool and come out 0.40 °C below the city mean, when
  observed nights there are 0.35 °C above it. The water term at −0.1 closes
  only a fifth of that gap (−0.40 → −0.25 °C). On land within 50 m, it
  gets two thirds of the way (+0.17 against +0.25 °C).
- **By day**, the 0.95 run reproduces the results reported before: the
  extension is close to the observations from 50 m on, but too cold on
  water pixels (−1.17 against −0.66 °C).

![Observed and modelled daytime anomalies by distance to water](figures/fairurbtemp_day_anomaly_by_water_distance.png)

Mean anomaly by land cover class at night (°C, `T_air`):

| Class | Stations | Observed | Night model, stock | Night model, water warming |
| --- | ---: | ---: | ---: | ---: |
| Built-up | 419 | +0.28 | +0.15 | +0.15 |
| Tree cover | 190 | −0.37 | −0.21 | −0.21 |
| Grassland | 57 | −0.71 | −0.30 | −0.30 |
| Water | 9 | +0.36 | −0.39 | −0.25 |
| Cropland | 5 | −1.51 | −0.53 | −0.54 |

The night model gets the sign right for every class except water, and ranks
the land classes in the observed order, but with about half the observed
contrast. Observed nights are much cooler over grassland and cropland than
under trees. With `building_intensity` 0 for all three, the model only
reproduces part of that, through its neighbourhood terms.

## Actual temperatures

How far is the modelled `T_air` from the temperature actually measured at
each station? The model's level is set by `t_ref` (the coldest WorldClim
August mean in the AOI, a 24-hour mean from 1970–2000) plus up to `uhi_max`.
The night model uses the same `t_ref` but a smaller, night-time `uhi_max`,
so its mean temperature per city is 0.5–2.3 °C lower than the day model's.

![Modelled vs observed actual temperatures, night model](figures/fairurbtemp_night_absolute_city_means.png)

Night model `T_air` with water warming against each station's June–August
mean night-time temperature. Bias is modelled minus observed. The centred
RMSE is the error left once the city's bias is removed.

| City | Stations | Observed night mean (°C) | Night model mean (°C) | Bias (°C) | RMSE (°C) | Centred RMSE (°C) | `t_ref` (min) | AOI median | Night `uhi_max` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Amsterdam | 23 | 16.6 | 18.1 | +1.4 | 1.5 | 0.55 | 16.6 | 17.0 | 3.1 |
| Basel | 133 | 18.3 | 17.3 | −1.0 | 1.2 | 0.64 | 16.2 | 18.4 | 2.8 |
| Berlin | 11 | 16.5 | 18.9 | +2.4 | 2.5 | 0.66 | 17.8 | 18.3 | 3.8 |
| Bern | 55 | 16.6 | 16.4 | −0.2 | 0.7 | 0.61 | 15.8 | 17.4 | 2.5 |
| Biel | 39 | 18.8 | 14.6 | −4.2 | 4.3 | 0.69 | 14.2 | 17.7 | 1.3 |
| Birmingham | 20 | 13.9 | 14.9 | +1.1 | 1.1 | 0.39 | 14.3 | 15.6 | 2.6 |
| Freiburg | 37 | 18.3 | 14.4 | −4.0 | 4.1 | 0.68 | 13.5 | 19.2 | 3.1 |
| Ghent | 6 | 17.0 | 19.4 | +2.4 | 2.5 | 0.19 | 18.0 | 18.3 | 2.7 |
| Novi Sad | 25 | 19.8 | 21.2 | +1.4 | 1.5 | 0.60 | 20.0 | 21.1 | 3.0 |
| Rennes | 18 | 16.7 | 18.4 | +1.7 | 1.8 | 0.54 | 17.9 | 18.4 | 2.3 |
| Turku | 67 | 14.3 | 15.2 | +0.9 | 1.1 | 0.70 | 14.9 | 15.4 | 1.3 |
| Zurich | 248 | 16.9 | 17.8 | +0.9 | 1.1 | 0.64 | 16.6 | 18.1 | 3.5 |
| **All stations** | 682 | 17.1 | 17.0 | −0.0 | 1.8 | 1.80 | | | |

Pooled over all stations (no centring), each model with its water term:

| Model | Period | Bias (°C) | MAE (°C) | RMSE (°C) | r | r over the 12 city means |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Day model | Day (12–17 h) | −6.1 | 6.1 | 6.6 | 0.21 | 0.17 |
| Day model | All hours | −2.4 | 2.5 | 3.1 | 0.34 | 0.25 |
| Night model | Night (0–5 h) | −0.0 | 1.4 | 1.8 | 0.39 | 0.35 |
| Night model | All hours | −3.2 | 3.2 | 3.7 | 0.34 | 0.31 |

- **At night the pooled bias is near zero only because the cities cancel
  out.** Eight cities are too warm by 0.9–2.4 °C and four too cold, two of
  them by about 4 °C. Within a city, the error once the bias is removed is
  0.2–0.7 °C.
- **`t_ref` explains the cold cities.** Biel and Freiburg, the two largest
  cold biases, have the largest gaps between the AOI minimum and median
  (3.5 and 5.7 °C), as in the day model.
- **The warm cities come from `t_ref` being a 24-hour mean.** Nights are
  cooler than the daily mean, so in flat cities, where the AOI minimum is
  close to the city's climate, adding the night `uhi_max` to it overshoots
  (Berlin, Ghent, Rennes).
- **For actual daily-mean temperatures the day model is closer** (bias
  −2.4 against −3.2 °C), only because its larger `uhi_max` offsets more of
  the cold `t_ref`. Neither is right; `t_ref` needs fixing first.
- **The water term makes almost no difference to actual temperatures at
  night**: +0.02 °C pooled.

![Modelled vs observed actual temperatures, day model](figures/fairurbtemp_day_absolute_city_means.png)

## Caveats

- **Building intensity is 0 or 1.** The EU biophysical table gives
  `building_intensity` 1 for built-up and 0 for every other class, so the
  night model is essentially a mixed built-up mask. Its scores show how much
  of the night-time pattern that alone explains, not how well a graded
  intensity would do.
- **One night-time water strength.** Only −0.1 has been run. The
  near-water results suggest it is too weak, but the optimum, and whether
  the cooling distance should change with it, are untested.
- **No night-time reference temperature.** WorldClim offers monthly means
  only, so both models use the same 24-hour `t_ref`.
- **Land cover year.** All cities use ESA WorldCover 2021. Amsterdam
  (2014–2022 data), Novi Sad (2014–2017) and Ghent (2016–2023) are furthest
  from it.
- **Water detection and point sampling.** Only water that WorldCover maps
  at 10 m counts, and each station is compared with its one 10 m pixel; a
  small location error can move a station across a water edge.
- **Small networks.** Ghent (6), Berlin (11) and Rennes (18) have wide
  confidence intervals; the pooled score is more reliable than any small
  city.
- **Summer only.** June–August.

## Next steps

1. **Stop the night model treating water as cool.** Give water a non-zero
   `building_intensity` in a night-time biophysical table (set with the
   night scenario's `biophysical_table_path`). Score the water-pixel and
   land-within-50 m groups separately.
2. **Strengthen the night-time water warming.** Try −0.3 to −0.5. The
   near-water excess is underestimated by 0.04–0.18 °C out to 500 m, and
   the gain in r so far has come with no city getting worse. Check how many
   pixels get HM below 0 (17 stations at −0.1).
3. **Graded building intensity.** Replace the 0/1 values with a gradient
   (e.g. from impervious-surface fraction or building height), and give
   grassland and cropland lower values than trees, to reproduce their
   cooler nights.
4. **Calibrate the night-time `uhi_max`.** The night model's spread is about
   two thirds of the observed (slope 1.2). Try a larger value than the AOI
   maximum of the YCEO night-time raster, or a fixed value per city.
5. **`t_ref` from the city, not the AOI minimum.** Set it to the AOI median
   or the WorldClim value at the stations, or take it from a rural reference
   station. This fixes most of the per-city bias in both models, without
   changing r.
6. **Settle the daytime strength.** This run used 0.95, the previous one
   0.7. By day the two score the same; 0.7 is closer on water pixels and
   0.95 on land within 150 m. The night-time cost that favoured 0.7 no
   longer applies once nights use the night model, so the choice can rest
   on the daytime amplitude alone.
