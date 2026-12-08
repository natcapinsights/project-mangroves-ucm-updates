# Urban Cooling Model with and without the water-body extension: FAIRUrbTemp results

How well the InVEST Urban Cooling Model (UCM) reproduces summer air
temperature in 12 European cities, with and without the water-body extension.
The method and the per-city data handling are in
[validation_fairurbtemp.md](validation_fairurbtemp.md).

Run of 2026-12-08, with [configs/fairurbtemp.yml](../configs/fairurbtemp.yml)
and `water_cooling_capacity` lowered from the default 0.95 to **0.7**. All
other settings are the defaults. Outputs are in
`Workspace/ucm_fairurbtemp/invest/validation/` and
`Workspace/ucm_fairurbtemp/invest/<city>/validation/`. The stock UCM results
are identical to the earlier run at 0.95; [What changed from 0.95 to
0.7](#what-changed-from-095-to-07) compares the two runs of the extension.

## Summary

- **The extension still improves the daytime pattern and worsens the
  night-time pattern, but the night-time cost is smaller at 0.7.** Pooled
  over 682 stations in 12 cities, the correlation between modelled and
  observed temperature anomalies goes from 0.18 to 0.24 by day (Δr +0.06,
  95% CI +0.02 to +0.11). At night it falls from 0.63 to 0.55 (Δr −0.08,
  CI −0.11 to −0.05). Over all hours it falls from 0.62 to 0.59 (Δr −0.03,
  CI −0.05 to −0.00).
- **Lowering the strength kept almost all of the daytime gain and removed
  about 40% of the night-time loss.** At 0.95 the pooled Δr was +0.06 by
  day, −0.13 at night and −0.06 over all hours.
- **The underlying conflict is physical.** Stations within 50 m of water are
  0.25 °C cooler than their city's mean by day, but 0.27 °C warmer at night:
  water stores heat and releases it after sunset. The UCM gives one map for
  all hours, so any cooling near water helps by day and hurts at night.
  Lowering the strength only changes the balance.
- **The cooling now sits too much on the water and too little on the land
  beside it.** On the 9 stations whose pixel is water, the extension gives
  −0.80 °C against −0.66 °C observed by day: close, after overshooting
  (−1.17 °C) at 0.95. On the 38 land stations within 50 m of water, it gives
  +0.01 °C against −0.16 °C observed.
- **The daytime gains are concentrated in water-rich cities.** Turku
  (r 0.13 → 0.65) and Biel (−0.06 → 0.49) improve significantly by day.
  Amsterdam (−0.06 → 0.66) improves by a similar amount, but with a wide
  confidence interval. At night, Amsterdam, Basel, Bern, Turku and Zurich
  get significantly worse.
- **Away from water the two models are the same.** Beyond 500 m from water,
  pooled r is 0.63 for both over all hours.
- **The stock UCM itself matches nights far better than days.** Pooled r is
  0.63 at night (with a slope of 0.98, so the spatial range is about right)
  but only 0.18 by day.
- **Actual temperatures are off by more than the pattern.** Against each
  station's 24-hour mean temperature, the model is 2.2 °C too cold on
  average (RMSE 3.0 °C), and between −7.0 °C (Freiburg) and +1.9 °C (Ghent)
  per city. Most of this comes from `t_ref`, not the land cover: it is the
  coldest WorldClim pixel in the AOI, which in hilly AOIs is far below the
  city. The extension changes the bias by about −0.2 °C. See
  [Actual temperatures](#actual-temperatures).

**Recommendation.** Use 0.7 rather than 0.95: it is as good by day and less
harmful at night. Even so, treat the extension as a daytime model of water
cooling. For a night-time or daily-mean temperature map it still lowers the
scores, because a night version would need water to warm, not cool, its
surroundings. See [Next steps](#next-steps).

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
  of the change in r (extension minus stock) come from a paired bootstrap:
  4,000 resamples of stations, with both models scored on each resample
  (`delta_r_bootstrap.csv`). In the pooled score, each city is centred on
  its own mean, so it measures ranking within cities, not differences
  between them.
- **Actual temperatures** are compared separately, without removing any
  mean (`absolute_metrics.csv`); see
  [Actual temperatures](#actual-temperatures).

Every number here is produced by
[scripts/validate_fairurbtemp.py](../scripts/validate_fairurbtemp.py)
(`--skip-run` re-scores without re-running the model).

## Results by city

`T_air` (with air mixing). **Bold** Δr: the 95% confidence interval excludes
zero. Intervals shown as −0.00 or +0.00 are bold or not according to the
unrounded value.

| City | Stations scored | Within 500 m of water | Summers | Day r: stock → water | Δr day (95% CI) | Night r: stock → water | Δr night (95% CI) | All hours r: stock → water | Δr all hours (95% CI) |
| --- | ---: | ---: | --- | --- | --- | --- | --- | --- | --- |
| Amsterdam | 23 | 22 | 2014–2022 | −0.06 → 0.66 | +0.71 (−0.17, +1.26) | 0.64 → 0.33 | **−0.31** (−0.65, −0.00) | 0.50 → 0.71 | +0.21 (−0.27, +0.76) |
| Basel | 133 | 71 | 2020–2022 | 0.00 → −0.02 | −0.02 (−0.09, +0.05) | 0.68 → 0.61 | **−0.07** (−0.12, −0.02) | 0.63 → 0.58 | **−0.06** (−0.11, −0.01) |
| Berlin | 11 | 5 | 2020–2023 | 0.25 → 0.17 | −0.08 (−0.28, +0.02) | 0.88 → 0.91 | +0.03 (−0.01, +0.10) | 0.96 → 0.95 | −0.00 (−0.05, +0.03) |
| Bern | 55 | 27 | 2019–2022 | 0.21 → 0.18 | −0.03 (−0.09, +0.05) | 0.25 → 0.17 | **−0.08** (−0.14, −0.03) | 0.33 → 0.26 | **−0.07** (−0.12, −0.01) |
| Biel | 39 | 20 | 2023 | −0.06 → 0.49 | **+0.55** (+0.07, +1.03) | 0.06 → −0.05 | −0.12 (−0.35, +0.04) | 0.10 → 0.26 | +0.17 (−0.21, +0.61) |
| Birmingham | 20 | 5 | 2020–2022 | 0.23 → 0.23 | −0.00 (−0.03, +0.03) | 0.47 → 0.48 | +0.01 (−0.02, +0.06) | 0.39 → 0.40 | +0.00 (−0.02, +0.03) |
| Freiburg | 38 | 11 | 2022–2023 | 0.53 → 0.51 | **−0.01** (−0.03, −0.00) | 0.71 → 0.71 | +0.01 (−0.01, +0.02) | 0.82 → 0.81 | −0.01 (−0.02, +0.00) |
| Ghent | 6 | 5 | 2016–2023 | 0.26 → 0.37 | +0.11 (−0.56, +0.64) | 0.68 → 0.48 | −0.20 (−0.87, +0.00) | 0.70 → 0.57 | −0.13 (−0.96, +0.09) |
| Novi Sad | 24 | 3 | 2014–2017 | 0.01 → −0.04 | −0.05 (−0.24, +0.12) | 0.24 → 0.12 | −0.13 (−0.23, +0.05) | 0.51 → 0.37 | −0.14 (−0.24, +0.08) |
| Rennes | 18 | 5 | 2018 | 0.61 → 0.60 | −0.01 (−0.05, +0.02) | 0.45 → 0.43 | −0.02 (−0.07, +0.00) | 0.59 → 0.56 | −0.02 (−0.08, +0.00) |
| Turku | 67 | 45 | 2019–2021 | 0.13 → 0.65 | **+0.52** (+0.23, +0.82) | 0.63 → 0.40 | **−0.23** (−0.44, −0.05) | 0.61 → 0.62 | +0.01 (−0.11, +0.13) |
| Zurich | 248 | 87 | 2019–2021 | 0.22 → 0.27 | +0.05 (−0.01, +0.11) | 0.77 → 0.69 | **−0.08** (−0.12, −0.04) | 0.70 → 0.67 | **−0.04** (−0.06, −0.01) |
| **All cities (pooled)** | 682 | 306 | — | 0.18 → 0.24 | **+0.06** (+0.02, +0.11) | 0.63 → 0.55 | **−0.08** (−0.11, −0.05) | 0.62 → 0.59 | **−0.03** (−0.05, −0.00) |

![Pearson r per city, stock UCM vs water-body extension](figures/fairurbtemp_summary_pearson_r.png)

Notes on individual cities:

- **Amsterdam:** 22 of 23 stations are within 500 m of water (canals), and
  the extension cools them by up to 3.7 °C (mean 0.7 °C), the largest effect
  of any city. The daytime gain is large but uncertain: with 23 stations, a
  few canal-side stations drive it. It is also the only city where the
  extension improves the all-hours score by much (0.50 → 0.71), though not
  significantly.
- **Turku and Biel:** clear daytime gains. Most of Turku's stations (45 of
  67) and half of Biel's (20 of 39) are within 500 m of water. Over all
  hours, Turku now breaks even (0.61 → 0.62; it was 0.57 at 0.95).
- **Basel and Zurich:** the Rhine and Lake Zurich make near-water stations
  warm at night (+0.40 and +0.62 °C relative to the city mean, for stations
  within 150 m), so the extension's cooling costs most here. Both still lose
  significantly at night and over all hours, but about 40% less than at
  0.95.
- **Berlin, Birmingham, Freiburg, Rennes:** few stations near water; the two
  models are nearly identical. Rennes's small losses are no longer
  significant.
- **Ghent:** 6 stations; no reliable conclusion either way.

## Distance to water

![Observed and modelled anomalies by distance to water](figures/fairurbtemp_anomaly_by_water_distance.png)

Anomalies centred on each city's mean, averaged over the 671 stations with
both day and night observations (`anomaly_by_water_distance.csv` has each
period on its own, with the standard error of the observed mean).

| Distance to water | Stations | Observed, day | Observed, night | Stock UCM | Extension |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0–50 m | 47 | −0.25 | +0.27 | +0.35 | −0.15 |
| 50–150 m | 60 | +0.04 | +0.24 | +0.24 | +0.11 |
| 150–300 m | 88 | +0.09 | +0.19 | +0.15 | +0.09 |
| 300–500 m | 107 | +0.12 | +0.25 | +0.12 | +0.12 |
| 500–1000 m | 223 | +0.10 | −0.04 | −0.04 | +0.04 |
| > 1000 m | 146 | −0.22 | −0.43 | −0.32 | −0.20 |

- **By day**, observed cooling is confined to the first 50 m; from 50 m on,
  near-water stations are slightly warmer than average. From 150 m on, the
  extension matches the observations to within 0.06 °C. Within 150 m it is
  now slightly too warm (−0.15 vs −0.25 °C, and +0.11 vs +0.04 °C); at 0.95
  it matched these bands more closely (−0.27 and +0.08 °C).
- **At night**, stations up to 500 m from water are about 0.2–0.3 °C warmer
  than average. The stock UCM follows this; the extension does not.
- **Beyond 1 km** of water, stations are cooler at all hours. These are
  mostly peripheral and rural stations, and both models capture this.

The 0–50 m band splits in two (daytime anomalies, °C):

| Stations within 50 m of water | Stations | Observed, day | Observed, night | Stock UCM | Extension (0.7) | Extension (0.95) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Pixel classed as water | 9 | −0.66 | +0.35 | +0.66 | −0.80 | −1.17 |
| Land pixel | 38 | −0.16 | +0.25 | +0.28 | +0.01 | not computed |

The stations on water pixels (quays, bridges and embankments at 10 m) are
now close to the observations by day. Land stations next to the water get
almost none of the cooling seen there. So the extension's cooling is
concentrated too tightly on the water pixels themselves.

## Other findings

Pooled scores for all four model outputs:

| Period | Model output | Pearson r | Spearman ρ | RMSE (°C) | Slope | RMSE after linear fit (°C) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Day | Stock `T_air` | 0.18 | 0.13 | 0.94 | 0.28 | 0.84 |
| Day | Extension `T_air` | 0.24 | 0.20 | 0.90 | 0.38 | 0.83 |
| Day | Stock `T_air_nomix` | 0.24 | 0.19 | 1.29 | 0.17 | 0.83 |
| Day | Extension `T_air_nomix` | 0.26 | 0.23 | 1.29 | 0.18 | 0.83 |
| Night | Stock `T_air` | 0.63 | 0.65 | 0.67 | 0.98 | 0.67 |
| Night | Extension `T_air` | 0.55 | 0.56 | 0.73 | 0.88 | 0.72 |
| Night | Stock `T_air_nomix` | 0.45 | 0.50 | 1.11 | 0.33 | 0.77 |
| Night | Extension `T_air_nomix` | 0.40 | 0.42 | 1.18 | 0.29 | 0.80 |
| All hours | Stock `T_air` | 0.62 | 0.61 | 0.52 | 0.69 | 0.49 |
| All hours | Extension `T_air` | 0.59 | 0.59 | 0.53 | 0.68 | 0.51 |
| All hours | Stock `T_air_nomix` | 0.52 | 0.55 | 1.02 | 0.27 | 0.54 |
| All hours | Extension `T_air_nomix` | 0.48 | 0.50 | 1.06 | 0.25 | 0.55 |

- **The UCM is a better night-time model than a daytime one.** By night its
  spatial pattern and range (slope 0.98) match the observations. By day,
  street-level temperatures vary with local sun exposure and sensor shading,
  which 10 m land cover classes can't resolve; the mean anomaly per land
  cover class is right (trees −0.36 °C observed, −0.23 °C modelled; built-up
  +0.18 vs +0.10), but the variation within each class is not.
- **Air mixing helps at night and over all hours** (pooled r 0.63 vs 0.45
  at night for the stock model), but not by day (0.18 vs 0.24). It also
  brings the modelled spread close to the observed: the pooled standard
  deviation of the modelled anomaly is 1.2 °C without mixing and 0.56 °C
  with it, against 0.63 °C observed (all hours).
- **`uhi_max` varies a lot between cities** (1.9 °C in Turku to 5.7 °C in
  Amsterdam, from the downloaded rasters), and the slopes show it is not
  always in proportion to the observed spread. In Turku the stock model's
  night slope is 2.3, so `uhi_max` there is probably too small. In
  Amsterdam the all-hours slope is 0.17, so it is probably too large. This
  changes RMSE but not r.

## What changed from 0.95 to 0.7

Pooled `T_air` scores of the extension (the stock UCM is unchanged):

| | Day r | Night r | All hours r | Δr day | Δr night | Δr all hours |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Stock UCM | 0.18 | 0.63 | 0.62 | | | |
| Extension, 0.95 | 0.25 | 0.50 | 0.55 | +0.06 | −0.13 | −0.06 |
| Extension, 0.7 | 0.24 | 0.55 | 0.59 | +0.06 | −0.08 | −0.03 |

- **The daytime gain is not sensitive to the strength.** Pearson r measures
  the ranking of stations, so weaker cooling in the same places ranks them
  almost the same way. Within 500 m of water, daytime r is 0.14 at 0.95 and
  0.11 at 0.7 (stock −0.06).
- **The night-time and all-hours losses fall by about 40–50%**, because
  the wrong-signed cooling near water is smaller.
- **Daytime amplitude near water:** better on water pixels (−0.80 against
  −0.66 °C observed, from −1.17 °C), worse within 150 m on average (see
  [Distance to water](#distance-to-water)). Lowering the strength cannot
  fix both: the shape of the cooling has to change too.

## Actual temperatures

The comparisons above deliberately ignore the model's absolute level. This
section asks the other question: how far is the modelled `T_air` from the
temperature actually measured at each station?

The model's level comes from two inputs downloaded per city:

- `t_ref`: the **lowest** WorldClim 2.1 August mean temperature in the AOI.
  It is a 24-hour mean, and a 1970–2000 climatology.
- `uhi_max`: the **highest** summer daytime UHI magnitude (2018) in the AOI.
  Pixels get between 0 and `uhi_max` added to `t_ref`.

So the fair comparison is with the observed 24-hour mean (the "all hours"
period). The day and night comparisons are given too, but a daily-mean model
is bound to be too cold by day and too warm at night.

![Modelled vs observed actual temperatures](figures/fairurbtemp_absolute_city_means.png)

`T_air` against each station's June–August mean temperature, all hours.
Bias is modelled minus observed. The centred RMSE is the error left once the
city's bias is removed. `t_ref` (minimum) is what the model used; the AOI
median is given for comparison.

| City | Stations | Observed mean (°C) | Stock UCM mean (°C) | Bias, stock (°C) | Bias, extension (°C) | RMSE, stock (°C) | Centred RMSE, stock (°C) | `t_ref` (min) | AOI median | `uhi_max` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Amsterdam | 23 | 18.5 | 20.3 | +1.8 | +1.1 | 1.9 | 0.65 | 16.6 | 17.0 | 5.7 |
| Basel | 133 | 20.8 | 18.9 | −1.9 | −2.1 | 2.1 | 0.75 | 16.2 | 18.4 | 5.1 |
| Berlin | 11 | 20.1 | 19.5 | −0.7 | −0.7 | 0.7 | 0.26 | 17.8 | 18.3 | 4.3 |
| Bern | 55 | 20.1 | 16.9 | −3.2 | −3.3 | 3.2 | 0.57 | 15.8 | 17.4 | 2.9 |
| Biel | 39 | 21.9 | 15.4 | −6.5 | −6.7 | 6.6 | 0.54 | 14.2 | 17.7 | 2.6 |
| Birmingham | 20 | 16.4 | 16.6 | +0.2 | +0.2 | 0.6 | 0.56 | 14.3 | 15.6 | 5.2 |
| Freiburg | 38 | 22.3 | 15.3 | −7.0 | −7.0 | 7.0 | 0.47 | 13.5 | 19.2 | 4.2 |
| Ghent | 6 | 19.4 | 21.3 | +1.9 | +1.6 | 1.9 | 0.50 | 18.0 | 18.3 | 4.9 |
| Novi Sad | 24 | 24.1 | 22.6 | −1.5 | −1.7 | 1.5 | 0.47 | 20.0 | 21.1 | 4.0 |
| Rennes | 18 | 19.8 | 19.6 | −0.2 | −0.2 | 0.6 | 0.61 | 17.9 | 18.4 | 3.3 |
| Turku | 67 | 17.7 | 15.7 | −2.0 | −2.2 | 2.0 | 0.35 | 14.9 | 15.4 | 1.9 |
| Zurich | 248 | 20.2 | 18.5 | −1.6 | −1.8 | 1.8 | 0.85 | 16.6 | 18.1 | 4.1 |
| **All stations** | 682 | 20.2 | 18.0 | −2.2 | −2.3 | 3.0 | 2.02 |  |  |  |

Pooled over all stations (no centring):

| Period | Model | Bias (°C) | MAE (°C) | RMSE (°C) | r | r over the 12 city means |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Day (12–17 h) | Stock UCM | −5.9 | 5.9 | 6.4 | 0.16 | 0.13 |
| Day (12–17 h) | Extension | −6.1 | 6.1 | 6.5 | 0.20 | 0.16 |
| Night (0–5 h) | Stock UCM | +1.0 | 1.8 | 2.1 | 0.41 | 0.32 |
| Night (0–5 h) | Extension | +0.8 | 1.6 | 2.0 | 0.41 | 0.33 |
| All hours | Stock UCM | −2.2 | 2.4 | 3.0 | 0.32 | 0.23 |
| All hours | Extension | −2.3 | 2.5 | 3.1 | 0.33 | 0.25 |

- **Most of the error is a per-city offset, not the pattern.** Within a
  city, the error once the bias is removed is 0.3–0.9 °C. Between cities,
  the biases range over 9 °C, so pooled RMSE is 3.0 °C.
- **`t_ref` is the main cause.** It is the coldest pixel in the AOI, so
  wherever the 3 km buffer reaches higher ground, `t_ref` drops well below
  the city's own climate. That is the case for Freiburg (Black Forest
  foothills: minimum 13.5 °C, median 19.2 °C), Biel (Jura: 14.2 vs
  17.7 °C), Bern (15.8 vs 17.4 °C) and Basel (16.2 vs 18.4 °C). Freiburg,
  Biel and Bern have the three largest cold biases. Since `T_air` rises one for one with `t_ref`, using
  the AOI median instead would remove 5.7 °C of Freiburg's −7.0 °C bias and
  3.5 °C of Biel's −6.5 °C. In flat cities (Amsterdam, Ghent, Rennes,
  Turku) the minimum and median differ by 0.5 °C or less.
- **The rest is climate and season.** WorldClim is a 1970–2000 August
  climatology, while the observations are June–August 2014–2023. Recent
  warming makes the observations warmer, and June is cooler than August, so
  the two effects partly cancel. The warm biases (Amsterdam, Ghent) come
  from a large `uhi_max` (4.9–5.7 °C) on top of a `t_ref` that is already
  close to the city's climate.
- **The model does not get the differences between cities.** Over the 12
  city means, r is 0.23 (all hours): the model's ranking of cities from
  coolest to warmest has little relation to the observed one. Novi Sad is
  the warmest both observed and modelled, but Freiburg and Biel, the next
  warmest observed, are the coldest modelled.
- **The extension makes little difference to actual temperatures.** It
  lowers the modelled mean by about 0.2 °C (0.7 °C in Amsterdam, where it
  halves the warm bias, from +1.8 to +1.1 °C). Elsewhere it slightly
  worsens the cold bias by day and over all hours, and slightly reduces the
  warm bias at night.

## Caveats

- **Land cover year.** All cities use ESA WorldCover 2021. Amsterdam
  (2014–2022 data), Novi Sad (2014–2017) and Ghent (2016–2023) are furthest
  from it.
- **Water detection.** Only water that WorldCover maps at 10 m counts.
  Narrow canals, streams and fountains may be missed, and some stations sit
  on pixels classed as water.
- **Point sampling.** Each station is compared with its one 10 m pixel. A
  small offset in station location can move it across a water edge.
- **Small networks.** Ghent (6), Berlin (11) and Rennes (18) have wide
  confidence intervals; the pooled score is more reliable than any small city.
- **Summer only.** June–August. Water's night-time warming may be stronger
  in late summer and autumn, after the water has warmed over the season; this
  was not tested.
- **Two strengths only.** 0.95 and 0.7 have been run. The optimum for the
  daytime amplitude may lie between them, or the strength may need to be
  tuned together with the cooling distance.

## Next steps

1. **Day/night water term.** Make the sign and strength of the water effect
   depend on the time of day: cooling by day as now, warming of about
   0.2–0.3 °C within ~500 m at night. A quick test of the night version is a
   run with a small negative `water_cooling_capacity`. The model spec sets no
   range on it, but check that HM is kept at 0 or more.
2. **Reshape the daytime cooling, not just its strength.** At 0.7 the water
   pixels are about right (−0.80 vs −0.66 °C), but land within 50 m gets
   almost none of the observed −0.16 °C. Test spreading the cooling onto
   the first few land pixels (e.g. a short distance-decay kernel from the
   water edge), and score the daytime period and the water-pixel and
   land-within-50 m groups separately.
3. **Calibrate the daytime reach.** Observed daytime cooling ends within about
   50 m, while the default cooling distance for a 1 ha water body is 180 m.
   Try a shorter `water_area_cooling_distance` together with the strength.
4. **Sample a disk, not a pixel.** Re-score with `sample_radius_m` of 20–30 m
   to reduce the effect of location error (`--skip-run`, no model re-run
   needed). This also blends water and land pixels at the edge, which bears
   on step 2.
5. **`t_ref` from the city, not the AOI minimum.** For actual temperatures,
   set `t_ref` from the WorldClim value at the stations or the AOI median,
   or from a rural reference station, rather than the AOI minimum. It does
   not change the spatial scores (r), only the bias.
6. **Land cover.** Repeat for the cities furthest from 2021 with a
   year-matched or more detailed land cover (see the alternatives in
   [validation_fairurbtemp.md](validation_fairurbtemp.md#land-cover-alternatives)).
