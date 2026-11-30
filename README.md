# project-mangroves-ucm-updates

Improvements to the InVEST Urban Cooling Model (UCM) that add a cooling
effect from water bodies, and replace the UCM's hard 2 ha green-area threshold
with a smooth one.

The code runs the stock UCM (`natcap.invest` 3.17), then recomputes the heat
mitigation index (HM) and everything downstream of it. The stock outputs are
kept for comparison.

## Contents

| Path | What it is |
| --- | --- |
| [src/waterbody_postprocessing.py](src/waterbody_postprocessing.py) | `execute(args)` and `validate(args)`: runs the UCM, then the post-processing |
| [src/model_spec.py](src/model_spec.py) | InVEST `MODEL_SPEC` that extends the UCM spec with the new inputs and outputs |
| [scripts/singapore.py](scripts/singapore.py) | Singapore workflow: downloads data, prepares UCM inputs, calls `execute` |
| [scripts/madisonwi.py](scripts/singapore.py) | Madison, WI workflow: downloads data, prepares UCM inputs, calls `execute` , compares to temperature data |
| [scripts/fairurbtemp.py](scripts/fairurbtemp.py) | FAIRUrbTemp workflow for 12 European cities: downloads data, prepares UCM inputs, calls `execute` , compares to temperature data |
| [configs/test.yml](configs/test.yml) | Workflow configuration, including the post-processing settings |

## Method

```text
w_green       = 1 / (1 + exp(-(A_green - green_threshold) / green_scale))
s(A)          = clip(ln(A / A_min) / ln(A_sat / A_min), 0, 1)
CC_water_park = water_cooling_capacity * s(A_nearest) * 0.05 ** (d / D)
HM            = min(CC + w_green * max(CC_park - CC, 0) + CC_water_park, 1)
```

`CC`, `CC_park` and the green area sum `A_green` are the UCM's own intermediates.
After HM is recomputed, the rest of the UCM steps are rerun with UCM's own
functions: `T_air_nomix = T_ref + (1 - HM) * UHI_max`, air mixing to `T_air`,
the optional work-productivity and energy valuations, and `uhi_results`.

### Green areas: a sigmoid instead of a threshold

In the stock UCM, a pixel takes `max(CC, CC_park)` if the green area within
`green_area_cooling_distance` is at least 2 ha, and `CC` otherwise. Here a
logistic weight `w_green` on the surrounding green area replaces the
threshold. With `green_area_threshold_ha = 2` and a very small
`green_area_sigmoid_scale_ha`, the result matches the stock UCM, except at pixels whose green
area is exactly 2 ha (weight 0.5 rather than 1).

### Water areas: distance decay, log area scaling, added directly

1. **Water pixels** come from a new `water_area` column (1/0) in the
   biophysical table, which works like `green_area`. Water pixels are grouped into
   water bodies (8-connected).
2. **Distance decay.** For every pixel, `d` is the distance to the nearest
   water pixel. Water cooling decays exponentially and falls to 5% of its
   edge value at `D = water_area_cooling_distance`. This matches the "water
   cooling distance" reported in remote-sensing studies, the distance from
   the water edge to the first turning point of the land surface temperature
   (LST) curve.
3. **Log area scaling with saturation.** Cooling strength grows with the
   logarithm of the nearest water body's area `A`. It is 0 at
   `A_min = water_area_min_ha` and levels off at
   `A_sat = water_area_saturation_ha`.
4. **Added directly to HM.** The water term is added, not compared with CC.
   So water also cools green surroundings, and the two effects add up (see
   Du et al. below). `water_cooling_capacity` is the HM added at the edge of a
   water body of at least `A_sat`.

## Inputs

All `ucm.execute` arguments, plus:

| Argument | Default | Meaning |
| --- | --- | --- |
| `biophysical_table_path` | — | Must also have a `water_area` column (1 = water, 0 = not) |
| `green_area_threshold_ha` | 2 | Surrounding green area (ha) at which `w_green` = 0.5 |
| `green_area_sigmoid_scale_ha` | 0.5 | Logistic scale (ha); smaller is sharper |
| `water_cooling_capacity` | 0.5 | HM added at the edge of a water body at least `A_sat` in area |
| `water_area_cooling_distance` | 300 m | Distance from the water edge at which the effect is 5% of its edge value |
| `water_area_min_ha` | 0.01 ha | Water body area with no effect |
| `water_area_saturation_ha` | 1000 ha | Water body area above which the effect stops growing |

For the ESA WorldCover table, set `water_area = 1` at least for class 80
(permanent water bodies). You might also include 90 (wetland) and 95 (mangroves).

## Outputs

The stock UCM outputs stay where the UCM writes them. Post-processed copies go
to `<workspace>/postprocessing/` with the same layout. Their ids in the
returned registry have the prefix `postprocessed_`: `hm`, `t_air_nomix`,
`t_air`, `uhi_results`, and the valuation outputs if they are enabled. The new
intermediates in `postprocessing/intermediate/` are:

| Raster | Contents |
| --- | --- |
| `water_area.tif` | Water pixels (from the `water_area` column) |
| `water_distance.tif` | Distance (m) to the nearest water pixel |
| `water_body_area.tif` | Area (ha) of the nearest water body |
| `water_area_factor.tif` | Log area factor `s(A)` (0–1) |
| `cc_water_park.tif` | HM added by water |
| `green_area_weight.tif` | Green sigmoid weight `w_green` (0–1) |

## Calibration from the literature

The water defaults come from two Landsat-8 LST studies, both of which publish
per-water-body tables:

**Kang et al. (2023), Nanjing, 35 water bodies (Table A1).**

- Cooling intensity at the water edge rises with log area:
  `WCI = 2.23 + 0.491 ln(A_ha)` °C (r = 0.70, p < 0.001).
- The fit reaches 0 at about 0.01 ha, which sets `A_min`. With
  `A_sat = 1000 ha`, `s` = 0.4, 0.6 and 0.8 at 1, 10 and 100 ha, the same
  relative scaling as the fit.
- Cooling distance does not depend on area (r = 0.12). The median is
  200 m and the range 96–446 m.

**Du et al. (2016), Shanghai, 18 lakes and 3 rivers (Table 2).**

- For lakes, the slope against log area is +0.38 °C, close to Kang's, but
  not significant (r = 0.21).
- The median cooling distance is 670 m (range 370–1470 m).
- More complex shapes have shorter cooling distances (Spearman rho −0.77).
  Lakes cool more than rivers.
- More surrounding vegetation strengthens water cooling: rho +0.64 for
  amplitude and +0.52 for distance. More impervious surface weakens it
  (rho −0.60 and −0.66). This is why the water term is added directly to HM.
- Table 2 labels water area in km², but the values only make sense in ha
  (lakes were chosen as "larger than 1 ha"). They are read as ha here. This
  changes only the fitted intercepts.

`water_area_cooling_distance` defaults to 300 m, the median of the two studies
pooled (56 water bodies, median 301 m).

Both studies measure **land surface temperature**, not air temperature, so
their °C values are not directly comparable with UCM air temperatures.
`T_air_nomix` (before air mixing) is the closest UCM output.

## Model behaviour

These come from synthetic tests: a single lake on a 5 km urban grid at 10 m,
with ESA WorldCover table values, `uhi_max = 3 °C` and `t_air_average_radius = 200 m`.

| Lake | Edge cooling, before mixing | Water vs background, before mixing | Distance to 5% of edge, before / after mixing | Edge cooling, after mixing |
| --- | --- | --- | --- | --- |
| 1 ha | 0.54 °C | 1.07 °C | 320 / 770 m | 0.13 °C |
| 10 ha | 0.82 | 1.37 | 310 / 730 m | 0.40 |
| 100 ha | 1.09 | 1.67 | 320 / 720 m | 0.90 |
| 10 ha, river-shaped | 0.81 | 1.37 | 320 / 710 m | 0.27 |
| 10 ha, 200 m grass ring | 1.30 | 1.37 | 270 / 750 m | 0.59 |

How this compares with the literature:

| Finding | Model |
| --- | --- |
| Cooling intensity grows with log area (Kang) | ✓ Edge cooling doubles from 1 to 100 ha, the same ratio as Kang's fit |
| Vegetation around water strengthens cooling (Du) | ✓ A grass ring raises edge cooling by 60% |
| Complex shapes and rivers cool less (Du) | ✓ After air mixing only; before mixing, shape has no effect |
| Cooling distance 200 m (Kang) to 670 m (Du) | ✓ 300 m by construction before mixing; about 700–770 m after mixing |
| Vegetation lengthens cooling distance (Du) | ✗ The model has no wind or circulation mechanism |
| Intensity 2.2–4.5 °C at the edge (Kang), 3.3 °C mean for water vs surroundings (Du) | Lower: 0.5–1.7 °C. Edge cooling before mixing is about `uhi_max × water_cooling_capacity × s(A)`, so those are the calibration settings |

With no water and a very small green sigmoid scale, HM matches the stock UCM.

## Limitations

- **Air mixing.** The UCM's air-mixing step (`t_air_average_radius`)
  controls how far cooling reaches in `T_air`, and dilutes small water
  bodies far more than large ones. From 1 to 100 ha, edge cooling grows 7×
  after mixing, against about 2× in the literature. If `T_air` should keep
  the literature's area relationship, try a smaller mixing radius.
- **Nearest water body only.** Each pixel is affected only by the water body
  nearest to it, so a small pond can hide a larger lake slightly farther away.
- **In-memory calculation.** Water body labelling and the distance transform
  load the whole raster. For Singapore at 10 m (about 17M pixels), expect a
  few hundred MB.
- **No time variation.** The literature reports strong seasonal differences
  (summer strongest; Wu et al. 2020, Yu et al. 2020). To model seasons, run
  each one separately with its own `t_ref`, `uhi_max`, ET0 and water settings.
- **Surface vs air temperature.** Calibrating against LST studies requires a
  choice about how to convert LST differences to air-temperature differences.
- **The 2 ha midpoint.** The green weight is 0.5 at exactly 2 ha, rather than
  the UCM's 1.

## Running

```python
import waterbody_postprocessing  # with src/ on the Python path

registry = waterbody_postprocessing.execute(ucm_args)  # UCM args plus the inputs above
problems = waterbody_postprocessing.validate(ucm_args)  # [] if valid
```

Validation rejects negative values, but InVEST treats 0 as "not provided".
`execute` raises an error for a cooling distance of 0.

**Known issue:** [scripts/analysis_workflow.py](scripts/analysis_workflow.py)
imports `from src import waterbody_postprocessing`, but that module imports
`from model_spec import ...`. That fails unless `src/` is on the path (for
example, `PYTHONPATH=src`).

The biophysical table in `configs/test.yml` still needs a `water_area` column
before the workflow will run.

## References

- Du, H., Song, X., Jiang, H., Kan, Z., Wang, Z., & Cai, Y. (2016). Research on
  the cooling island effects of water body: A case study of Shanghai, China.
  *Ecological Indicators*, 67, 31–38. doi:10.1016/j.ecolind.2016.02.040
- Kang, Z., Liu, H., Lu, Y., Yang, X., Zhou, X., An, J., Yan, D., Jin, X., &
  Shi, X. (2023). A novel approach to examining the optimal use of the cooling
  effect of water bodies in urban planning. *Building and Environment*, 243,
  110673. doi:10.1016/j.buildenv.2023.110673
- Wu, Z., & Zhang, Y. (2019). Water bodies' cooling effects on urban land
  daytime surface temperature. *Sustainability*, 11(3), 787.
  doi:10.3390/su11030787 (abstract only: up to 3.02 °C maximum cooling, reaching 800 m)
- Wu, J., et al. (2020). Seasonal variations and main influencing factors of
  the water cooling islands effect in Shenzhen. *Ecological Indicators*, 117,
  106699. doi:10.1016/j.ecolind.2020.106699 (abstract only)
- Yu, K., et al. (2020). Quantitative analysis of the interannual variation in
  the seasonal water cooling island (WCI) effect for urban areas. *Science of
  the Total Environment*, 727, 138750. doi:10.1016/j.scitotenv.2020.138750
  (abstract only)
- Jandaghian, Z., & Colombo, A. (2024). The role of water bodies in climate
  regulation. *Buildings*, 14(9), 2945. doi:10.3390/buildings14092945
  (abstract only)
- Not yet reviewed: Ghosh & Das (2018), doi:10.1007/s40808-018-0456-7; Hu et
  al. (2023), doi:10.1016/j.ecolind.2023.111200.
