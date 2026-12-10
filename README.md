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
| [scripts/madisonwi.py](scripts/madisonwi.py) | Madison, WI workflow: downloads data, prepares UCM inputs, calls `execute` , compares to temperature data |
| [scripts/fairurbtemp.py](scripts/fairurbtemp.py) | FAIRUrbTemp workflow for 12 European cities: reads the station data, downloads data, prepares UCM inputs, calls `execute` per city and scenario (daytime: shade/albedo/ET cooling capacity; night-time: building intensity) |
| [scripts/validate_fairurbtemp.py](scripts/validate_fairurbtemp.py) | Scores the stock UCM and the extension against FAIRUrbTemp street-level air temperatures, per city, scenario and pooled |
| [configs/test.yml](configs/test.yml) | Workflow configuration, including the post-processing settings |
| [docs/validation_madisonwi.md](docs/validation_madisonwi.md) | Record of the Madison, WI validation: method and dataset adaptations |
| [docs/validation_fairurbtemp.md](docs/validation_fairurbtemp.md) | Record of the FAIRUrbTemp validation: method, per-city adaptations, data years, land cover alternatives |
| [docs/results_fairurbtemp.md](docs/results_fairurbtemp.md) | FAIRUrbTemp results: stock UCM vs water-body extension, per city and pooled |
| [configs/fairurbtemp.yml](configs/fairurbtemp.yml) | FAIRUrbTemp configuration: workspaces, day and night scenarios (UCM args, datasets, post-processing settings), validation settings and per-city time zones |

## Method

The post-processing recomputes the heat mitigation index (HM) from the UCM's
own cooling capacity (`CC`), adding a green-area weight and a water term.
After HM is recomputed, the rest of the UCM steps are rerun with UCM's own
functions: `T_air_nomix = T_ref + (1 - HM) * UHI_max`, air mixing to `T_air`,
the optional work-productivity and energy valuations, and `uhi_results`.

### Terms

"Source" shows whether a term comes from the stock UCM (its own
intermediates, used unchanged) or is new in this model.

| Term | Source | Range | Meaning |
| --- | --- | --- | --- |
| `CC` | UCM | 0–1 | The UCM's cooling capacity of each pixel (from shade, albedo and evapotranspiration) |
| `CC_park` | UCM | 0–1 | The UCM's cooling capacity of nearby green areas, spread with an exponential kernel |
| `A_green` | UCM | ha | Green area within `green_area_cooling_distance` of the pixel |
| `w_green` | **New** | 0–1 | **Green area weight**: how much of the green park effect a pixel receives, based on `A_green`. Replaces the UCM's hard 2 ha threshold |
| `d` | **New** | m | Distance from the pixel to the nearest water pixel (0 on water) |
| `A` | **New** | ha | Area of the water body that the nearest water pixel belongs to |
| `LSI` | **New** | ≥ 1 | Landscape shape index of that water body: `perimeter / (2√(π·A))`, 1 for a circle |
| `s(A)` | **New** | 0–1 | **Water area factor**: how strongly a water body cools, based on its area |
| `f(LSI)` | **New** | 0–1 | **Water shape factor** (optional): how strongly a water body cools, based on its shape |
| `D(A)` | **New** | m | **Water cooling distance**: how far a water body's cooling reaches, based on its area |
| `CC_water_park` | **New** | 0–1 | **Water park effect**: the HM that nearby water adds to a pixel, largest at the water edge |
| `HM` | UCM, recomputed | 0–1 | Heat mitigation index. Same role as in the UCM, but calculated with the equation below instead of the UCM's |

### Equations

```text
w_green       = 1 / (1 + exp(-(A_green - green_threshold) / green_scale))
s(A)          = clip(ln(A / A_min) / ln(A_sat / A_min), 0, 1)
f(LSI)        = LSI ** -shape_exponent
D(A)          = max(D_1 + k * ln(min(A, A_sat)), pixel size)
CC_water_park = water_cooling_capacity * s(A) * f(LSI) * 0.05 ** (d / D(A))
HM            = min(CC + w_green * max(CC_park - CC, 0) + CC_water_park, 1)
```

`0.05 ** (d / D)` is an exponential decay (`exp(−3.0·d/D)`) that falls to 5%
of its edge value at `d = D`.

### Green areas: a sigmoid instead of a threshold

In the stock UCM, a pixel takes `max(CC, CC_park)` if the green area within
`green_area_cooling_distance` is at least 2 ha, and `CC` otherwise. Here the
logistic weight `w_green` replaces the threshold. It is 0.5 at
`green_threshold = green_area_threshold_ha` and gets sharper as
`green_scale = green_area_sigmoid_scale_ha` gets smaller. With a threshold of
2 ha and a very small scale, the result matches the stock UCM, except at
pixels whose green area is exactly 2 ha (weight 0.5 rather than 1).

### Water areas

1. **Water bodies.** Water pixels come from a new `water_area` column (1/0)
   in the biophysical table, which works like `green_area`. Connected water
   pixels (including diagonals) form one water body, and each pixel takes the
   area `A` and shape `LSI` of the water body nearest to it.
2. **Strength grows with log area, `s(A)`.** 0 at `A_min = water_area_min_ha`,
   rising with `ln(A)` to 1 at `A_sat = water_area_saturation_ha`. Each
   doubling of area adds the same amount of cooling, so the gain per hectare
   falls as water bodies get larger.
3. **Reach grows with log area, `D(A)`.** `D_1 = water_area_cooling_distance`
   is the cooling distance of a 1 ha water body and
   `k = water_area_cooling_distance_slope` is the metres added per unit of
   `ln(A)`. Area is capped at `A_sat`, and the distance is at least one
   pixel. Set `k = 0` for one fixed distance.
4. **Optional shape factor, `f(LSI)`.** Complex shapes cool less strongly
   when `shape_exponent = water_shape_exponent` is above 0 (default 0, off).
   LSI is measured from pixel edges, so a rasterized square scores 1.13 and a
   rasterized circle 1.27 (large) to about 1.4 (a few pixels across).
5. **Added directly to HM.** The water term is added, not compared with CC,
   so water and nearby vegetation cool together.
   `water_cooling_capacity` is the HM added at the edge of a compact water
   body of at least `A_sat`.

## Inputs

All `ucm.execute` arguments, plus:

| Argument | Default | Meaning |
| --- | --- | --- |
| `biophysical_table_path` | — | Must also have a `water_area` column (1 = water, 0 = not) |
| `green_area_threshold_ha` | 2 ha | `green_threshold`: surrounding green area at which `w_green` = 0.5 |
| `green_area_sigmoid_scale_ha` | 0.5 ha | `green_scale`: logistic scale; smaller is sharper |
| `water_cooling_capacity` | 0.95 | HM added at the edge of a compact water body at least `A_sat` in area |
| `water_area_min_ha` | 0.03 ha | `A_min`: water body area with no effect |
| `water_area_saturation_ha` | 1000 ha | `A_sat`: area above which strength and distance stop growing |
| `water_area_cooling_distance` | 180 m | `D_1`: cooling distance (to 5% of the edge value) of a 1 ha water body |
| `water_area_cooling_distance_slope` | 60 m | `k`: metres added to the cooling distance per unit of `ln(A)`; 0 = fixed distance |
| `water_shape_exponent` | 0 | Exponent of `f(LSI)`; 0 = off, 0.66 matches Sun & Chen (2012) |

With the defaults:

| Water body area | 0.03 ha | 0.1 ha | 1 ha | 10 ha | 100 ha | ≥ 1000 ha |
| --- | --- | --- | --- | --- | --- | --- |
| `s(A)` | 0 | 0.12 | 0.34 | 0.56 | 0.78 | 1 |
| `D(A)` | 10 m (one pixel at 10 m) | 42 m | 180 m | 318 m | 456 m | 594 m |

With `water_shape_exponent = 0.66`, `f(LSI)` is 0.92 for a square, 0.68 at
LSI 1.81 (Sun & Chen's mean) and 0.48 at LSI 3.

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
| `water_body_labels.tif` | Water body number (1, 2, ...) of each water pixel; 0 elsewhere |
| `water_distance.tif` | `d`: distance (m) to the nearest water pixel |
| `water_body_area.tif` | `A`: area (ha) of the nearest water body |
| `water_area_factor.tif` | `s(A)` |
| `water_body_lsi.tif` | `LSI` of the nearest water body |
| `water_shape_factor.tif` | `f(LSI)`; 1 when turned off |
| `water_cooling_distance.tif` | `D(A)` (m) |
| `cc_water_park.tif` | `CC_water_park` |
| `green_area_weight.tif` | `w_green` |

The water rasters from `water_distance.tif` to `water_cooling_distance.tif`
are nodata for pixels more than 3 × the largest cooling distance from any
water (1.8 km with the defaults), where `CC_water_park` is 0 (see
[Computation](#computation)).

## Calibration from the literature

The water defaults come from Landsat-8 and ASTER land surface temperature
(LST) studies that report results for individual water bodies:

| Study | City, sample | Strength vs area | Distance vs area | Shape | Surroundings |
| --- | --- | --- | --- | --- | --- |
| Kang et al. (2023), Table A1 | Nanjing, 35 water bodies | `2.23 + 0.491 ln(A)` °C (r 0.70) | No relationship (r 0.12); median 200 m | — | — |
| Du et al. (2016), Table 2 | Shanghai, 18 lakes, 3 rivers | Lakes: +0.38 °C per `ln(A)` (not significant) | Lakes: grows with `ln(A)` (r 0.52); median 670 m | Complex shapes reach less far (ρ −0.77); lakes cool more than rivers | Vegetation strengthens (ρ +0.64), impervious weakens (ρ −0.60) |
| Tan et al. (2021) | Nanning, 19 water patches (0.14–10.8 ha) | `0.85 + 0.31 ln(A)` °C (R² 0.62) | `178 + 61 ln(A)` m (R² 0.78) | Not significant at patch level | Only dense built-up surroundings sampled |
| Sun & Chen (2012) | Beijing, 197 water bodies (1–26 ha) | Rises with area (β +0.42); gain per ha falls | Mostly steepest within 100 m (116 of 197) | Complex shapes cool less (β −0.37) | Built-up surroundings strengthen (β +0.26) |

How each default was set:

- **`A_min` = 0.03 ha.** The log fits reach zero at 0.011 ha (Kang) and
  0.065 ha (Tan). 0.03 ha lies between them on a log scale.
- **`D_1` = 180 m, `k` = 60 m.** From Tan's fit `178 + 61 ln(A)`. Du's lakes
  also show distance growing with area; Kang does not. Set `k = 0` for a
  fixed distance.
- **`water_cooling_capacity` = 0.95.** Tan et al. found that +10% water cover
  lowers mean LST by 0.42 °C, against 0.39 °C for +10% tree cover (a ratio of
  1.08, in 600 m grid cells). The model reproduces this ratio at 0.95 (see
  below). Because it is a ratio between water and trees, it doesn't depend on
  `uhi_max` or on surface vs air temperature.
- **`water_shape_exponent` = 0 (0.66 suggested if used).** In Sun & Chen's
  regression, a 1% rise in LSI lowers cooling intensity by about 0.66% at
  their mean (LSI 1.81), so an exponent of 0.66 matches it. Tan found no
  patch-level shape effect, so it is off by default.
- **`A_sat` = 1000 ha.** No study shows strength levelling off within its
  sample. Tan's "threshold value of efficiency" (0.31 ha) is not a
  saturation point: it is where their fitted curve's slope equals 1 °C per
  ha, which for `b·ln(A)` is always `A = b`.
- **Water added directly to HM.** Du found that vegetation around water
  strengthens cooling, and Sun & Chen that built-up surroundings do. The
  model adds the same cooling whatever the surroundings, so it sits between
  the two.

Notes on the sources:

- Du et al.'s Table 2 labels water area in km², but the values only make
  sense in ha (lakes were chosen as "larger than 1 ha"). They are read as ha.
- Sun & Chen's cooling intensity is a gradient (°C per 100 m), not a
  temperature difference, and their Table 2 coefficients are in °C per km.
- All four studies measure **LST**, not air temperature, so their °C values
  are not directly comparable with UCM air temperatures. `T_air_nomix`
  (before air mixing) is the closest UCM output.

## Model behaviour

These come from synthetic tests on a 10 m grid with ESA WorldCover table
values, `uhi_max = 3 °C` and `t_air_average_radius = 200 m`, using the
defaults above.

**Single water bodies** (one lake on a 5 km urban grid). "Reach" is the
distance at which cooling falls to 5% of its edge value.

| Water body | Edge cooling, before mixing | Reach, before / after mixing | Edge cooling, after mixing |
| --- | --- | --- | --- |
| 1 ha square | 0.81 °C | 200 / 690 m | 0.13 °C |
| 4 ha square | 1.19 | 280 / 730 m | 0.37 |
| 10 ha square | 1.45 | 330 / 750 m | 0.66 |
| 25 ha square | 1.70 | 390 / 760 m | 1.03 |
| 100 ha square | 2.08 | 470 / 810 m | 1.62 |
| 10 ha river (100 × 1000 m) | 1.45 | 330 / 730 m | 0.47 |
| 10 ha river, shape exponent 0.66 | 0.93 | 330 / 730 m | 0.31 |
| 10 ha square, 200 m grass ring | 1.94 | 300 / — | 0.86 |

**Landscape level** (Tan et al.'s method: random water or tree patches,
192 cells of 600 m). Change in mean cell temperature for +10% cover:

| Cover | Before mixing | After mixing |
| --- | --- | --- |
| Trees | −0.23 °C | −0.11 °C |
| Water, stock UCM | −0.05 °C | −0.02 °C |
| Water, this model | −0.26 °C | −0.12 °C |
| Water / trees ratio (Tan et al.: 1.08) | 1.14 | 1.05 |

How this compares with the literature:

| Finding | Model |
| --- | --- |
| Strength grows with log area (Kang, Tan, Du) | ✓ Edge cooling rises 1.8× from 1 to 10 ha (Tan 1.8×, Kang 1.5×) |
| Distance grows with log area (Tan, Du lakes) | ✓ 200 → 470 m before mixing, following Tan's fit (178 → 460 m) |
| Steepest cooling right at the edge (Sun & Chen) | ✓ Exponential decay is steepest at the edge |
| Water cools about as much as trees per unit cover, slightly more (Tan) | ✓ Ratio 1.14 before mixing and 1.05 after, against 1.08 |
| Complex shapes cool less (Sun & Chen, Du) | ✓ With the shape factor; also after air mixing without it |
| Vegetation around water strengthens cooling (Du) | ✓ A grass ring raises edge cooling by a third |
| Built-up surroundings strengthen cooling (Sun & Chen) | ✗ Not represented (the studies disagree on surroundings) |
| Vegetation lengthens cooling distance (Du) | ✗ The model has no wind or circulation mechanism |
| Absolute intensity: 0.9 °C mean (Tan, October) to 2.2–4.5 °C (Kang) | Set by `uhi_max`: edge cooling before mixing is about `uhi_max × water_cooling_capacity × s(A) × f(LSI)` |

With no water and a very small green sigmoid scale, HM matches the stock UCM.

## Computation

The water step is processed in blocks from `pygeoprocessing.iterblocks`, so
its memory use does not grow with the raster size. Each block holds about
2048 × 2048 pixels (`largest_block`); iterblocks widens the raster's own
blocks first, so blocks are usually strips the full width of the raster (up to
16,384 pixels wide):

1. **Labelling.** Each block's water bodies are labelled separately, then
   bodies that touch across a block edge (including diagonally) are joined.
   Each body's area and perimeter are added up across blocks, so a lake that
   spans several blocks gets one area and one LSI.
2. **Distance.** Each block is read with a halo of 3 × the largest possible
   cooling distance, `D(A_sat)` (179 pixels at 10 m with the defaults). For
   every pixel whose nearest water is within the halo, the result is the
   same as a whole-raster calculation. Beyond it, `CC_water_park` is 0.

Working arrays are 32-bit, and the shape factor is only calculated when it
is turned on.

Timings on an Apple M1 Max, water step only (synthetic landscapes with 8%
water):

| Raster size | Time | Memory above baseline |
| --- | --- | --- |
| 16M px (≈ Singapore at 10 m) | 6 s | 0.8 GB |
| 49M px | 20 s | 0.8 GB |
| 100M px | 44 s | 0.7 GB |

The earlier whole-raster version took 4.5 GB at 49M pixels (about 100 bytes
per pixel), so it would have needed about 9 GB at 100M pixels. The block-wise
version is about 40% slower in this step, because the halos overlap, but
the whole run takes about the same time (45 s for Singapore's size, of
which 27 s is the stock UCM). A larger `_WATER_BLOCK_PIXELS` in
[src/waterbody_postprocessing.py](src/waterbody_postprocessing.py) gives
taller blocks and less overlap, at the cost of more memory per block.

## Limitations

- **Air mixing.** The UCM's air-mixing step (`t_air_average_radius`)
  controls how far cooling reaches in `T_air`, and dilutes small water
  bodies far more than large ones. From 1 to 100 ha, edge cooling grows 12×
  after mixing, against about 2–3× in the literature. If `T_air` should keep
  the literature's area relationship, try a smaller mixing radius.
- **Nearest water body only.** Each pixel is affected only by the water body
  nearest to it, so a small pond can hide a larger lake slightly farther away.
- **Cut-off distance.** Water cooling is set to 0 beyond 3 × the largest
  cooling distance (1.8 km with the defaults), where it would be below
  about 0.01% of its edge value.
- **No time variation.** The literature reports strong seasonal differences
  (summer strongest; Wu et al. 2020, Yu et al. 2020). To model seasons, run
  each one separately with its own `t_ref`, `uhi_max`, ET0 and water settings.
- **Surface vs air temperature.** Calibrating against LST studies requires a
  choice about how to convert LST differences to air-temperature differences.
- **The 2 ha midpoint.** The green weight is 0.5 at exactly 2 ha, rather than
  the UCM's 1.
- **Calibration depends on the biophysical table.** The 0.95 water cooling
  capacity was fitted against the tree row of the ESA WorldCover table
  (shade 1, kc 1). A different tree row would need a different value.

## Running

```python
import waterbody_postprocessing  # with src/ on the Python path

registry = waterbody_postprocessing.execute(ucm_args)  # UCM args plus the inputs above
problems = waterbody_postprocessing.validate(ucm_args)  # [] if valid
```

Validation rejects values outside each input's range, but skips 0 values.
`execute` raises an error for a water cooling distance of 0. A distance slope
or shape exponent of 0 is valid and turns that feature off.

`src/` is not a package: its modules import each other by name (for example,
`from model_spec import ...`). The scripts in `scripts/` add `src/` to the
Python path themselves, so they run from any working directory.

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
- Sun, R., & Chen, L. (2012). How can urban water bodies be designed for
  climate adaptation? *Landscape and Urban Planning*, 105, 27–33.
  doi:10.1016/j.landurbplan.2011.11.018
- Tan, X., Sun, X., Huang, C., Yuan, Y., & Hou, D. (2021). Comparison of
  cooling effect between green space and water body. *Sustainable Cities and
  Society*, 67, 102711. doi:10.1016/j.scs.2021.102711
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
