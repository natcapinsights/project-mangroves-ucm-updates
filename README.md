# project-mangroves-ucm-updates (`convolution` branch)

Improvements to the InVEST Urban Cooling Model (UCM) that add a cooling
effect from water bodies, and replace the UCM's hard 2 ha green-area threshold
with a smooth one.

This branch tests a **simple approach to water**: it reuses the UCM's own
green-space method (spread with a convolution, then weight by the surrounding
area). The `main` branch uses a more detailed approach: distance from each
water body's edge, scaled by its area and shape. The
[comparison](#comparison-with-the-main-branch) below shows how the two fare
on the same tests.

The code runs the stock UCM (`natcap.invest` 3.17), then recomputes the heat
mitigation index (HM) and everything downstream of it. The stock outputs are
kept for comparison.

## Contents

| Path | What it is |
| --- | --- |
| [src/waterbody_postprocessing.py](src/waterbody_postprocessing.py) | `execute(args)` and `validate(args)`: runs the UCM, then the post-processing |
| [src/model_spec.py](src/model_spec.py) | InVEST `MODEL_SPEC` that extends the UCM spec with the new inputs and outputs |
| [scripts/analysis_workflow.py](scripts/analysis_workflow.py) | Singapore workflow: downloads data, prepares UCM inputs, calls `execute` |
| [configs/test.yml](configs/test.yml) | Workflow configuration, including the post-processing settings |

## Method

The post-processing recomputes HM from the UCM's own cooling capacity (`CC`).
It handles water exactly as the UCM handles green space, with a sigmoid
weight in place of the UCM's hard threshold for both. After HM is
recomputed, the rest of the UCM steps are rerun with UCM's own functions:
`T_air_nomix = T_ref + (1 - HM) * UHI_max`, air mixing to `T_air`, the
optional work-productivity and energy valuations, and `uhi_results`.

### Terms

"Source" shows whether a term comes from the stock UCM (its own
intermediates, used unchanged) or is new in this model.

| Term | Source | Range | Meaning |
| --- | --- | --- | --- |
| `CC` | UCM | 0–1 | The UCM's cooling capacity of each pixel (from shade, albedo and evapotranspiration) |
| `CC_park` | UCM | 0–1 | The UCM's cooling capacity of nearby green areas, spread with an exponential kernel |
| `A_green` | UCM | ha | Green area within `green_area_cooling_distance` of the pixel |
| `w_green` | **New** | 0–1 | **Green area weight**: how much of the green park effect a pixel receives, based on `A_green`. Replaces the UCM's hard 2 ha threshold |
| `water_cc` | **New** | 0–1 | `water_cooling_capacity` on water pixels, 0 elsewhere |
| `CC_water_park` | **New** | 0–1 | **Water park effect**: `water_cc` spread with the same exponential kernel the UCM uses for `CC_park`, over `water_area_cooling_distance` |
| `A_water` | **New** | ha | Water area within `water_area_cooling_distance` of the pixel |
| `w_water` | **New** | 0–1 | **Water area weight**: how much of the water park effect a pixel receives, based on `A_water` |
| `HM` | UCM, recomputed | 0–1 | Heat mitigation index. Same role as in the UCM, but calculated with the equation below instead of the UCM's |

### Equations

```text
w_x           = 1 / (1 + exp(-(A_x - threshold_x) / scale_x))        x = green, water
CC_water_park = exponential_kernel(water_cc, water_area_cooling_distance)
HM            = min(CC + w_green * max(CC_park - CC, 0)
                   + w_water * max(CC_water_park - CC, 0), 1)
```

The exponential kernel is the UCM's own (`convolve_2d_by_exponential`). It
sums to 1 and extends to 5 × the cooling distance, so `CC_water_park` is a
distance-weighted average of `water_cc` around each pixel.

### Green areas: a sigmoid instead of a threshold

In the stock UCM, a pixel takes `max(CC, CC_park)` if the green area within
`green_area_cooling_distance` is at least 2 ha, and `CC` otherwise. Here the
logistic weight `w_green` replaces the threshold. It is 0.5 at
`green_area_threshold_ha` and gets sharper as `green_area_sigmoid_scale_ha`
gets smaller. With a threshold of 2 ha and a very small scale, the result
matches the stock UCM, except at pixels whose green area is exactly 2 ha
(weight 0.5 rather than 1).

### Water areas: the same steps as green space

1. **Water pixels** come from a new `water_area` column (1/0) in the
   biophysical table, which works like `green_area`.
2. **Water park effect.** Water pixels get `water_cooling_capacity`, everything
   else 0, and this is spread with the UCM's exponential kernel over
   `water_area_cooling_distance`.
3. **Water area weight.** A sigmoid on the water area within the cooling
   distance, with its own threshold and scale.
4. **Compared with CC.** As for green space, water only adds the amount by
   which `CC_water_park` exceeds the pixel's own `CC`.

## Inputs

All `ucm.execute` arguments, plus:

| Argument | Default | Meaning |
| --- | --- | --- |
| `biophysical_table_path` | — | Must also have a `water_area` column (1 = water, 0 = not) |
| `green_area_threshold_ha` | 2 ha | Surrounding green area at which `w_green` = 0.5 |
| `green_area_sigmoid_scale_ha` | 0.5 ha | Logistic scale of `w_green`; smaller is sharper |
| `water_area_threshold_ha` | 0.03 ha | Surrounding water area at which `w_water` = 0.5 (between the zero-cooling areas of Kang et al. 2023 and Tan et al. 2021) |
| `water_area_sigmoid_scale_ha` | 0.5 ha | Logistic scale of `w_water`; smaller is sharper |
| `water_cooling_capacity` | 0.95 | Cooling capacity given to water pixels (0–1) |
| `water_area_cooling_distance` | 100 m | Exponential kernel distance for water, and the radius for `A_water` |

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
| `water_cc.tif` | `water_cc` |
| `cc_water_park.tif` | `CC_water_park` |
| `water_area_kernel.tif` | Kernel used to count water pixels within the cooling distance |
| `water_area_sum.tif` | Water pixel count within the cooling distance (`A_water` in pixels) |
| `water_area_weight.tif` | `w_water` |
| `green_area_weight.tif` | `w_green` |

## Model behaviour

These come from the same synthetic tests as the `main` branch: a 10 m grid
with ESA WorldCover table values, `uhi_max = 3 °C` and
`t_air_average_radius = 200 m`.

With no water and a very small green sigmoid scale, HM matches the stock UCM
(only the 2 pixels at exactly 2 ha differ).

**Single water bodies, defaults** (one lake on a 5 km urban grid). "Water
term" is the cooling added by this model at the first land pixel, before air
mixing. "Reach" is the distance at which cooling falls to 5% of its edge
value.

| Water body | Water term at edge | Reach before / after mixing | Edge cooling after mixing |
| --- | --- | --- | --- |
| 1 ha square | 0.08 °C | 60 / 620 m | 0.02 °C |
| 4 ha square | 0.44 | 140 / 650 m | 0.09 |
| 10 ha square | 0.76 | 170 / 660 m | 0.26 |
| 25 ha square | 1.01 | 190 / 650 m | 0.54 |
| 100 ha square | 1.15 | 200 / 650 m | 1.02 |
| 10 ha river (100 × 1000 m) | 0.22 | 100 / 600 m | 0.09 |
| 10 ha square, 200 m grass ring | 0.30 (0.78 with the grass) | 210 / 740 m | 0.39 |

**Landscape level** (Tan et al. 2021's method: random water or tree patches,
192 cells of 600 m). Change in mean cell temperature for +10% cover:

| Cover | Before mixing | After mixing | Ratio to trees (Tan et al.: 1.08) |
| --- | --- | --- | --- |
| Trees | −0.23 °C | −0.11 °C | 1.00 |
| Water, defaults | −0.20 °C | −0.10 °C | 0.89 |
| Water, `water_cooling_capacity` 0.5 | −0.10 °C | −0.05 °C | 0.43 |

### Why small water bodies add little

The UCM's exponential kernel sums to 1 and reaches out to 5 × the cooling
distance (500 m at 100 m). Near a small lake, water covers only a small share
of the kernel, so `CC_water_park` is a small fraction of
`water_cooling_capacity`, often barely above the urban `CC` (about 0.05).
`max(CC_water_park − CC, 0)` is then small. Next to vegetation (`CC` about
0.2), the gap is smaller still. A shorter distance concentrates the kernel
around the water, which is why the default was lowered from 300 m to 100 m.

### Water cooling distance

The other defaults held fixed (water threshold 0.03 ha, scale 0.5 ha,
`water_cooling_capacity` 0.95). Water term at the lake edge, before mixing;
landscape test with 128 cells:

| Distance | Water term at edge: 1 / 10 / 100 ha | 10 ÷ 1 ha | 10 ha lake in grass | Reach, 10 ha | Ratio to trees |
| --- | --- | --- | --- | --- | --- |
| 50 m | 0.29 / 0.72 / 0.76 °C | 2.5× | 0.40 °C | 110 m | 0.87 |
| 75 m | 0.15 / 0.80 / 1.02 | 5.3× | 0.38 | 150 m | 0.92 |
| **100 m (default)** | **0.08 / 0.76 / 1.15** | **9.5×** | **0.30** | **170 m** | **0.90** |
| 150 m | 0.00 / 0.52 / 1.17 | — | 0.04 | 210 m | 0.75 |
| 200 m | 0.00 / 0.34 / 1.08 | — | 0.00 | 220 m | 0.59 |
| 300 m | 0.00 / 0.13 / 0.85 | — | 0.00 | 200 m | 0.37 |

There is a trade-off, and no single distance matches all the literature:

- **Shorter distances** (50 m) give the closest area relationship (2.5× from
  1 to 10 ha, against 1.5–1.8×), but cooling levels off by about 10 ha and
  a 10 ha lake reaches only 110 m.
- **Longer distances** (150 m and up) give a longer reach, but small water
  bodies add nothing and the landscape ratio falls.
- **100 m** keeps the landscape ratio near Tan et al.'s (0.90 against 1.08)
  and a 170 m reach, with small water bodies still too weak.

### Water sigmoid scale

With the water threshold at its default of 0.03 ha, the water sigmoid scale
was swept at three distances (`water_cooling_capacity` 0.95):

| Distance | Water scale | Water term at edge: 1 / 10 / 100 ha | 10 ha lake in grass | Reach, 10 ha | Ratio to trees |
| --- | --- | --- | --- | --- | --- |
| 300 m | 0.01–0.5 ha | 0.00 / 0.13 / 0.85 °C | 0.00 °C | 200 m | 0.36–0.37 |
| 300 m | 2 ha | 0.00 / 0.13 / 0.85 | 0.00 | 190 m | 0.42 |
| 300 m | 10 ha | 0.00 / 0.09 / 0.68 | 0.00 | 190 m | 0.41 |
| 150 m | 0.01 ha | 0.00 / 0.52 / 1.17 | 0.04 | 150 m | 0.74 |
| 150 m | 0.5 ha | 0.00 / 0.52 / 1.17 | 0.04 | 210 m | 0.75 |
| 150 m | 2 ha | 0.00 / 0.44 / 0.99 | 0.03 | 210 m | 0.69 |
| 150 m | 10 ha | 0.00 / 0.30 / 0.68 | 0.02 | 230 m | 0.52 |
| 100 m | 0.01 ha | 0.10 / 0.80 / 1.21 | 0.31 | 100 m | 0.94 |
| 100 m | 0.5 ha | 0.08 / 0.76 / 1.15 | 0.30 | 170 m | 0.90 |
| 100 m | 2 ha | 0.06 / 0.54 / 0.82 | 0.21 | 180 m | 0.72 |
| 100 m | 10 ha | 0.05 / 0.43 / 0.65 | 0.17 | 190 m | 0.59 |

The scale has little effect. Values from 0.01 to 0.5 ha give nearly the same
result, and larger values only weaken the water effect, because with a
0.03 ha threshold almost every pixel near water already has a weight close
to 1. So the default stays at 0.5 ha.

## Comparison with the `main` branch

Both branches were run on the same synthetic data. `main` uses its defaults
(`water_cooling_capacity` 0.95, distance `180 + 60 ln(A)` m, `A_min` 0.03 ha).
This branch is shown with its defaults (100 m) and with 50 m, the distance
with the best area relationship.

| Test | Literature | `main` | `convolution`, 100 m (default) | `convolution`, 50 m |
| --- | --- | --- | --- | --- |
| Water cooling at a 1 ha lake edge (before mixing) | 0.85 °C (Tan, Oct.) to 2.2 °C (Kang) LST | 0.81 °C | 0.08 °C | 0.29 °C |
| 10 ha ÷ 1 ha edge cooling | 1.5× (Kang), 1.8× (Tan) | 1.8× | 9.5× | 2.5× |
| 100 ha ÷ 10 ha edge cooling | 1.3× (Kang), 1.5× (Tan, extrapolated) | 1.4× | 1.5× | 1.1× |
| Reach of a 10 ha lake (before mixing) | 200 m (Kang median), 320 m (Tan fit) | 330 m | 170 m | 110 m |
| Reach grows with area (Tan, Du) | Yes, log: 178 → 460 m for 1 → 100 ha (Tan) | 200 → 470 m | 60 → 200 m | — |
| Water ÷ tree cooling per +10% cover | 1.08 (Tan) | 1.14 | 0.89 | 0.87 |
| Water near vegetation (Du: vegetation strengthens) | Stronger | Stronger (+33%) | Weaker (0.30 vs 0.76 °C) | Weaker (0.40 vs 0.72 °C) |
| River vs square of the same area | Rivers cool less (Du, Sun & Chen) | Less after mixing; less before with the shape factor | Less (0.22 vs 0.76 °C) | — |
| Settings to calibrate | — | 1 strength, 2 distance, 2 area, 1 shape (each from a paper) | 4 interacting | 4 interacting |

**Summary.** The convolution approach is simpler (it reuses UCM code with no
water-body labelling or distance transform). With the 0.03 ha water threshold
and a 100 m distance it comes close to Tan et al.'s landscape-level result
(0.89 against 1.08) and makes rivers cool less than lakes. But it can't match
the per-water-body findings at the same time: at 100 m, small water bodies
cool far too little (cooling rises 9.5× from 1 to 10 ha, against 1.5–1.8×);
at 50 m the area relationship is close, but the reach is too short. Water
also always cools less next to vegetation, against Du et al. (2016). These
come from two parts of the design: a kernel that sums to 1 dilutes small
water bodies, and comparing with `CC` shrinks the effect wherever the pixel
already cools. The `main` branch's distance-from-edge approach avoids both.

## Limitations

- **Small water bodies.** See [Why small water bodies add little](#why-small-water-bodies-add-little).
- **Water next to vegetation.** Because the water term is compared with `CC`,
  water adds less to pixels that already have a high `CC`, against Du et
  al. (2016).
- **Distance trade-off.** No single `water_area_cooling_distance` matches
  both the area relationship and the reach in the literature. See
  [Water cooling distance](#water-cooling-distance).
- **Interacting settings.** Distance, threshold and scale all change both
  the strength and the area relationship, so they can't be set separately
  from the literature.
- **Air mixing.** The UCM's air-mixing step (`t_air_average_radius`)
  controls how far cooling reaches in `T_air`.
- **Surface vs air temperature.** The literature measures land surface
  temperature (LST), not air temperature, so its °C values are not directly
  comparable with UCM air temperatures. `T_air_nomix` (before air mixing) is
  the closest UCM output.
- **The 2 ha midpoint.** The green weight is 0.5 at exactly 2 ha, rather than
  the UCM's 1.

## Running

```python
import waterbody_postprocessing  # with src/ on the Python path

registry = waterbody_postprocessing.execute(ucm_args)  # UCM args plus the inputs above
problems = waterbody_postprocessing.validate(ucm_args)  # [] if valid
```

**Known issue on this branch:**

- [scripts/analysis_workflow.py](scripts/analysis_workflow.py) imports
  `from src import waterbody_postprocessing`, but that module imports
  `from model_spec import ...`. That fails unless `src/` is on the path (for
  example, `PYTHONPATH=src`). The `main` branch fixes this in its scripts.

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
