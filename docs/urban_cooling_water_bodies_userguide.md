# Urban Cooling with Water Bodies

*An extension of the InVEST Urban Cooling Model (natcap.invest 3.17). Model id: `ucm_sigmoid_water`.*

## Summary

Urban water bodies (lakes, ponds, rivers and canals) lower air temperatures in the neighbourhoods around them. The stock InVEST Urban Cooling Model (UCM) only counts water's own cooling capacity: its albedo and evapotranspiration. It gives no cooling to the land around a water body. This extension adds that effect. Each water body adds to the heat mitigation index of nearby pixels, with a strength and reach that both grow with the logarithm of its area and that decay with distance from its edge. The extension also replaces the UCM's hard 2 ha threshold for green areas with a smooth (sigmoid) weight. Outputs are the same as the UCM's: a heat mitigation index, air temperature with and without air mixing, and the optional energy and work-productivity valuations. They are written next to the stock UCM outputs so the two can be compared.

## Introduction

Urban heat islands raise air temperatures in cities relative to their rural surroundings, with consequences for health, energy use and labour productivity. Green infrastructure is the best-studied mitigation, and the UCM represents it through shade, albedo, evapotranspiration and the "park effect" of large green areas. Water bodies ("blue space") also cool their surroundings. Remote-sensing studies of individual water bodies find that cooling intensity and cooling distance both increase with the logarithm of water body area (Tan et al. 2021; Kang et al. 2023; Du et al. 2016), and that cooling is strongest right at the water's edge (Sun & Chen 2012). At the landscape level, Tan et al. (2021) found that adding water cover lowers mean land surface temperature about as much as adding the same cover of trees, and slightly more (a ratio of 1.08).

In the stock UCM, a water pixel has a cooling capacity from its biophysical-table values, but it is not a green area, so it has no park effect on its neighbours. In a test landscape, +10% water cover lowers mean temperature by only about a fifth as much as +10% tree cover. This extension gives water bodies a park-like effect calibrated against these studies.

## The Model

The extension runs the stock UCM first, then recomputes the heat mitigation index (HM) from the UCM's own intermediates (cooling capacity, park cooling capacity and green area). It reruns every step downstream of HM with the UCM's own functions. The stock outputs are kept unchanged; recomputed copies go to a `postprocessing` folder in the workspace.

### How It Works

#### Cooling Capacity Index

The cooling capacity index (CC) is calculated exactly as in the UCM. With the *factors* method (the default, for daytime), it is a weighted combination of shade, albedo and an evapotranspiration index:

$$CC_i = 0.6 \cdot shade_i + 0.2 \cdot albedo_i + 0.2 \cdot ETI_i \tag{1}$$

where

$$ETI_i = \frac{K_{c,i} \cdot ET_{0,i}}{ET_{max}} \tag{2}$$

The weights 0.6, 0.2 and 0.2 are defaults and can be changed with the UCM's weight parameters. With the *intensity* method (for night-time), CC is based on building intensity:

$$CC_i = 1 - building\_intensity_i \tag{3}$$

See the InVEST Urban Cooling user guide for the definitions of these terms.

#### Park Effect of Large Green Areas

As in the UCM, the cooling capacity of green areas is spread to nearby pixels with an exponential kernel:

$$CC_{park,i} = \sum_{j \in d_{cool}} g_j \cdot CC_j \cdot e^{-d(i,j)/d_{cool}} \tag{4}$$

where

- $g_j$ is 1 if pixel $j$ is a green area (the `green_area` column) and 0 otherwise,
- $d(i,j)$ is the distance between pixels $i$ and $j$ (m),
- $d_{cool}$ is the green area maximum cooling distance (m).

The green area within $d_{cool}$ of pixel $i$, in hectares, is

$$A_{green,i} = \frac{\Delta x^2}{10\,000} \sum_{j \in d_{cool}} g_j \tag{5}$$

where $\Delta x$ is the pixel size (m).

In the stock UCM, a pixel receives the park effect, $\max(CC_i, CC_{park,i})$, only if $A_{green,i}$ is at least 2 ha. This extension replaces that step with a logistic weight:

$$w_{green,i} = \frac{1}{1 + \exp\left(-\dfrac{A_{green,i} - A_{thr}}{s_{green}}\right)} \tag{6}$$

where

- $A_{thr}$ is the green area threshold (ha), at which the weight is 0.5 (default 2 ha),
- $s_{green}$ is the sigmoid scale (ha); smaller values give a sharper transition (default 0.5 ha).

As $s_{green}$ approaches 0, the weight becomes the UCM's step, except for pixels with exactly 2 ha of green area, which receive a weight of 0.5 rather than 1.

#### Water Bodies

Water pixels are identified from a new `water_area` column in the biophysical table (1 = water, 0 = not water). Water pixels that touch, including diagonally, form one water body. For each water body $b$, the model calculates its area $A_b$ (ha) and its landscape shape index:

$$LSI_b = \frac{P_b}{2\sqrt{\pi A_b}} \tag{7}$$

where $P_b$ is the length of the water body's pixel edges that border non-water pixels, nodata or the raster edge (m), and $A_b$ is in m² in this equation. LSI is 1 for a circle and larger for more complex shapes. Because it is measured from pixel edges, a rasterized square scores 1.13 and a rasterized circle 1.27 (large circles) to about 1.4 (circles a few pixels across).

For each pixel $i$, $d_i$ is the distance (m) between pixel centres to the nearest water pixel: 0 on water, and one pixel width for the first land pixel. The pixel then takes the area $A$ and shape index $LSI$ of the water body that its nearest water pixel belongs to.

#### Water Area Factor

The strength of a water body's cooling grows with the logarithm of its area, from 0 at a minimum area to 1 at a saturation area:

$$s(A) = \text{clip}\left(\frac{\ln(A / A_{min})}{\ln(A_{sat} / A_{min})},\; 0,\; 1\right) \tag{8}$$

where

- $A_{min}$ is the water body area with no cooling effect (default 0.03 ha),
- $A_{sat}$ is the area above which cooling stops growing (default 1000 ha).

Each doubling of area adds the same amount of cooling, so the gain per hectare falls as water bodies get larger.

#### Water Cooling Distance

The distance over which a water body cools also grows with the logarithm of its area:

$$D(A) = \max\big(D_1 + k \cdot \ln(\min(A, A_{sat})),\; \Delta x\big) \tag{9}$$

where

- $D_1$ is the cooling distance of a 1 ha water body (default 180 m),
- $k$ is the distance added per unit of $\ln A$ (default 60 m). Set $k = 0$ for one fixed distance for every water body,
- $A$ is in hectares, and $D$ is at least one pixel width $\Delta x$.

$D$ is the distance from the water edge at which the effect has decayed to 5% of its edge value.

#### Water Shape Factor (optional)

Water bodies with complex shapes can be made to cool less strongly:

$$f(LSI) = LSI^{-\beta} \tag{10}$$

where $\beta$ is the water shape exponent (default 0, which turns the factor off).

#### Water Park Effect

The heat mitigation that nearby water adds to pixel $i$ is largest at the water edge and decays exponentially with distance:

$$CC_{water,i} = C_w \cdot s(A) \cdot f(LSI) \cdot 0.05^{\,d_i / D(A)} \tag{11}$$

The term $0.05^{\,d/D}$ is the same as $e^{-3.0\,d/D}$. $C_w$ is the water cooling capacity: the HM added at the edge of a compact water body at least $A_{sat}$ in area (default 0.95). A negative $C_w$ makes water warm its surroundings, as it does at night when water releases the heat it stored by day.

Beyond $3 \cdot D(A_{sat})$ from any water (1.8 km with the defaults), $CC_{water}$ is set to 0. There it would be below about 0.01% of its edge value.

![Curves of the green area weight, water area factor, water cooling distance, water shape factor and water park effect, with each parameter's effect marked](figures/ucm_water_parameter_curves.png)

*Figure 1. How each parameter shapes the curves of equations (6) and (8)–(11). (a) The green area weight is 0.5 at $A_{thr}$, which sets the curve's position; $s_{green}$ sets how wide the transition is, and the stock UCM's 2 ha step is its sharp limit. (b) The water area factor is 0 at $A_{min}$, 1 at $A_{sat}$, and rises linearly in $\ln A$ between them. (c) The cooling distance is $D_1$ at 1 ha, grows by $k$ per unit of $\ln A$, stops growing at $A_{sat}$ and never falls below one pixel; $k = 0$ gives a fixed distance. (d) The shape factor falls with LSI, faster for larger $\beta$. (e) The water park effect starts at $C_w \cdot s(A) \cdot f(LSI)$ at the water's edge, so area and shape set its height, and decays to 5% of that value at $d = D(A)$ (dots), so area sets its reach. The dashed curve is a 10 ha river with the shape factor on: it starts lower than a compact 10 ha lake but reaches as far. Defaults throughout unless shown.*

#### Heat Mitigation Index

The heat mitigation index combines the pixel's own cooling capacity, the weighted uplift from nearby green areas, and the water park effect:

$$HM_i = \min\Big(CC_i + w_{green,i} \cdot \max\big(CC_{park,i} - CC_i,\; 0\big) + CC_{water,i},\; 1\Big) \tag{12}$$

The water term is added rather than compared with CC, so water and nearby vegetation cool together. HM is capped at 1 but not floored at 0: with a negative $C_w$, HM can fall below 0 near water, so that built-up pixels (CC near 0) can also warm.

With no water areas, $A_{thr} = 2$ ha and $s_{green} \to 0$, equation (12) gives the same HM as the stock UCM, except at pixels with exactly 2 ha of green area.

#### Air Temperature Estimates

Air temperature without mixing is calculated from HM as in the UCM:

$$T_{air,nomix,i} = T_{ref} + (1 - HM_i) \cdot UHI_{max} \tag{13}$$

where $T_{ref}$ is the rural reference temperature (°C) and $UHI_{max}$ is the magnitude of the urban heat island effect (°C). Air temperature with mixing, $T_{air,i}$, is the average of $T_{air,nomix}$ weighted with an exponential decay kernel, as in the UCM. The kernel's expected distance is the air blending distance, and it extends to 5 times that distance. Where HM is below 0, $T_{air,nomix}$ is above $T_{ref} + UHI_{max}$.

#### Value of Heat Reduction Service

The optional energy-savings and work-productivity valuations are calculated from the new $T_{air}$ with the UCM's own functions, unchanged. See the InVEST Urban Cooling user guide for their equations.

## Limitations and Simplifications

**Air mixing.** The UCM's air blending distance controls how far cooling reaches in $T_{air}$, and it dilutes small water bodies far more than large ones. From 1 to 100 ha, edge cooling grows 12 times after mixing, against about 2–3 times in the literature. If $T_{air}$ should keep the literature's area relationship, use a smaller blending distance.

**Nearest water body only.** Each pixel is affected only by the water body nearest to it, so a small pond can hide a larger lake slightly farther away.

**Surroundings.** A water body adds the same cooling whatever surrounds it. The literature disagrees here: Du et al. (2016) found that vegetation around water strengthens its cooling, while Sun & Chen (2012) found that built-up surroundings do. Because the water term is added to HM, vegetation next to water still adds its own cooling. The model has no wind or circulation, so vegetation does not lengthen the cooling distance as Du et al. observed.

**No time variation.** The model gives one temperature map. Cooling by water is strongest in summer and changes sign at night. To model seasons or day and night, run each separately with its own $T_{ref}$, $UHI_{max}$, ET0, cooling capacity method and water settings.

**Surface versus air temperature.** The defaults were calibrated against land surface temperature (LST) studies. Their °C values are not air temperatures and compare most closely with $T_{air,nomix}$ (before air mixing).

**The 2 ha midpoint.** The green weight is 0.5 at exactly 2 ha, rather than the UCM's 1.

**Dependence on the biophysical table.** The default $C_w$ of 0.95 was fitted against the tree row of the ESA WorldCover biophysical table (shade 1, Kc 1). A different tree row would need a different value.

## Data Needs

The extension takes every input of the InVEST Urban Cooling model. Only the inputs that are new or changed are described in detail below; see the InVEST Urban Cooling user guide for the rest.

- **Workspace** (directory, *required*): Folder where model outputs are written. The stock UCM outputs go here, and the recomputed outputs go to its `postprocessing` subfolder.
- **File Suffix** (text, *optional*): Suffix added to all output file names.
- **Land Use / Land Cover** (raster, *required*): Map of LULC codes. All values must have a row in the biophysical table. The pixel size sets the resolution of the water calculations; a 10 m map (such as ESA WorldCover) resolves small water bodies.
- **Reference Evapotranspiration** (raster, units: mm, *required*): As in the UCM.
- **Area of Interest** (vector, polygon, *required*): As in the UCM.
- **Biophysical Table** (CSV, *required*): As in the UCM, plus a `water_area` column.
  - `lucode` (integer, *required*): LULC code, matching the LULC raster.
  - `kc` (number, *required*): Crop coefficient.
  - `green_area` (1/0, *required*): 1 if the class is a green area, 0 if not.
  - `water_area` (1/0, *required*): **New.** 1 if the class is a water area, 0 if not. It works like `green_area`. A class flagged in both columns receives both effects.
  - `shade` (ratio, *conditionally required*): Required if the cooling capacity method is *factors*.
  - `albedo` (ratio, *conditionally required*): Required if the cooling capacity method is *factors*.
  - `building_intensity` (ratio, *conditionally required*): Required if the cooling capacity method is *intensity*.
- **Green Area Cooling Distance** (number, units: m, *required*): As in the UCM ($d_{cool}$).
- **Air Blending Distance** (number, units: m, *required*): As in the UCM.
- **Reference Air Temperature** (number, units: °C, *required*): As in the UCM ($T_{ref}$).
- **UHI Effect** (number, units: °C, *required*): As in the UCM ($UHI_{max}$).
- **Cooling Capacity Calculation Method** (option, *required*): *factors* or *intensity*, as in the UCM.
- **Shade, Albedo and ETI Weights** (number, *optional*): As in the UCM.
- **Run Energy Savings Valuation**, **Run Work Productivity Valuation**, **Building Footprints**, **Energy Consumption Table**, **Average Relative Humidity**: As in the UCM.
- **Green Area Threshold** (number, units: ha, *optional*): Green area within the green cooling distance at which the green weight is 0.5 ($A_{thr}$). Must be ≥ 0. Default: 2.
- **Green Area Sigmoid Scale** (number, units: ha, *optional*): Logistic scale of the green weight ($s_{green}$). Smaller values give a sharper transition. Must be > 0. Default: 0.5.
- **Water Cooling Capacity** (number, unitless, *optional*): HM added at the edge of a compact water body at least the saturation area in size ($C_w$). A negative value makes water warm its surroundings. Default: 0.95.
- **Minimum Water Body Area** (number, units: ha, *optional*): Water body area with no cooling effect ($A_{min}$). Must be > 0. Default: 0.03.
- **Water Area Saturation** (number, units: ha, *optional*): Area at and above which cooling strength and distance stop growing ($A_{sat}$). Must be greater than the minimum water body area. Default: 1000.
- **Water Cooling Distance** (number, units: m, *optional*): Cooling distance of a 1 ha water body ($D_1$): the distance from the water edge at which its effect has decayed to 5% of its edge value. Must be > 0. Default: 180.
- **Water Cooling Distance Slope** (number, units: m, *optional*): Metres added to the cooling distance per unit of ln(area in ha) ($k$). 0 gives one fixed distance for every water body. Must be ≥ 0. Default: 60.
- **Water Shape Exponent** (number, unitless, *optional*): Exponent $\beta$ of the shape factor $LSI^{-\beta}$. 0 turns the shape factor off. Must be ≥ 0. Default: 0.

Validation rejects values outside each input's range, but skips values of 0. The model raises an error for a water cooling distance of 0.

## Interpreting Results

The stock UCM outputs are written where the UCM writes them and are not changed. They are documented in the InVEST Urban Cooling user guide.

**Recomputed outputs**, in `postprocessing/`, with the same layout and file names as the UCM's:

- **hm_[Suffix].tif**: Heat mitigation index (equation 12). Usually 0–1; below 0 near water when the water cooling capacity is negative.
- **uhi_results_[Suffix].shp**: Copy of the AOI with average values recalculated from the new outputs.
  - `avg_cc`: Average cooling capacity.
  - `avg_tmp_v`: Average air temperature (°C).
  - `avg_tmp_an`: Average temperature anomaly (°C).
  - `avd_eng_cn`: Avoided energy consumption (if energy valuation is run).
  - `avg_wbgt_v`: Average wet bulb globe temperature (if work-productivity valuation is run).
  - `avg_ltls_v`, `avg_hvls_v`: Average light and heavy work productivity loss (if work-productivity valuation is run).
- **buildings_with_stats_[Suffix].shp**: Building footprints with energy savings and mean air temperature (if energy valuation is run).
- **intermediate/T_air_nomix_[Suffix].tif**: Air temperature before air mixing (°C, equation 13). Closest to the land surface temperature studies the defaults were calibrated against.
- **intermediate/T_air_[Suffix].tif**: Air temperature after air mixing (°C).
- **intermediate/wbgt_[Suffix].tif**, **intermediate/light_work_loss_percent_[Suffix].tif**, **intermediate/heavy_work_loss_percent_[Suffix].tif**: Work-productivity outputs (if work-productivity valuation is run).

**New intermediate outputs**, in `postprocessing/intermediate/`:

- **cc_water_park_[Suffix].tif**: Heat mitigation added by nearby water ($CC_{water}$, equation 11).
- **green_area_weight_[Suffix].tif**: Sigmoid weight of the green park effect ($w_{green}$, equation 6).
- **water_area_[Suffix].tif**: Water pixels, from the `water_area` column.
- **water_area_factor_[Suffix].tif**: Area factor $s(A)$ of the nearest water body (equation 8).
- **water_body_area_[Suffix].tif**: Area $A$ (ha) of the nearest water body.
- **water_body_labels_[Suffix].tif**: Water body number (1, 2, ...) of each water pixel; 0 on other pixels.
- **water_body_lsi_[Suffix].tif**: Landscape shape index of the nearest water body (equation 7).
- **water_cooling_distance_[Suffix].tif**: Cooling distance $D(A)$ (m) of the nearest water body (equation 9).
- **water_distance_[Suffix].tif**: Distance $d$ (m) to the nearest water pixel; 0 on water.
- **water_shape_factor_[Suffix].tif**: Shape factor $f(LSI)$ of the nearest water body (equation 10); 1 when the factor is turned off.

The water rasters from `water_distance` to `water_cooling_distance` are nodata for pixels more than 3 times the largest cooling distance from any water, where $CC_{water}$ is 0.

To see the effect of water, compare `postprocessing/hm_[Suffix].tif` or `postprocessing/intermediate/T_air_nomix_[Suffix].tif` with the stock UCM file of the same name.

## Appendix: Data Sources and Guidance for Parameter Selection

### Water Area

For the ESA WorldCover biophysical table, set `water_area = 1` at least for class 80 (permanent water bodies). Classes 90 (herbaceous wetland) and 95 (mangroves) can also be included. Decide whether such classes should be green areas, water areas or both: a class flagged in both columns receives both the green and the water park effects.

### Water Cooling Capacity

The default of 0.95 reproduces Tan et al.'s (2021) landscape-level result. In Nanning, +10% water cover lowered mean land surface temperature by 0.42 °C, against 0.39 °C for +10% tree cover, a ratio of 1.08. In synthetic tests (192 cells of 600 m, ESA WorldCover table), the model gives a ratio of 1.14 before air mixing and 1.05 after. Because it is a ratio between water and trees, this calibration does not depend on $UHI_{max}$ or on surface versus air temperature. It does depend on the tree row of the biophysical table.

At the edge of a water body, cooling before air mixing is about $UHI_{max} \cdot C_w \cdot s(A) \cdot f(LSI)$ (°C). For night-time runs with the *intensity* method, use a negative value. In a validation against 12 European cities (below), −0.1 improved the night-time temperature pattern but was too weak; −0.3 to −0.5 is suggested for testing.

### Minimum and Saturation Areas

The default minimum area of 0.03 ha lies, on a log scale, between the areas at which published log-area fits reach zero cooling: 0.011 ha (Kang et al. 2023) and 0.065 ha (Tan et al. 2021). No study shows cooling levelling off within its sample, so the saturation area is set high, at 1000 ha. Tan et al.'s "threshold value of efficiency" is not a saturation point: for a fit $b \ln A$, the slope equals 1 °C per ha at $A = b$ for any data.

With the defaults:

| Water body area | 0.03 ha | 0.1 ha | 1 ha | 10 ha | 100 ha | ≥ 1000 ha |
| --- | --- | --- | --- | --- | --- | --- |
| $s(A)$ | 0 | 0.12 | 0.34 | 0.56 | 0.78 | 1 |
| $D(A)$ | one pixel | 42 m | 180 m | 318 m | 456 m | 594 m |

### Water Cooling Distance and Slope

The defaults, 180 m and 60 m, come from Tan et al.'s (2021) fit of cooling distance against water body area in Nanning, $178 + 61 \ln A$ m ($R^2$ = 0.78). Du et al. (2016) also found cooling distance growing with area for lakes in Shanghai. Kang et al. (2023) found no relationship in Nanjing (median 200 m); to follow them, set the slope to 0 and the distance to about 200 m.

### Water Shape Exponent

Sun & Chen (2012) found that more complex water bodies cool less in Beijing. At their mean LSI of 1.81, a 1% rise in LSI lowers cooling intensity by about 0.66%, so an exponent of 0.66 matches their regression. Tan et al. (2021) found no shape effect at the level of individual water patches, so the factor is off by default. With 0.66, $f(LSI)$ is 0.92 for a square, 0.68 at LSI 1.81 and 0.48 at LSI 3.

### Green Area Threshold and Sigmoid Scale

The default threshold of 2 ha keeps the UCM's assumption. The scale of 0.5 ha spreads the transition over roughly 1–3 ha. Use a very small scale (for example 0.01 ha) to reproduce the stock UCM's step.

### Validation

The extension has been compared with summer street-level air temperatures in 12 European cities from the FAIRUrbTemp dataset (Amini et al. 2026; 682 stations). The test is spatial: whether the stations the model makes warmer are actually warmer, scored with Pearson's r on anomalies from each city's mean.

| Set-up | Water term | Day r | Night r | All hours r |
| --- | --- | ---: | ---: | ---: |
| Day (*factors* method) | none (stock UCM) | 0.18 | 0.63 | 0.62 |
| Day (*factors* method) | cooling, $C_w$ = 0.95 | **0.25** | 0.50 | 0.55 |
| Night (*intensity* method) | none (stock UCM) | 0.24 | 0.74 | 0.70 |
| Night (*intensity* method) | warming, $C_w$ = −0.1 | 0.24 | **0.76** | **0.71** |

Water cooling improved the daytime pattern (change in r +0.06, 95% CI +0.02 to +0.12), and night-time water warming improved the night-time pattern (+0.013, CI +0.009 to +0.018). Use the daytime set-up with water cooling for daytime maps, and the night-time set-up with water warming for night-time and daily-mean patterns. A comparison against the Madison, Wisconsin sensor network (Schatz et al.) has been set up but not yet run.

## FAQs

- **Does the extension change the stock UCM outputs?**

  > No. The stock UCM runs first and its outputs are kept. The recomputed outputs go to the `postprocessing` folder.

- **How do I reproduce the stock UCM?**

  > Set `water_area` to 0 for every class, keep the green area threshold at 2 ha and use a very small sigmoid scale. HM then matches the stock UCM except at pixels with exactly 2 ha of green area.

- **Why do small ponds have little effect on T_air?**

  > Air mixing averages temperature over the air blending distance, which dilutes the narrow cooling zone of a small water body much more than that of a large lake. Look at `T_air_nomix` to see the cooling before mixing, or use a smaller blending distance.

- **How do I model night-time conditions?**

  > Run the model separately with the *intensity* cooling capacity method, a night-time $UHI_{max}$ and a negative water cooling capacity, so that water warms its surroundings.

- **Why is the water cooling distance at least one pixel?**

  > Equation (9) can give very short or negative distances for water bodies much smaller than 1 ha. The one-pixel minimum keeps the decay in equation (11) defined; such water bodies have a small area factor anyway.

- **How large a raster can the model handle?**

  > The water step is processed in blocks, so its memory use does not grow with raster size: about 0.7–0.8 GB above baseline for 16 to 100 million pixels on an Apple M1 Max, taking 6–44 s.

## References

Amini, S., Huerta, A., Franke, J., Brugnara, Y., et al. (2026). Comprehensive compilation and quality assessment of street-level urban air temperature measurements across European networks. *Scientific Data*. https://doi.org/10.1038/s41597-026-06804-4

Du, H., Song, X., Jiang, H., Kan, Z., Wang, Z., & Cai, Y. (2016). Research on the cooling island effects of water body: A case study of Shanghai, China. *Ecological Indicators*, 67, 31–38. https://doi.org/10.1016/j.ecolind.2016.02.040

Kang, Z., Liu, H., Lu, Y., Yang, X., Zhou, X., An, J., Yan, D., Jin, X., & Shi, X. (2023). A novel approach to examining the optimal use of the cooling effect of water bodies in urban planning. *Building and Environment*, 243, 110673. https://doi.org/10.1016/j.buildenv.2023.110673

Natural Capital Project. InVEST User's Guide: Urban Cooling. Stanford University. https://storage.googleapis.com/releases.naturalcapitalproject.org/invest-userguide/latest/en/urban_cooling_model.html

Schatz, J., Ziter, C., Kucharik, C., & Berg, E. Temperature and relative humidity data from 150 locations in and around Madison, Wisconsin. Environmental Data Initiative, knb-lter-ntl.324. https://doi.org/10.6073/pasta/c081cf30530984ef2a96c3202655ab9f

Sun, R., & Chen, L. (2012). How can urban water bodies be designed for climate adaptation? *Landscape and Urban Planning*, 105, 27–33. https://doi.org/10.1016/j.landurbplan.2011.11.018

Tan, X., Sun, X., Huang, C., Yuan, Y., & Hou, D. (2021). Comparison of cooling effect between green space and water body. *Sustainable Cities and Society*, 67, 102711. https://doi.org/10.1016/j.scs.2021.102711
