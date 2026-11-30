"""Sigmoid green-area and distance-decay water-area post-processing for the UCM.

``execute`` runs the stock InVEST Urban Cooling Model (UCM), then recomputes
the heat mitigation (HM) index and everything downstream of it.

Terms:

* ``w_green``: green area weight (0-1). How much of the green park effect a
  pixel receives, based on the green area around it.
* ``s(A)``: water area factor (0-1). How strongly a water body cools, based
  on its area ``A``.
* ``f(LSI)``: water shape factor (0-1, optional). How strongly a water body
  cools, based on its shape complexity ``LSI``.
* ``D(A)``: water cooling distance (m). How far a water body's cooling
  reaches, based on its area.
* ``CC_water_park``: the HM that nearby water adds to a pixel. It is largest
  at the water edge and decays with distance ``d`` from the nearest water.

Equations::

    w_green       = 1 / (1 + exp(-(A_green - green_threshold) / green_scale))
    s(A)          = clip(ln(A / A_min) / ln(A_sat / A_min), 0, 1)
    f(LSI)        = LSI ** -shape_exponent
    D(A)          = max(D_1 + k * ln(min(A, A_sat)), pixel size)
    CC_water_park = water_cooling_capacity * s(A) * f(LSI) * 0.05 ** (d / D(A))
    HM            = min(CC + w_green * max(CC_park - CC, 0) + CC_water_park, 1)

(``0.05 ** (d / D)`` is the same as ``exp(-3.0 d / D)``: the effect falls to
5% of its edge value at ``d = D``.)

**Green areas.** Stock UCM uses a hard 2 ha threshold: a pixel takes
``max(CC, CC_park)`` if the green area within ``green_area_cooling_distance``
is at least 2 ha, and ``CC`` otherwise. Here the threshold is replaced by the
sigmoid weight ``w_green`` (``green_area_threshold_ha``,
``green_area_sigmoid_scale_ha``). ``CC_park`` and the green area sum
``A_green`` are the UCM intermediates.

**Water areas.** Water pixels come from the ``water_area`` column of the
biophysical table and are grouped into water bodies (8-connected). For every
pixel, ``d`` is the distance (m) between pixel centres to the nearest water
pixel (0 on water, one pixel width for the first land pixel). ``A`` and
``LSI`` belong to the water body that the nearest water pixel is part of.

* Strength grows with the logarithm of area, from 0 at
  ``A_min = water_area_min_ha`` to 1 at ``A_sat = water_area_saturation_ha``.
  ``water_cooling_capacity`` is therefore the HM added at the edge of a
  compact water body of at least ``A_sat``.
* Reach also grows with the logarithm of area: ``D_1`` is
  ``water_area_cooling_distance`` (the distance for a 1 ha water body) and
  ``k`` is ``water_area_cooling_distance_slope``. Set ``k`` to 0 for one fixed
  distance. Area is capped at ``A_sat`` here too.
* The optional shape factor uses the landscape shape index
  ``LSI = perimeter / (2 sqrt(pi A))``, which is 1 for a circle. It is
  computed from pixel edges, so a rasterized square scores 1.13 and a
  rasterized circle 1.27 (large) to about 1.4 (a few pixels across). ``water_shape_exponent`` defaults to 0 (off).
* The water term is added to HM directly, not compared with CC, so water and
  vegetation cool together. Du et al. (2016) found that more vegetation
  around water strengthens water cooling.

The defaults come from land surface temperature (LST) studies of individual
water bodies:

* Area factor: Kang et al. (2023) fit ``2.23 + 0.491 ln(A)`` degC (zero at
  0.011 ha); Tan et al. (2021) fit ``0.85 + 0.31 ln(A)`` degC (zero at
  0.065 ha). ``A_min`` = 0.03 ha lies between them on a log scale.
* Distance: Tan et al. (2021) fit ``178 + 61 ln(A)`` m (R2 0.78), giving
  ``D_1`` = 180 m and ``k`` = 60 m. Du et al. (2016) lakes also grew with
  area; Kang et al. (2023) found no relationship (median 200 m).
* ``water_cooling_capacity`` = 0.95 reproduces Tan et al.'s (2021)
  landscape-level result that +10% water cover cools 1.08 times as much as
  +10% tree cover (0.42 vs 0.39 degC), using tree values from the ESA
  WorldCover biophysical table.
* Shape: in Sun & Chen (2012), the elasticity of cooling intensity to LSI at
  the mean (LSI 1.81) is about -0.66, so ``water_shape_exponent`` = 0.66
  matches their regression. Tan et al. (2021) found no patch-level shape
  effect, which is why it is off by default.

These studies report LST, so their degC values are not air temperatures.
Compare them with ``T_air_nomix`` (before air mixing) rather than ``T_air``.

HM matches stock InVEST when there are no water areas,
``green_area_threshold_ha`` is 2, and ``green_area_sigmoid_scale_ha -> 0``.
The only exception is pixels whose green area is exactly 2 ha, where the
weight is 0.5 rather than 1.

The new HM is then used to rerun T_air_nomix, T_air, the optional
productivity and energy valuations, and ``uhi_results``, using UCM's own
functions. These outputs go to ``<workspace>/postprocessing`` (see
``model_spec.py``), so the stock UCM outputs are kept for comparison.
"""

import logging
from pathlib import Path
from typing import Any

import numpy as np
import pygeoprocessing
import scipy.ndimage
from osgeo import gdal

import natcap.invest.urban_cooling_model as ucm
from natcap.invest import utils
from natcap.invest import validation
from natcap.invest.file_registry import FileRegistry

from model_spec import MODEL_SPEC, POSTPROCESSED_PREFIX

LOGGER = logging.getLogger(__name__)

TARGET_NODATA = ucm.TARGET_NODATA

_DEFAULT_GREEN_AREA_THRESHOLD_HA = 2.0
_DEFAULT_GREEN_AREA_SIGMOID_SCALE_HA = 0.5
_DEFAULT_WATER_CC = 0.95
_DEFAULT_WATER_COOLING_DISTANCE_1HA = 180.0
_DEFAULT_WATER_COOLING_DISTANCE_SLOPE = 60.0
_DEFAULT_WATER_SHAPE_EXPONENT = 0.0
_DEFAULT_WATER_AREA_MIN_HA = 0.03
_DEFAULT_WATER_AREA_SATURATION_HA = 1000.0
# The water effect at the cooling distance, as a fraction of its edge value
_WATER_DECAY_FRACTION = 0.05


def execute(args: dict[str, Any]) -> dict[str, Any]:
    """Run the UCM, then recompute HM with green and water area cooling.

    Args:
        args (dict): every argument accepted by
            ``natcap.invest.urban_cooling_model.execute`` (see its docstring),
            with the changes and additions below. Values may be ``str`` or
            ``pathlib.Path`` for paths.
        args['biophysical_table_path'] (str): as for the UCM, but the table
            must also have a 'water_area' column: 1 if the LULC class is a
            water area, 0 if not. It mirrors the 'green_area' column.
        args['green_area_threshold_ha'] (float): (optional) green area, in
            hectares, within ``green_area_cooling_distance`` at which the
            green sigmoid weight is 0.5. Defaults to 2, the hard threshold
            used by the UCM.
        args['green_area_sigmoid_scale_ha'] (float): (optional) logistic
            scale, in hectares, of the green sigmoid weight. Smaller values
            give a sharper transition. Must be > 0. Defaults to 0.5.
        args['water_cooling_capacity'] (float): (optional) HM (0-1) added at
            the edge of a compact water body at least
            ``water_area_saturation_ha`` in area. Defaults to 0.95.
        args['water_area_cooling_distance'] (float): (optional) cooling
            distance, in metres, of a 1 ha water body: the distance from the
            water edge at which its effect has decayed to 5% of its edge
            value. Must be > 0. Defaults to 180.
        args['water_area_cooling_distance_slope'] (float): (optional) metres
            added to the cooling distance per unit of ln(area in ha). 0 gives
            one fixed distance for every water body. Must be >= 0. Defaults
            to 60.
        args['water_shape_exponent'] (float): (optional) exponent ``k`` of the
            shape factor ``LSI ** -k``. 0 turns the shape factor off. Must be
            >= 0. Defaults to 0.
        args['water_area_min_ha'] (float): (optional) water body area, in
            hectares, at or below which a water body has no cooling effect.
            Must be > 0. Defaults to 0.03.
        args['water_area_saturation_ha'] (float): (optional) water body area,
            in hectares, at and above which the cooling strength stops
            growing. Must be > ``water_area_min_ha``. Defaults to 1000.

    Returns:
        dict: the UCM and post-processing file registries merged, mapping
        output ids to absolute paths. Post-processed copies of UCM outputs
        have ids prefixed with ``model_spec.POSTPROCESSED_PREFIX``.
    """
    args = {k: str(v) if isinstance(v, Path) else v for k, v in args.items()}

    LOGGER.info("Running the stock Urban Cooling Model...")
    ucm_registry = ucm.execute(args)

    args = MODEL_SPEC.preprocess_inputs(args)
    MODEL_SPEC.create_output_directories(args)
    reg = FileRegistry(
        MODEL_SPEC.outputs, args["workspace_dir"], args["results_suffix"]
    )

    cell_size = float(
        np.min(np.abs(pygeoprocessing.get_raster_info(reg["cc"])["pixel_size"]))
    )
    pixel_area_ha = cell_size**2 / 1e4

    # ------------------------------------------------------------------
    # Water areas: distance decay from the water edge, scaled by body area
    # ------------------------------------------------------------------
    biophysical_df = MODEL_SPEC.get_input(
        "biophysical_table_path"
    ).get_validated_dataframe(args["biophysical_table_path"], args=args)
    utils.reclassify_raster(
        (reg["lulc"], 1),
        biophysical_df["water_area"].astype(int).to_dict(),
        reg["water_area"],
        gdal.GDT_Float32,
        TARGET_NODATA,
        {"raster_name": "LULC", "column_name": "lucode", "table_name": "Biophysical"},
    )

    water_area_min_ha = _default(args["water_area_min_ha"], _DEFAULT_WATER_AREA_MIN_HA)
    water_area_saturation_ha = _default(
        args["water_area_saturation_ha"], _DEFAULT_WATER_AREA_SATURATION_HA
    )
    if water_area_saturation_ha <= water_area_min_ha:
        raise ValueError(
            "water_area_saturation_ha must be greater than water_area_min_ha"
        )
    _calculate_water_park(
        reg,
        cell_size,
        water_cc=_default(args["water_cooling_capacity"], _DEFAULT_WATER_CC),
        distance_1ha_m=_default(
            args["water_area_cooling_distance"], _DEFAULT_WATER_COOLING_DISTANCE_1HA
        ),
        distance_slope_m=_default(
            args["water_area_cooling_distance_slope"],
            _DEFAULT_WATER_COOLING_DISTANCE_SLOPE,
        ),
        area_min_ha=water_area_min_ha,
        area_saturation_ha=water_area_saturation_ha,
        shape_exponent=_default(
            args["water_shape_exponent"], _DEFAULT_WATER_SHAPE_EXPONENT
        ),
    )

    # ------------------------------------------------------------------
    # Green sigmoid weight and HM
    # ------------------------------------------------------------------
    green_area_sum_nodata = pygeoprocessing.get_raster_info(reg["green_area_sum"])[
        "nodata"
    ][0]
    pygeoprocessing.raster_calculator(
        [
            (reg["green_area_sum"], 1),
            (green_area_sum_nodata, "raw"),
            (pixel_area_ha, "raw"),
            (_default(args["green_area_threshold_ha"], _DEFAULT_GREEN_AREA_THRESHOLD_HA), "raw"),
            (
                _default(
                    args["green_area_sigmoid_scale_ha"], _DEFAULT_GREEN_AREA_SIGMOID_SCALE_HA
                ),
                "raw",
            ),
        ],
        _sigmoid_weight_op,
        reg["green_area_weight"],
        gdal.GDT_Float32,
        TARGET_NODATA,
    )

    pygeoprocessing.raster_calculator(
        [
            (reg["cc"], 1),
            (reg["cc_park"], 1),
            (reg["green_area_weight"], 1),
            (reg["cc_water_park"], 1),
        ],
        _hm_op,
        reg[_pp("hm")],
        gdal.GDT_Float32,
        TARGET_NODATA,
    )

    # ------------------------------------------------------------------
    # Rerun the UHI chain from the new HM
    # ------------------------------------------------------------------
    _rerun_uhi_chain(args, reg, cell_size)

    LOGGER.info("Post-processing complete.")
    return {**ucm_registry, **reg.registry}


def validate(args, limit_to=None):
    """Validate ``args`` against ``model_spec.MODEL_SPEC``.

    Args:
        args (dict): the arguments that would be passed to ``execute``.
        limit_to (str): (optional) unused. It is accepted so the signature
            matches InVEST model ``validate`` functions.

    Returns:
        list: ``(list of arg keys, error message)`` tuples, one for each
        validation problem. It is empty if ``args`` are valid.
    """
    return validation.validate(args, MODEL_SPEC)


# ----------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------
def _pp(key: str) -> str:
    """Return the id of the post-processed copy of a UCM output."""
    return f"{POSTPROCESSED_PREFIX}{key}"


def _default(value: float | None, default: float) -> float:
    """Return ``value`` as a float, or ``default`` if it was not provided."""
    return default if value is None else float(value)


def _calculate_water_park(
    reg: FileRegistry,
    cell_size: float,
    water_cc: float,
    distance_1ha_m: float,
    distance_slope_m: float,
    area_min_ha: float,
    area_saturation_ha: float,
    shape_exponent: float,
) -> None:
    """Calculate the HM added by nearby water bodies.

    ``CC_water_park = water_cc * s(A) * f(LSI) * 0.05 ** (d / D(A))``, where
    ``d`` is the distance between pixel centres to the nearest water pixel,
    and ``A`` and ``LSI`` belong to the water body that pixel is part of.
    ``s`` is the area factor (``_water_area_factor``), ``f`` the shape factor
    (``_water_shape_factor``) and ``D`` the cooling distance
    (``_water_cooling_distance``).

    Water bodies are 8-connected groups of water pixels. The calculation is
    done in memory, because labelling and the distance transform need the
    whole raster.

    Args:
        reg (FileRegistry): file registry for ``model_spec.MODEL_SPEC``.
            Reads ``water_area`` and writes ``water_distance``,
            ``water_body_area``, ``water_area_factor``, ``water_body_lsi``,
            ``water_shape_factor``, ``water_cooling_distance`` and
            ``cc_water_park``.
        cell_size (float): pixel size of the aligned UCM rasters, in metres.
        water_cc (float): HM added at the edge of a compact water body of at
            least ``area_saturation_ha``.
        distance_1ha_m (float): cooling distance, in metres, of a 1 ha water
            body. Must be > 0.
        distance_slope_m (float): metres added to the cooling distance per
            unit of ln(area in ha). Must be >= 0.
        area_min_ha (float): water body area, in hectares, with no effect.
        area_saturation_ha (float): water body area, in hectares, above which
            strength and distance stop growing.
        shape_exponent (float): exponent of the shape factor; 0 turns it off.
            Must be >= 0.

    Returns:
        None.
    """
    if distance_1ha_m <= 0:
        raise ValueError("water_area_cooling_distance must be > 0")
    if distance_slope_m < 0:
        raise ValueError("water_area_cooling_distance_slope must be >= 0")
    if shape_exponent < 0:
        raise ValueError("water_shape_exponent must be >= 0")
    water_area = pygeoprocessing.raster_to_numpy_array(reg["water_area"])
    nodata_mask = pygeoprocessing.array_equals_nodata(water_area, TARGET_NODATA)
    is_water = (water_area == 1) & ~nodata_mask

    if is_water.any():
        labels, n_bodies = scipy.ndimage.label(is_water, structure=np.ones((3, 3)))
        body_area_ha = np.bincount(labels.ravel()) * (cell_size**2 / 1e4)
        body_lsi = _water_body_lsi(labels, n_bodies, cell_size)
        LOGGER.info(
            "%d water bodies; largest %.1f ha", n_bodies, body_area_ha[1:].max()
        )
        distance, (rows, cols) = scipy.ndimage.distance_transform_edt(
            ~is_water, sampling=cell_size, return_indices=True
        )
        nearest_label = labels[rows, cols]
        del rows, cols, labels
        nearest_area_ha = body_area_ha[nearest_label]
        nearest_lsi = body_lsi[nearest_label]
        del nearest_label
    else:
        LOGGER.warning("No water areas found; the water term will be 0.")
        distance = np.full(water_area.shape, np.inf)
        nearest_area_ha = np.zeros(water_area.shape)
        nearest_lsi = np.ones(water_area.shape)

    area_factor = _water_area_factor(nearest_area_ha, area_min_ha, area_saturation_ha)
    shape_factor = _water_shape_factor(nearest_lsi, shape_exponent)
    cooling_distance = _water_cooling_distance(
        nearest_area_ha, distance_1ha_m, distance_slope_m, area_saturation_ha,
        cell_size,
    )
    cc_water_park = (
        water_cc
        * area_factor
        * shape_factor
        * np.power(_WATER_DECAY_FRACTION, distance / cooling_distance)
    )

    raster_info = pygeoprocessing.get_raster_info(reg["water_area"])
    gt = raster_info["geotransform"]
    for key, array in [
        ("water_distance", distance),
        ("water_body_area", nearest_area_ha),
        ("water_area_factor", area_factor),
        ("water_body_lsi", nearest_lsi),
        ("water_shape_factor", shape_factor),
        ("water_cooling_distance", cooling_distance),
        ("cc_water_park", cc_water_park),
    ]:
        out = np.where(nodata_mask | ~np.isfinite(array), TARGET_NODATA, array)
        pygeoprocessing.numpy_array_to_raster(
            out.astype(np.float32),
            TARGET_NODATA,
            (gt[1], gt[5]),
            (gt[0], gt[3]),
            raster_info["projection_wkt"],
            reg[key],
        )


def _water_body_lsi(labels: np.ndarray, n_bodies: int, cell_size: float) -> np.ndarray:
    """Calculate the landscape shape index of each labelled water body.

    ``LSI = perimeter / (2 * sqrt(pi * area))``, which is 1 for a circle and
    grows as the shape becomes more complex. The perimeter is the length of
    pixel edges between a water body and anything else (including the raster
    edge), so a rasterized square scores 1.13 and a rasterized circle 1.27
    (large) to about 1.4 (a few pixels across).

    Args:
        labels (numpy.ndarray): water body labels (0 = not water), as from
            ``scipy.ndimage.label``.
        n_bodies (int): number of water bodies.
        cell_size (float): pixel size, in metres.

    Returns:
        numpy.ndarray: LSI indexed by label. Index 0 (not water) is 1.
    """
    padded = np.pad(labels, 1)
    centre = padded[1:-1, 1:-1]
    edges = np.zeros(n_bodies + 1)
    for neighbour in (padded[:-2, 1:-1], padded[2:, 1:-1],
                      padded[1:-1, :-2], padded[1:-1, 2:]):
        boundary = (centre > 0) & (neighbour != centre)
        edges += np.bincount(centre[boundary], minlength=n_bodies + 1)
    perimeter = edges * cell_size
    area = np.bincount(labels.ravel(), minlength=n_bodies + 1) * cell_size**2
    with np.errstate(divide="ignore", invalid="ignore"):
        lsi = perimeter / (2 * np.sqrt(np.pi * area))
    lsi[0] = 1.0
    return lsi


def _water_shape_factor(lsi: np.ndarray, shape_exponent: float) -> np.ndarray:
    """Reduce water cooling strength for complex shapes.

    ``f(LSI) = min(LSI ** -k, 1)``. Sun & Chen (2012) found that more
    complex water bodies (higher LSI) cool less strongly. At their mean LSI
    (1.81), the elasticity of cooling intensity to LSI in their regression is
    about -0.66, so ``k`` = 0.66 matches it. ``k`` = 0 turns the factor off.

    Args:
        lsi (numpy.ndarray): landscape shape index of the nearest water body.
        shape_exponent (float): exponent ``k``. Must be >= 0.

    Returns:
        numpy.ndarray: factors between 0 and 1.
    """
    if shape_exponent == 0:
        return np.ones(lsi.shape)
    return np.minimum(np.power(np.maximum(lsi, 1.0), -shape_exponent), 1.0)


def _water_cooling_distance(
    area_ha: np.ndarray,
    distance_1ha_m: float,
    distance_slope_m: float,
    area_saturation_ha: float,
    cell_size: float,
) -> np.ndarray:
    """Calculate how far each water body's cooling reaches.

    ``D(A) = max(D_1 + k * ln(min(A, A_sat)), cell_size)``. This is the form
    of the log fit of cooling distance against area in Tan et al. (2021),
    ``178 + 61 ln(A)`` m. Area is capped at ``A_sat`` like the area factor,
    and the distance is at least one pixel so it is always > 0.

    Args:
        area_ha (numpy.ndarray): water body area, in hectares.
        distance_1ha_m (float): ``D_1``, the distance for a 1 ha water body.
        distance_slope_m (float): ``k``, metres per unit of ln(area in ha).
        area_saturation_ha (float): area above which the distance stops
            growing.
        cell_size (float): pixel size, in metres; the minimum distance.

    Returns:
        numpy.ndarray: cooling distances, in metres.
    """
    capped = np.clip(area_ha, 1e-12, area_saturation_ha)
    return np.maximum(distance_1ha_m + distance_slope_m * np.log(capped), cell_size)


def _water_area_factor(
    area_ha: np.ndarray, area_min_ha: float, area_saturation_ha: float
) -> np.ndarray:
    """Scale water cooling strength logarithmically with water body area.

    ``s(A) = clip(ln(A / A_min) / ln(A_sat / A_min), 0, 1)``

    This is the form of the log fits of cooling intensity against area in
    Kang et al. (2023) and Tan et al. (2021): intensity grows by a fixed
    amount for each multiplication of area, so the gain per hectare falls as
    area grows. It is capped at ``A_sat``.

    Args:
        area_ha (numpy.ndarray): water body area, in hectares.
        area_min_ha (float): area with no effect (``s = 0``). Must be > 0.
        area_saturation_ha (float): area at which ``s`` reaches 1. Must be
            greater than ``area_min_ha``.

    Returns:
        numpy.ndarray: factors between 0 and 1.
    """
    with np.errstate(divide="ignore"):
        s = np.log(area_ha / area_min_ha) / np.log(area_saturation_ha / area_min_ha)
    return np.clip(np.nan_to_num(s, nan=0.0, neginf=0.0), 0, 1)


def _sigmoid_weight_op(
    area_sum: np.ndarray,
    area_sum_nodata: float | None,
    pixel_area_ha: float,
    threshold_ha: float,
    scale_ha: float,
) -> np.ndarray:
    """Calculate the sigmoid weight of the surrounding green area.

    ``w = 1 / (1 + exp(-(area_ha - threshold_ha) / scale_ha))``

    Args:
        area_sum (numpy.ndarray): number of green pixels within the cooling
            distance.
        area_sum_nodata (float): nodata value of ``area_sum``, or ``None``.
            Nodata pixels are treated as having no area.
        pixel_area_ha (float): area of one pixel, in hectares.
        threshold_ha (float): area, in hectares, at which the weight is 0.5.
        scale_ha (float): logistic scale, in hectares. Must be > 0.

    Returns:
        numpy.ndarray: float32 weights between 0 and 1.
    """
    area_ha = area_sum.astype(np.float64) * pixel_area_ha
    if area_sum_nodata is not None:
        area_ha[pygeoprocessing.array_equals_nodata(area_sum, area_sum_nodata)] = 0
    area_ha[~np.isfinite(area_ha)] = 0
    # Logistic written with tanh to avoid exp overflow
    return (0.5 * (1 + np.tanh((area_ha - threshold_ha) / scale_ha / 2))).astype(
        np.float32
    )


def _hm_op(
    cc: np.ndarray,
    cc_park: np.ndarray,
    w_green: np.ndarray,
    cc_water_park: np.ndarray,
) -> np.ndarray:
    """Calculate HM from CC and the green and water park effects.

    ``HM = min(CC + w_green * max(CC_park - CC, 0) + CC_water_park, 1)``

    This replaces ``ucm.hm_op``, which uses ``max(CC, CC_park)`` when the
    surrounding green area is at least 2 ha and ``CC`` otherwise. The water
    term is added directly rather than compared with CC, so water and
    surrounding vegetation cool together (Du et al. 2016).

    Args:
        cc (numpy.ndarray): cooling capacity from the UCM.
        cc_park (numpy.ndarray): exponentially decayed CC of green areas,
            from the UCM.
        w_green (numpy.ndarray): green area sigmoid weight (0-1).
        cc_water_park (numpy.ndarray): HM added by nearby water bodies,
            decaying with distance from the water edge (see
            ``_calculate_water_park``).

    Returns:
        numpy.ndarray: float32 HM. It is ``TARGET_NODATA`` where ``cc`` is
        nodata. Where a park raster is nodata, that term adds nothing.
    """
    result = np.full(cc.shape, TARGET_NODATA, dtype=np.float32)
    valid = ~pygeoprocessing.array_equals_nodata(cc, TARGET_NODATA)

    def _valid_or_zero(park: np.ndarray) -> np.ndarray:
        # Where the park raster is nodata, that term adds nothing
        park_valid = ~pygeoprocessing.array_equals_nodata(park, TARGET_NODATA)
        park_valid &= np.isfinite(park)
        return np.where(park_valid, park, 0)

    green_uplift = np.maximum(_valid_or_zero(cc_park) - cc, 0)
    hm = cc + w_green * green_uplift + _valid_or_zero(cc_water_park)
    result[valid] = np.minimum(hm[valid], 1)
    return result


def _rerun_uhi_chain(args: dict[str, Any], reg: FileRegistry, cell_size: float):
    """Recompute T_air, valuations and uhi_results from the post-processed HM.

    This follows the same steps as ``ucm.execute`` after HM, writing to the
    post-processed outputs. The UCM CC zonal stats are reused, because CC is
    unchanged.

    Args:
        args (dict): preprocessed args (see ``execute``).
        reg (FileRegistry): file registry for ``model_spec.MODEL_SPEC``.
        cell_size (float): pixel size of the aligned UCM rasters, in metres.

    Returns:
        None.
    """
    pygeoprocessing.raster_calculator(
        [(args["t_ref"], "raw"), (reg[_pp("hm")], 1), (args["uhi_max"], "raw")],
        ucm.calc_t_air_nomix_op,
        reg[_pp("t_air_nomix")],
        gdal.GDT_Float32,
        TARGET_NODATA,
    )
    ucm.convolve_2d_by_exponential(
        int(np.round(args["t_air_average_radius"] / cell_size)),
        reg[_pp("t_air_nomix")],
        reg[_pp("t_air")],
    )

    aoi = reg["reprojected_aoi"]
    ucm.pickle_zonal_stats(aoi, reg[_pp("t_air")], reg[_pp("t_air_aoi_stats")])

    wbgt_pickle = light_pickle = heavy_pickle = energy_vector = None
    if args["do_productivity_valuation"]:
        ucm.calculate_wbgt(
            args["avg_rel_humidity"], reg[_pp("t_air")], reg[_pp("wbgt")]
        )
        # Thresholds copied from ucm.execute (from the UCM User's Guide)
        ucm.map_work_loss(
            [31.5, 32.0, 32.5], reg[_pp("wbgt")], reg[_pp("light_work_loss_percent")]
        )
        ucm.map_work_loss(
            [27.5, 29.5, 31.5], reg[_pp("wbgt")], reg[_pp("heavy_work_loss_percent")]
        )
        wbgt_pickle = reg[_pp("wbgt_stats_pickle")]
        light_pickle = reg[_pp("light_loss_stats_pickle")]
        heavy_pickle = reg[_pp("heavy_loss_stats_pickle")]
        ucm.pickle_zonal_stats(aoi, reg[_pp("wbgt")], wbgt_pickle)
        ucm.pickle_zonal_stats(aoi, reg[_pp("light_work_loss_percent")], light_pickle)
        ucm.pickle_zonal_stats(aoi, reg[_pp("heavy_work_loss_percent")], heavy_pickle)

    if args["do_energy_valuation"]:
        ucm.pickle_zonal_stats(
            reg["reprojected_buildings"],
            reg[_pp("t_air")],
            reg[_pp("t_air_stats_pickle")],
        )
        energy_vector = reg[_pp("buildings_with_stats")]
        ucm.calculate_energy_savings(
            reg[_pp("t_air_stats_pickle")],
            args["t_ref"],
            args["uhi_max"],
            args["energy_consumption_table_path"],
            reg["reprojected_buildings"],
            energy_vector,
        )

    # CC itself is unchanged, so the UCM CC stats are reused
    ucm.calculate_uhi_result_vector(
        aoi,
        args["t_ref"],
        reg[_pp("t_air_aoi_stats")],
        reg["cc_ref_aoi_stats"],
        wbgt_pickle,
        light_pickle,
        heavy_pickle,
        energy_vector,
        reg[_pp("uhi_results")],
    )
