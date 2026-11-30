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
The water step is processed in blocks (``pygeoprocessing.iterblocks``), so
its memory use does not grow with the raster size (see
``_calculate_water_park``). Water cooling is set to 0 beyond 3 times the
largest cooling distance, where it would be below about 0.01% of its edge
value.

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
  rasterized circle 1.27 (large) to about 1.4 (a few pixels across).
  ``water_shape_exponent`` defaults to 0 (off).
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
import math
import shutil
import tempfile
from pathlib import Path
from typing import Any

import numpy as np
import pygeoprocessing
import scipy.ndimage
import scipy.sparse
import scipy.sparse.csgraph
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
# The water step is processed in blocks of about this many pixels (the
# ``largest_block`` of ``pygeoprocessing.iterblocks``), so its memory use
# does not grow with the raster size.
_WATER_BLOCK_PIXELS = 2048**2
# Each block is read with a halo of this many maximum cooling distances. Beyond
# it the water effect is below 0.05 ** 3 (about 0.01%) of its edge value, and
# is set to 0.
_WATER_HALO_COOLING_DISTANCES = 3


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
            in hectares, at and above which the cooling strength and distance
            stop growing. Must be > ``water_area_min_ha``. Defaults to 1000.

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
            (
                _default(
                    args["green_area_threshold_ha"], _DEFAULT_GREEN_AREA_THRESHOLD_HA
                ),
                "raw",
            ),
            (
                _default(
                    args["green_area_sigmoid_scale_ha"],
                    _DEFAULT_GREEN_AREA_SIGMOID_SCALE_HA,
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
    and ``A`` and ``LSI`` belong to the water body that the nearest water
    pixel is part of.
    ``s`` is the area factor (``_water_area_factor``), ``f`` the shape factor
    (``_water_shape_factor``) and ``D`` the cooling distance
    (``_water_cooling_distance``).

    Water bodies are 8-connected groups of water pixels. The raster is
    processed in ``pygeoprocessing.iterblocks`` blocks of about
    ``_WATER_BLOCK_PIXELS`` pixels, so memory use does not grow with the
    raster size:

    1. ``_label_water_bodies`` labels the water bodies block by block, joins
       bodies that cross block edges, and works out each body's area and LSI.
    2. Each block is then read with a halo of ``_WATER_HALO_COOLING_DISTANCES``
       times the largest possible cooling distance, ``D(A_sat)``, and
       distances, factors and ``CC_water_park`` are calculated for the block.
       Every pixel whose nearest water is within the halo gets the same
       result as a whole-raster calculation. Beyond the halo, the water
       effect is below about 0.01% of its edge value: ``CC_water_park`` is 0
       there, and the distance, area, LSI, factor and cooling distance
       rasters are nodata. All outputs are nodata where ``water_area`` is
       nodata.

    Args:
        reg (FileRegistry): file registry for ``model_spec.MODEL_SPEC``.
            Reads ``water_area`` and writes ``water_body_labels``,
            ``water_distance``, ``water_body_area``, ``water_area_factor``,
            ``water_body_lsi``, ``water_shape_factor``,
            ``water_cooling_distance`` and ``cc_water_park``.
        cell_size (float): pixel size of the aligned UCM rasters, in metres.
        water_cc (float): HM added at the edge of a compact water body of at
            least ``area_saturation_ha``.
        distance_1ha_m (float): cooling distance, in metres, of a 1 ha water
            body. Must be > 0.
        distance_slope_m (float): metres added to the cooling distance per
            unit of ln(area in ha). Must be >= 0.
        area_min_ha (float): water body area, in hectares, with no effect.
        area_saturation_ha (float): water body area, in hectares, at and
            above which strength and distance stop growing.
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

    max_cooling_distance = float(
        _water_cooling_distance(
            np.array([area_saturation_ha], dtype=np.float32),
            distance_1ha_m,
            distance_slope_m,
            area_saturation_ha,
            cell_size,
        )[0]
    )
    halo_m = _WATER_HALO_COOLING_DISTANCES * max_cooling_distance
    halo_px = int(math.ceil(halo_m / cell_size))

    raster_info = pygeoprocessing.get_raster_info(reg["water_area"])
    n_cols, n_rows = raster_info["raster_size"]
    temp_dir = tempfile.mkdtemp(dir=Path(reg["water_area"]).parent)
    try:
        provisional_path = str(Path(temp_dir) / "provisional_labels.tif")
        body_area_ha, body_lsi, final_label = _label_water_bodies(
            reg["water_area"], provisional_path, cell_size
        )

        float_keys = [
            "water_distance",
            "water_body_area",
            "water_area_factor",
            "water_body_lsi",
            "water_shape_factor",
            "water_cooling_distance",
            "cc_water_park",
        ]
        for key in float_keys:
            pygeoprocessing.new_raster_from_base(
                reg["water_area"],
                reg[key],
                gdal.GDT_Float32,
                [TARGET_NODATA],
                fill_value_list=[TARGET_NODATA],
            )
        pygeoprocessing.new_raster_from_base(
            reg["water_area"],
            reg["water_body_labels"],
            gdal.GDT_Int32,
            [TARGET_NODATA],
            fill_value_list=[TARGET_NODATA],
        )
        water_ds = gdal.OpenEx(reg["water_area"], gdal.OF_RASTER)
        labels_ds = gdal.OpenEx(provisional_path, gdal.OF_RASTER)
        out_ds = {
            key: gdal.OpenEx(reg[key], gdal.OF_RASTER | gdal.GA_Update)
            for key in [*float_keys, "water_body_labels"]
        }
        decay_rate = np.float32(-np.log(_WATER_DECAY_FRACTION))

        for block in pygeoprocessing.iterblocks(
            (reg["water_area"], 1),
            largest_block=_WATER_BLOCK_PIXELS,
            offset_only=True,
        ):
            r0, c0 = block["yoff"], block["xoff"]
            r1, c1 = r0 + block["win_ysize"], c0 + block["win_xsize"]
            # Window = the block plus the halo, clipped to the raster
            wr0, wr1 = max(r0 - halo_px, 0), min(r1 + halo_px, n_rows)
            wc0, wc1 = max(c0 - halo_px, 0), min(c1 + halo_px, n_cols)
            core = (slice(r0 - wr0, r1 - wr0), slice(c0 - wc0, c1 - wc0))
            window_labels = labels_ds.GetRasterBand(1).ReadAsArray(
                wc0, wr0, wc1 - wc0, wr1 - wr0
            )
            nodata_mask = pygeoprocessing.array_equals_nodata(
                water_ds.GetRasterBand(1).ReadAsArray(c0, r0, c1 - c0, r1 - r0),
                TARGET_NODATA,
            )
            core_labels = window_labels[core]

            if (window_labels > 0).any():
                distance, (rows, cols) = scipy.ndimage.distance_transform_edt(
                    window_labels == 0, sampling=cell_size, return_indices=True
                )
                nearest = window_labels[rows[core], cols[core]]
                distance = distance[core].astype(np.float32)
                del rows, cols
            else:
                nearest = np.zeros(core_labels.shape, dtype=window_labels.dtype)
                distance = np.full(core_labels.shape, np.inf, dtype=np.float32)
            del window_labels

            # Beyond the halo the nearest water may lie outside the window
            in_reach = (distance <= halo_m) & ~nodata_mask
            nearest[~in_reach] = 0
            area_ha = body_area_ha[nearest]
            area_factor = _water_area_factor(area_ha, area_min_ha, area_saturation_ha)
            cooling_distance = _water_cooling_distance(
                area_ha,
                distance_1ha_m,
                distance_slope_m,
                area_saturation_ha,
                cell_size,
            )
            cc_water_park = (
                water_cc
                * area_factor
                * np.exp(
                    -decay_rate * np.where(in_reach, distance, 0) / cooling_distance
                )
            )
            if shape_exponent > 0:
                lsi = body_lsi[nearest]
                shape_factor = _water_shape_factor(lsi, shape_exponent)
                cc_water_park *= shape_factor
            else:
                lsi = None
                shape_factor = np.float32(1)
            cc_water_park[~in_reach] = 0

            block_outputs = {
                "water_distance": distance,
                "water_body_area": area_ha,
                "water_area_factor": area_factor,
                "water_body_lsi": body_lsi[nearest] if lsi is None else lsi,
                "water_shape_factor": shape_factor,
                "water_cooling_distance": cooling_distance,
            }
            for key, array in block_outputs.items():
                out = np.broadcast_to(array, in_reach.shape)
                out = np.where(in_reach, out, TARGET_NODATA).astype(np.float32)
                out_ds[key].GetRasterBand(1).WriteArray(out, c0, r0)
            cc_water_park[nodata_mask] = TARGET_NODATA
            out_ds["cc_water_park"].GetRasterBand(1).WriteArray(
                cc_water_park.astype(np.float32), c0, r0
            )
            body_labels = final_label[core_labels].astype(np.int32)
            body_labels[nodata_mask] = TARGET_NODATA
            out_ds["water_body_labels"].GetRasterBand(1).WriteArray(body_labels, c0, r0)
            del (
                distance,
                nearest,
                area_ha,
                area_factor,
                cooling_distance,
                cc_water_park,
                lsi,
                shape_factor,
                block_outputs,
                body_labels,
            )

        for ds in out_ds.values():
            ds.FlushCache()
        out_ds = water_ds = labels_ds = ds = None
    finally:
        shutil.rmtree(temp_dir, ignore_errors=True)


def _label_water_bodies(
    water_area_path: str, provisional_path: str, cell_size: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Label water bodies block by block and measure each body's area and LSI.

    Water bodies are 8-connected groups of water pixels. Each
    ``pygeoprocessing.iterblocks`` block is labelled on its own, with
    provisional labels that are unique across blocks, and these are written
    to ``provisional_path``. Labels that touch across a block edge (including
    diagonally) are then joined into one water body with
    ``scipy.sparse.csgraph.connected_components``.

    The landscape shape index is ``LSI = perimeter / (2 * sqrt(pi * area))``,
    which is 1 for a circle. The perimeter is the length of water pixel edges
    that border non-water, nodata or the raster edge. Two water pixels that
    share an edge are always in the same 8-connected body, so each block can
    count its edges with a 1-pixel halo, without knowing other blocks' labels.
    A rasterized square scores 1.13 and a rasterized circle 1.27 (large) to
    about 1.4 (a few pixels across).

    Args:
        water_area_path (str): water area raster (1 = water; anything else,
            including nodata, is not water).
        provisional_path (str): path for the provisional label raster
            (int32, 0 = not water).
        cell_size (float): pixel size, in metres.

    Returns:
        tuple: three arrays indexed by provisional label (index 0 = not
        water): the area (ha, float32) and LSI (float32) of the water body
        each provisional label belongs to, and its final label (int64,
        numbered 1, 2, ...).
    """
    info = pygeoprocessing.get_raster_info(water_area_path)
    n_cols, n_rows = info["raster_size"]
    pygeoprocessing.new_raster_from_base(
        water_area_path,
        provisional_path,
        gdal.GDT_Int32,
        [None],
        fill_value_list=[0],
    )
    water_ds = gdal.OpenEx(water_area_path, gdal.OF_RASTER)
    water_band = water_ds.GetRasterBand(1)
    labels_ds = gdal.OpenEx(provisional_path, gdal.OF_RASTER | gdal.GA_Update)
    labels_band = labels_ds.GetRasterBand(1)

    eight_connected = np.ones((3, 3), dtype=bool)
    pixel_counts, edge_counts = [np.zeros(1)], [np.zeros(1)]
    offset = 0
    row_seams, col_seams = set(), set()
    for block in pygeoprocessing.iterblocks(
        (water_area_path, 1), largest_block=_WATER_BLOCK_PIXELS, offset_only=True
    ):
        r0, c0 = block["yoff"], block["xoff"]
        r1, c1 = r0 + block["win_ysize"], c0 + block["win_xsize"]
        if r0:
            row_seams.add(r0)
        if c0:
            col_seams.add(c0)
        # Read the block with a 1-pixel halo; outside the raster is not water
        hr0, hr1 = max(r0 - 1, 0), min(r1 + 1, n_rows)
        hc0, hc1 = max(c0 - 1, 0), min(c1 + 1, n_cols)
        is_water = np.zeros((r1 - r0 + 2, c1 - c0 + 2), dtype=bool)
        is_water[hr0 - r0 + 1 : hr1 - r0 + 1, hc0 - c0 + 1 : hc1 - c0 + 1] = (
            water_band.ReadAsArray(hc0, hr0, hc1 - hc0, hr1 - hr0) == 1
        )
        centre = is_water[1:-1, 1:-1]
        local, n_local = scipy.ndimage.label(centre, structure=eight_connected)
        boundary_edges = (
            (~is_water[:-2, 1:-1]).astype(np.uint8)
            + ~is_water[2:, 1:-1]
            + ~is_water[1:-1, :-2]
            + ~is_water[1:-1, 2:]
        ) * centre
        pixel_counts.append(np.bincount(local.ravel(), minlength=n_local + 1)[1:])
        edge_counts.append(
            np.bincount(
                local.ravel(), weights=boundary_edges.ravel(), minlength=n_local + 1
            )[1:]
        )
        provisional = np.where(local > 0, local + offset, 0).astype(np.int32)
        labels_band.WriteArray(provisional, c0, r0)
        offset += n_local
        del is_water, centre, local, boundary_edges, provisional
    labels_band.FlushCache()

    # Join provisional labels that touch across block edges
    pairs = []
    for r in sorted(row_seams):
        above, below = labels_band.ReadAsArray(0, r - 1, n_cols, 2)
        pairs.extend(_touching_pairs(above, below))
    for c in sorted(col_seams):
        left, right = labels_band.ReadAsArray(c - 1, 0, 2, n_rows).T
        pairs.extend(_touching_pairs(left, right))
    labels_band = labels_ds = water_band = water_ds = None

    n_nodes = offset + 1
    if pairs:
        i, j = np.concatenate([p[0] for p in pairs]), np.concatenate(
            [p[1] for p in pairs]
        )
    else:
        i = j = np.zeros(0, dtype=np.int64)
    graph = scipy.sparse.coo_matrix(
        (np.ones(len(i), dtype=np.int8), (i, j)), shape=(n_nodes, n_nodes)
    )
    _, component = scipy.sparse.csgraph.connected_components(graph, directed=False)

    pixels = np.concatenate(pixel_counts)
    edges = np.concatenate(edge_counts)
    body_pixels = np.bincount(component, weights=pixels)
    body_edges = np.bincount(component, weights=edges)
    area_ha = (body_pixels[component] * cell_size**2 / 1e4).astype(np.float32)
    with np.errstate(divide="ignore", invalid="ignore"):
        lsi = (
            body_edges[component]
            * cell_size
            / (2 * np.sqrt(np.pi * body_pixels[component] * cell_size**2))
        )
    lsi = lsi.astype(np.float32)
    area_ha[0], lsi[0] = 0, 1

    # Number the water bodies 1, 2, ...
    _, final_label = np.unique(component[1:], return_inverse=True)
    final_label = np.concatenate([[0], final_label + 1])
    if offset:
        LOGGER.info(
            "%d water bodies; largest %.1f ha", final_label.max(), area_ha.max()
        )
    else:
        LOGGER.warning("No water areas found; the water term will be 0.")
    return area_ha, lsi, final_label


def _touching_pairs(
    a: np.ndarray, b: np.ndarray
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Find label pairs that touch across a block edge (8-connected).

    Args:
        a (numpy.ndarray): labels of the last row (or column) of one block.
        b (numpy.ndarray): labels of the first row (or column) of the next.

    Returns:
        list: three ``(labels_a, labels_b)`` int64 array pairs (straight
        across and the two diagonals) of touching water labels.
    """
    pairs = []
    for shift in (-1, 0, 1):
        if shift < 0:
            la, lb = a[-shift:], b[:shift]
        elif shift > 0:
            la, lb = a[:-shift], b[shift:]
        else:
            la, lb = a, b
        touching = (la > 0) & (lb > 0)
        pairs.append((la[touching].astype(np.int64), lb[touching].astype(np.int64)))
    return pairs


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
        numpy.ndarray: factors between 0 and 1 (1 where LSI <= 1).
    """
    if shape_exponent == 0:
        return np.ones(lsi.shape, dtype=np.float32)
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
        area_ha (numpy.ndarray): water body area, in hectares. Areas of 0
            (no water body) get the minimum distance.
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
        # float() keeps a float32 array in float32 (a NumPy float64 scalar
        # would promote it)
        s = np.log(area_ha / area_min_ha) / float(
            np.log(area_saturation_ha / area_min_ha)
        )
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
