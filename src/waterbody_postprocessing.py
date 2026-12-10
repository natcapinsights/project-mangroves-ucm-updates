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
Water cooling is set to 0 beyond 3 times the largest cooling distance, where
it would be below about 0.01% of its edge value.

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
* A negative ``water_cooling_capacity`` makes water warm its surroundings
  instead, as it does at night, when water releases the heat it stored by
  day. HM is then lowered near water and may fall below 0, which gives a
  T_air above ``t_ref + uhi_max``. HM is still capped at 1, but not floored
  at 0, so that built-up pixels (CC near 0) can warm too.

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

**Processing.** Each equation is a ``pygeoprocessing`` raster operation that
reads the rasters written by the steps before it, so every term above is
saved as an intermediate raster (see ``model_spec.py``). Only two steps are
not per-pixel, and both work through the raster in blocks
(``pygeoprocessing.iterblocks``) so that their memory use does not grow with
the raster size: labelling the water bodies (``_label_water_bodies``) and
finding each pixel's nearest water pixel (``_calculate_nearest_water_body``).

The new HM is then used to rerun T_air_nomix, T_air, the optional
productivity and energy valuations, and ``uhi_results``, using UCM's own
functions. These outputs go to ``<workspace>/postprocessing`` (see
``model_spec.py``), so the stock UCM outputs are kept for comparison.
"""

# Standard library
import logging
import math
import shutil
import tempfile
from pathlib import Path

# Third-party libraries
import numpy as np
import pygeoprocessing
import scipy.ndimage
import scipy.sparse
import scipy.sparse.csgraph
from osgeo import gdal
import natcap.invest.urban_cooling_model as ucm
import natcap.invest.utils
from natcap.invest import validation

# NCI
from model_spec import MODEL_SPEC, POSTPROCESSED_PREFIX

# Logging
LOGGER = logging.getLogger(__name__)

_INDEX_NODATA = ucm.TARGET_NODATA

# Defaults for the optional post-processing args
_DEFAULT_ARGS = {
    "green_area_threshold_ha": 2.0,
    "green_area_sigmoid_scale_ha": 0.5,
    "water_cooling_capacity": 0.95,
    "water_area_cooling_distance": 180.0,
    "water_area_cooling_distance_slope": 60.0,
    "water_shape_exponent": 0.0,
    "water_area_min_ha": 0.03,
    "water_area_saturation_ha": 1000.0,
}

# The water effect at the cooling distance, as a fraction of its edge value
_WATER_DECAY_FRACTION = 0.05
_WATER_DECAY_RATE = np.float32(-np.log(_WATER_DECAY_FRACTION))

# The non-pixelwise water steps are processed in blocks of about this many
# pixels (the ``largest_block`` of ``pygeoprocessing.iterblocks``), so their
# memory use does not grow with the raster size.
_WATER_BLOCK_PIXELS = 2048**2

# Each block is read with a halo of this many maximum cooling distances. Beyond
# it the water effect is below 0.05 ** 3 (about 0.01%) of its edge value, and
# is set to 0.
_WATER_HALO_COOLING_DISTANCES = 3


def execute(
    args: dict,
) -> dict:
    """Urban Cooling model with sigmoid green and distance-decay water area cooling.

    Args:
        args (dict): dictionary of model arguments, as per InVEST requirements.
            Every argument of ``natcap.invest.urban_cooling_model.execute``,
            plus the post-processing arguments (all optional). The
            biophysical table must also have a 'water_area' column. See the
            model spec (``model_spec.MODEL_SPEC``) for details.

    Returns:
        dict: the UCM and post-processing file registries merged, mapping
        output ids to absolute paths. Post-processed copies of UCM outputs
        have ids prefixed with ``model_spec.POSTPROCESSED_PREFIX``.
    """

    # Creating string path args for InVEST model execution
    args = {
        arg: str(val) if isinstance(val, Path) else val for arg, val in args.items()
    }

    LOGGER.info("Starting the stock Urban Cooling Model")
    ucm_file_registry = ucm.execute(args)

    # Set up args, file registry, and model variables for the post-processing
    args, file_registry, task_graph = MODEL_SPEC.setup(args)
    # NOTE The steps below run directly, so the task graph is not needed
    task_graph.close()
    task_graph.join()
    model_variables = _parse_model_variables(args, file_registry)

    # ------------------------------------------------------------------
    # Water areas
    # ------------------------------------------------------------------

    # Reclassify landcover to water areas
    LOGGER.debug("Reclassifying landcover to water areas")
    natcap.invest.utils.reclassify_raster(
        (file_registry["lulc"], 1),
        model_variables["landcover_water_area"],
        file_registry["water_area"],
        gdal.GDT_Byte,
        _INDEX_NODATA,
        {"raster_name": "LULC", "column_name": "lucode", "table_name": "Biophysical"},
    )

    # Label water bodies (8-connected groups of water pixels), and measure
    # the area and shape of each
    LOGGER.debug("Labelling water bodies")
    water_body_area_ha, water_body_lsi = _label_water_bodies(
        file_registry["water_area"],
        file_registry["water_body_labels"],
        model_variables["cell_size"],
    )

    # Find the distance to, and the water body of, each pixel's nearest water pixel
    LOGGER.debug("Calculating the distance to and label of the nearest water body")
    _calculate_nearest_water_body(
        file_registry["water_body_labels"],
        model_variables["cell_size"],
        model_variables["water_halo_m"],
        file_registry["water_distance"],
        file_registry["nearest_water_body"],
    )

    # Map the area of the nearest water body
    LOGGER.debug("Mapping the area of the nearest water body")
    pygeoprocessing.raster_map(
        op=lambda label: water_body_area_ha[label],
        rasters=[file_registry["nearest_water_body"]],
        target_path=file_registry["water_body_area"],
        target_dtype=np.float32,
        target_nodata=_INDEX_NODATA,
    )

    # Map the landscape shape index of the nearest water body
    LOGGER.debug("Mapping the landscape shape index of the nearest water body")
    pygeoprocessing.raster_map(
        op=lambda label: water_body_lsi[label],
        rasters=[file_registry["nearest_water_body"]],
        target_path=file_registry["water_body_lsi"],
        target_dtype=np.float32,
        target_nodata=_INDEX_NODATA,
    )

    # Calculate the water area factor s(A) from the water body area
    LOGGER.debug("Calculating the water area factor")
    pygeoprocessing.raster_map(
        op=lambda area_ha: water_area_factor_op(
            area_ha,
            model_variables["water_area_min_ha"],
            model_variables["water_area_saturation_ha"],
        ),
        rasters=[file_registry["water_body_area"]],
        target_path=file_registry["water_area_factor"],
        target_dtype=np.float32,
        target_nodata=_INDEX_NODATA,
    )

    # Calculate the water shape factor f(LSI) from the landscape shape index
    LOGGER.debug("Calculating the water shape factor")
    pygeoprocessing.raster_map(
        op=lambda lsi: water_shape_factor_op(
            lsi, model_variables["water_shape_exponent"]
        ),
        rasters=[file_registry["water_body_lsi"]],
        target_path=file_registry["water_shape_factor"],
        target_dtype=np.float32,
        target_nodata=_INDEX_NODATA,
    )

    # Calculate the water cooling distance D(A) from the water body area
    LOGGER.debug("Calculating the water cooling distance")
    pygeoprocessing.raster_map(
        op=lambda area_ha: water_cooling_distance_op(
            area_ha,
            model_variables["water_area_cooling_distance"],
            model_variables["water_area_cooling_distance_slope"],
            model_variables["water_area_saturation_ha"],
            model_variables["cell_size"],
        ),
        rasters=[file_registry["water_body_area"]],
        target_path=file_registry["water_cooling_distance"],
        target_dtype=np.float32,
        target_nodata=_INDEX_NODATA,
    )

    # Calculate the HM added by nearby water (CC_water_park)
    # NOTE raster_calculator rather than raster_map, because CC_water_park is 0
    # (not nodata) where the nearest water is out of reach
    LOGGER.debug("Calculating the heat mitigation added by nearby water")
    pygeoprocessing.raster_calculator(
        [
            (file_registry["water_area"], 1),
            (file_registry["water_distance"], 1),
            (file_registry["water_area_factor"], 1),
            (file_registry["water_shape_factor"], 1),
            (file_registry["water_cooling_distance"], 1),
            (model_variables["water_cooling_capacity"], "raw"),
        ],
        cc_water_park_op,
        file_registry["cc_water_park"],
        gdal.GDT_Float32,
        _INDEX_NODATA,
    )

    # ------------------------------------------------------------------
    # Green areas and HM
    # ------------------------------------------------------------------

    # Calculate the sigmoid weight of the surrounding green area
    # NOTE raster_calculator rather than raster_map, because nodata in the green
    # area sum counts as no green area (weight near 0), not as nodata
    LOGGER.debug("Calculating the green area sigmoid weight")
    pygeoprocessing.raster_calculator(
        [
            (file_registry["green_area_sum"], 1),
            (model_variables["green_area_sum_nodata"], "raw"),
            (model_variables["pixel_area_ha"], "raw"),
            (model_variables["green_area_threshold_ha"], "raw"),
            (model_variables["green_area_sigmoid_scale_ha"], "raw"),
        ],
        green_area_weight_op,
        file_registry["green_area_weight"],
        gdal.GDT_Float32,
        _INDEX_NODATA,
    )

    # Calculate HM from CC and the green and water park effects
    # NOTE raster_calculator rather than raster_map, because a nodata park
    # raster adds nothing to HM rather than making it nodata
    LOGGER.debug("Calculating heat mitigation")
    pygeoprocessing.raster_calculator(
        [
            (file_registry["cc"], 1),
            (file_registry["cc_park"], 1),
            (file_registry["green_area_weight"], 1),
            (file_registry["cc_water_park"], 1),
        ],
        hm_op,
        file_registry[_postprocessed("hm")],
        gdal.GDT_Float32,
        _INDEX_NODATA,
    )

    # ------------------------------------------------------------------
    # Rerun the UCM steps downstream of HM
    # ------------------------------------------------------------------
    # NOTE These follow ucm.execute after HM, writing to the post-processed outputs

    # Calculate air temperature without air mixing
    LOGGER.debug("Calculating air temperature without air mixing")
    pygeoprocessing.raster_calculator(
        [
            (args["t_ref"], "raw"),
            (file_registry[_postprocessed("hm")], 1),
            (args["uhi_max"], "raw"),
        ],
        ucm.calc_t_air_nomix_op,
        file_registry[_postprocessed("t_air_nomix")],
        gdal.GDT_Float32,
        _INDEX_NODATA,
    )

    # Mix air temperature over the averaging radius
    LOGGER.debug("Mixing air temperature")
    ucm.convolve_2d_by_exponential(
        int(np.round(args["t_air_average_radius"] / model_variables["cell_size"])),
        file_registry[_postprocessed("t_air_nomix")],
        file_registry[_postprocessed("t_air")],
    )

    LOGGER.debug("Calculating air temperature zonal statistics over the AOI")
    ucm.pickle_zonal_stats(
        file_registry["reprojected_aoi"],
        file_registry[_postprocessed("t_air")],
        file_registry[_postprocessed("t_air_aoi_stats")],
    )

    # Run the productivity valuation, if requested
    wbgt_stats_pickle = light_loss_stats_pickle = heavy_loss_stats_pickle = None
    if args["do_productivity_valuation"]:
        LOGGER.debug("Calculating work productivity loss")
        ucm.calculate_wbgt(
            args["avg_rel_humidity"],
            file_registry[_postprocessed("t_air")],
            file_registry[_postprocessed("wbgt")],
        )
        # NOTE Thresholds copied from ucm.execute (from the UCM User's Guide)
        ucm.map_work_loss(
            [31.5, 32.0, 32.5],
            file_registry[_postprocessed("wbgt")],
            file_registry[_postprocessed("light_work_loss_percent")],
        )
        ucm.map_work_loss(
            [27.5, 29.5, 31.5],
            file_registry[_postprocessed("wbgt")],
            file_registry[_postprocessed("heavy_work_loss_percent")],
        )
        wbgt_stats_pickle = file_registry[_postprocessed("wbgt_stats_pickle")]
        light_loss_stats_pickle = file_registry[
            _postprocessed("light_loss_stats_pickle")
        ]
        heavy_loss_stats_pickle = file_registry[
            _postprocessed("heavy_loss_stats_pickle")
        ]
        for raster_id, stats_pickle in [
            ("wbgt", wbgt_stats_pickle),
            ("light_work_loss_percent", light_loss_stats_pickle),
            ("heavy_work_loss_percent", heavy_loss_stats_pickle),
        ]:
            ucm.pickle_zonal_stats(
                file_registry["reprojected_aoi"],
                file_registry[_postprocessed(raster_id)],
                stats_pickle,
            )

    # Run the energy valuation, if requested
    buildings_with_stats = None
    if args["do_energy_valuation"]:
        LOGGER.debug("Calculating building energy savings")
        ucm.pickle_zonal_stats(
            file_registry["reprojected_buildings"],
            file_registry[_postprocessed("t_air")],
            file_registry[_postprocessed("t_air_stats_pickle")],
        )
        buildings_with_stats = file_registry[_postprocessed("buildings_with_stats")]
        ucm.calculate_energy_savings(
            file_registry[_postprocessed("t_air_stats_pickle")],
            args["t_ref"],
            args["uhi_max"],
            args["energy_consumption_table_path"],
            file_registry["reprojected_buildings"],
            buildings_with_stats,
        )

    # Summarise results over the AOI
    # NOTE CC itself is unchanged, so the UCM CC zonal stats are reused
    LOGGER.debug("Summarising results over the AOI")
    ucm.calculate_uhi_result_vector(
        file_registry["reprojected_aoi"],
        args["t_ref"],
        file_registry[_postprocessed("t_air_aoi_stats")],
        file_registry["cc_ref_aoi_stats"],
        wbgt_stats_pickle,
        light_loss_stats_pickle,
        heavy_loss_stats_pickle,
        buildings_with_stats,
        file_registry[_postprocessed("uhi_results")],
    )

    LOGGER.info("Post-processing complete")
    return {**ucm_file_registry, **file_registry.registry}


def _parse_model_variables(args, file_registry):
    """Parse the post-processing variables from args, applying defaults and checks.

    Args:
        args (dict): preprocessed model arguments (see ``execute``).
        file_registry (FileRegistry): file registry for ``model_spec.MODEL_SPEC``.

    Returns:
        dict: model variables: every key of ``_DEFAULT_ARGS`` (as floats, with
        defaults applied), plus the LULC-to-water-area reclass dict, the pixel
        size and area, the nodata value of the green area sum, and the halo
        used to find the nearest water.

    Raises:
        ValueError: if a post-processing argument is out of range.
    """
    model_variables = {}

    # Apply defaults to the optional post-processing args
    for arg, default in _DEFAULT_ARGS.items():
        model_variables[arg] = default if args.get(arg) is None else float(args[arg])

    # Check the post-processing args
    if model_variables["green_area_sigmoid_scale_ha"] <= 0:
        raise ValueError("green_area_sigmoid_scale_ha must be > 0")
    # NOTE HM and CC_water_park use -1 as nodata, so the water edge value must
    # stay above it
    if model_variables["water_cooling_capacity"] <= -1:
        raise ValueError("water_cooling_capacity must be > -1")
    if model_variables["water_area_cooling_distance"] <= 0:
        raise ValueError("water_area_cooling_distance must be > 0")
    if model_variables["water_area_cooling_distance_slope"] < 0:
        raise ValueError("water_area_cooling_distance_slope must be >= 0")
    if model_variables["water_shape_exponent"] < 0:
        raise ValueError("water_shape_exponent must be >= 0")
    if model_variables["water_area_min_ha"] <= 0:
        raise ValueError("water_area_min_ha must be > 0")
    if (
        model_variables["water_area_saturation_ha"]
        <= model_variables["water_area_min_ha"]
    ):
        raise ValueError(
            "water_area_saturation_ha must be greater than water_area_min_ha"
        )

    # Create the reclass dict mapping LULC codes to water areas (1) or not (0)
    biophysical_df = MODEL_SPEC.get_input(
        "biophysical_table_path"
    ).get_validated_dataframe(args["biophysical_table_path"], args=args)
    model_variables["landcover_water_area"] = (
        biophysical_df["water_area"].astype(int).to_dict()
    )

    # Get the pixel size and area of the aligned UCM rasters
    # NOTE This assumes a projected coordinate system with linear units in metres
    cc_raster_info = pygeoprocessing.get_raster_info(file_registry["cc"])
    model_variables["cell_size"] = float(np.min(np.abs(cc_raster_info["pixel_size"])))
    model_variables["pixel_area_ha"] = model_variables["cell_size"] ** 2 / 10000

    model_variables["green_area_sum_nodata"] = pygeoprocessing.get_raster_info(
        file_registry["green_area_sum"]
    )["nodata"][0]

    # Get the halo within which the nearest water is searched for: a multiple
    # of the largest possible cooling distance, D(A_sat)
    max_cooling_distance = float(
        water_cooling_distance_op(
            np.array([model_variables["water_area_saturation_ha"]], dtype=np.float32),
            model_variables["water_area_cooling_distance"],
            model_variables["water_area_cooling_distance_slope"],
            model_variables["water_area_saturation_ha"],
            model_variables["cell_size"],
        )[0]
    )
    model_variables["water_halo_m"] = (
        _WATER_HALO_COOLING_DISTANCES * max_cooling_distance
    )

    return model_variables


def _postprocessed(output_id: str) -> str:
    """Return the id of the post-processed copy of a UCM output."""
    return f"{POSTPROCESSED_PREFIX}{output_id}"


def _create_valid_mask(*arrays, nodata_value=_INDEX_NODATA):
    """Create a boolean mask of valid (non-nodata) pixels across all input arrays."""
    return np.all(
        tuple(
            ~pygeoprocessing.array_equals_nodata(array, nodata_value)
            for array in arrays
        ),
        axis=0,
    )


# ----------------------------------------------------------------------
# Water bodies and nearest water (not per-pixel, so processed in blocks)
# ----------------------------------------------------------------------
def _label_water_bodies(
    water_area_path: str, target_labels_path: str, cell_size: float
) -> tuple[np.ndarray, np.ndarray]:
    """Label water bodies and measure each body's area and landscape shape index.

    Water bodies are 8-connected groups of water pixels. They are labelled
    in three steps:

    1. Each ``pygeoprocessing.iterblocks`` block is labelled on its own, with
       provisional labels that are unique across blocks, written to a
       temporary raster. Each block also counts the pixels and boundary
       edges of each of its labels.
    2. Labels that touch across a block edge (including diagonally) are
       joined into one water body with
       ``scipy.sparse.csgraph.connected_components``, and the water bodies
       are numbered 1, 2, ...
    3. ``pygeoprocessing.raster_map`` maps the provisional labels to the
       water body numbers, in ``target_labels_path``.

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
        target_labels_path (str): path for the water body labels (int32:
            1, 2, ... on water, 0 on other pixels, nodata where
            ``water_area_path`` is nodata).
        cell_size (float): pixel size, in metres.

    Returns:
        tuple: two float32 arrays indexed by water body label (index 0 = not
        water): the area (ha) and the LSI of each water body.
    """
    raster_info = pygeoprocessing.get_raster_info(water_area_path)
    n_cols, n_rows = raster_info["raster_size"]
    temp_dir = tempfile.mkdtemp(dir=Path(target_labels_path).parent)
    try:
        provisional_path = str(Path(temp_dir) / "provisional_labels.tif")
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

        # Label each block on its own, counting pixels and boundary edges per label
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
                    local.ravel(),
                    weights=boundary_edges.ravel(),
                    minlength=n_local + 1,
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
            i = np.concatenate([pair[0] for pair in pairs])
            j = np.concatenate([pair[1] for pair in pairs])
        else:
            i = j = np.zeros(0, dtype=np.int64)
        graph = scipy.sparse.coo_matrix(
            (np.ones(len(i), dtype=np.int8), (i, j)), shape=(n_nodes, n_nodes)
        )
        _, component = scipy.sparse.csgraph.connected_components(graph, directed=False)

        # Number the water bodies 1, 2, ... (0 = not water)
        _, body_label = np.unique(component[1:], return_inverse=True)
        body_label = np.concatenate([[0], body_label + 1])

        # Measure the area and LSI of each water body
        n_bodies = int(body_label.max())
        body_pixels = np.bincount(
            body_label, weights=np.concatenate(pixel_counts), minlength=n_bodies + 1
        )
        body_edges = np.bincount(
            body_label, weights=np.concatenate(edge_counts), minlength=n_bodies + 1
        )
        water_body_area_ha = (body_pixels * cell_size**2 / 10000).astype(np.float32)
        with np.errstate(divide="ignore", invalid="ignore"):
            water_body_lsi = (
                body_edges
                * cell_size
                / (2 * np.sqrt(np.pi * body_pixels * cell_size**2))
            ).astype(np.float32)
        water_body_area_ha[0], water_body_lsi[0] = 0, 1

        # Map the provisional labels to water body labels
        # NOTE water_area is an input only so that its nodata pixels are nodata here
        LOGGER.debug("Mapping provisional labels to water body labels")
        pygeoprocessing.raster_map(
            op=lambda provisional, water_area: body_label[provisional],
            rasters=[provisional_path, water_area_path],
            target_path=target_labels_path,
            target_dtype=np.int32,
            target_nodata=_INDEX_NODATA,
        )
    finally:
        shutil.rmtree(temp_dir, ignore_errors=True)

    if n_bodies:
        LOGGER.info(
            "%d water bodies; largest %.1f ha", n_bodies, water_body_area_ha.max()
        )
    else:
        LOGGER.warning("No water areas found; the water term will be 0.")
    return water_body_area_ha, water_body_lsi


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


def _calculate_nearest_water_body(
    water_body_labels_path: str,
    cell_size: float,
    halo_m: float,
    target_distance_path: str,
    target_nearest_path: str,
):
    """Find the distance to, and the water body of, each pixel's nearest water pixel.

    The distance is between pixel centres: 0 on water, one pixel width for
    the first land pixel. Each ``pygeoprocessing.iterblocks`` block is read
    with a halo of ``halo_m``, and the nearest water pixel within it is found
    with ``scipy.ndimage.distance_transform_edt``. Every pixel whose nearest
    water is within ``halo_m`` gets the same result as a whole-raster
    calculation. Beyond ``halo_m`` both outputs are nodata, which the
    later steps read as "no water in reach".

    Args:
        water_body_labels_path (str): water body labels (1, 2, ... on water,
            0 on other pixels), from ``_label_water_bodies``.
        cell_size (float): pixel size, in metres.
        halo_m (float): search distance, in metres.
        target_distance_path (str): path for the distance (m) to the nearest
            water pixel (float32).
        target_nearest_path (str): path for the label of the water body that
            the nearest water pixel belongs to (int32).

    Returns:
        None.
    """
    halo_px = int(math.ceil(halo_m / cell_size))
    n_cols, n_rows = pygeoprocessing.get_raster_info(water_body_labels_path)[
        "raster_size"
    ]
    for target_path, target_type in [
        (target_distance_path, gdal.GDT_Float32),
        (target_nearest_path, gdal.GDT_Int32),
    ]:
        pygeoprocessing.new_raster_from_base(
            water_body_labels_path,
            target_path,
            target_type,
            [_INDEX_NODATA],
            fill_value_list=[_INDEX_NODATA],
        )

    labels_ds = gdal.OpenEx(water_body_labels_path, gdal.OF_RASTER)
    labels_band = labels_ds.GetRasterBand(1)
    distance_ds = gdal.OpenEx(target_distance_path, gdal.OF_RASTER | gdal.GA_Update)
    nearest_ds = gdal.OpenEx(target_nearest_path, gdal.OF_RASTER | gdal.GA_Update)

    for block in pygeoprocessing.iterblocks(
        (water_body_labels_path, 1), largest_block=_WATER_BLOCK_PIXELS, offset_only=True
    ):
        r0, c0 = block["yoff"], block["xoff"]
        r1, c1 = r0 + block["win_ysize"], c0 + block["win_xsize"]
        # Window = the block plus the halo, clipped to the raster
        wr0, wr1 = max(r0 - halo_px, 0), min(r1 + halo_px, n_rows)
        wc0, wc1 = max(c0 - halo_px, 0), min(c1 + halo_px, n_cols)
        core = (slice(r0 - wr0, r1 - wr0), slice(c0 - wc0, c1 - wc0))
        window_labels = labels_band.ReadAsArray(wc0, wr0, wc1 - wc0, wr1 - wr0)
        core_valid = ~pygeoprocessing.array_equals_nodata(
            window_labels[core], _INDEX_NODATA
        )

        if (window_labels > 0).any():
            distance, (rows, cols) = scipy.ndimage.distance_transform_edt(
                window_labels <= 0, sampling=cell_size, return_indices=True
            )
            nearest = window_labels[rows[core], cols[core]]
            distance = distance[core].astype(np.float32)
            del rows, cols
        else:
            nearest = np.zeros(core_valid.shape, dtype=np.int32)
            distance = np.full(core_valid.shape, np.inf, dtype=np.float32)
        del window_labels

        # Beyond the halo the nearest water may lie outside the window
        in_reach = core_valid & (distance <= halo_m)
        distance_ds.GetRasterBand(1).WriteArray(
            np.where(in_reach, distance, _INDEX_NODATA).astype(np.float32), c0, r0
        )
        nearest_ds.GetRasterBand(1).WriteArray(
            np.where(in_reach, nearest, _INDEX_NODATA).astype(np.int32), c0, r0
        )
        del distance, nearest, in_reach, core_valid

    distance_ds.FlushCache()
    nearest_ds.FlushCache()
    labels_band = labels_ds = distance_ds = nearest_ds = None


# ----------------------------------------------------------------------
# Raster operations
# ----------------------------------------------------------------------
def water_area_factor_op(
    area_ha: np.ndarray, area_min_ha: float, area_saturation_ha: float
) -> np.ndarray:
    """Calculate s(A) = clip(ln(A / A_min) / ln(A_sat / A_min), 0, 1)
    where:
        A = water body area (ha)
        A_min = area with no effect (s = 0)
        A_sat = area at and above which s = 1

    This is the form of the log fits of cooling intensity against area in
    Kang et al. (2023) and Tan et al. (2021): intensity grows by a fixed
    amount for each multiplication of area, so the gain per hectare falls as
    area grows.

    Parameters:
        area_ha (numpy.ndarray): array of water body areas (ha)
        area_min_ha (float): A_min. Must be > 0.
        area_saturation_ha (float): A_sat. Must be greater than A_min.

    Returns:
        numpy.ndarray: array of area factors (0-1)
    """
    with np.errstate(divide="ignore"):
        # NOTE float() keeps a float32 array in float32 (a NumPy float64 scalar
        # would promote it)
        s = np.log(area_ha / area_min_ha) / float(
            np.log(area_saturation_ha / area_min_ha)
        )
    return np.clip(np.nan_to_num(s, nan=0.0, neginf=0.0), 0, 1)


def water_shape_factor_op(lsi: np.ndarray, shape_exponent: float) -> np.ndarray:
    """Calculate f(LSI) = min(LSI ** -k, 1)
    where:
        LSI = landscape shape index of the water body (1 = circle)
        k = shape exponent

    Sun & Chen (2012) found that more complex water bodies (higher LSI) cool
    less strongly. At their mean LSI (1.81), the elasticity of cooling
    intensity to LSI in their regression is about -0.66, so k = 0.66 matches
    it. k = 0 turns the factor off.

    Parameters:
        lsi (numpy.ndarray): array of landscape shape index values
        shape_exponent (float): k. Must be >= 0.

    Returns:
        numpy.ndarray: array of shape factors (0-1; 1 where LSI <= 1)
    """
    if shape_exponent == 0:
        return np.ones(lsi.shape, dtype=np.float32)
    return np.minimum(np.power(np.maximum(lsi, 1.0), -shape_exponent), 1.0)


def water_cooling_distance_op(
    area_ha: np.ndarray,
    distance_1ha_m: float,
    distance_slope_m: float,
    area_saturation_ha: float,
    cell_size: float,
) -> np.ndarray:
    """Calculate D(A) = max(D_1 + k * ln(min(A, A_sat)), cell_size)
    where:
        A = water body area (ha)
        D_1 = cooling distance of a 1 ha water body (m)
        k = metres added per unit of ln(area in ha)
        A_sat = area above which the distance stops growing

    This is the form of the log fit of cooling distance against area in Tan
    et al. (2021), 178 + 61 ln(A) m. The distance is at least one pixel, so
    it is always > 0.

    Parameters:
        area_ha (numpy.ndarray): array of water body areas (ha). Areas of 0
            get the minimum distance.
        distance_1ha_m (float): D_1
        distance_slope_m (float): k
        area_saturation_ha (float): A_sat
        cell_size (float): pixel size (m); the minimum distance

    Returns:
        numpy.ndarray: array of cooling distances (m)
    """
    capped = np.clip(area_ha, 1e-12, area_saturation_ha)
    return np.maximum(distance_1ha_m + distance_slope_m * np.log(capped), cell_size)


def cc_water_park_op(
    water_area_array: np.ndarray,
    water_distance_array: np.ndarray,
    water_area_factor_array: np.ndarray,
    water_shape_factor_array: np.ndarray,
    water_cooling_distance_array: np.ndarray,
    water_cooling_capacity: float,
) -> np.ndarray:
    """Calculate CC_water_park = c * s(A) * f(LSI) * exp(-ln(1 / 0.05) * d / D(A))
    where:
        c = water cooling capacity (HM added at the edge of a compact water
            body of at least A_sat; negative for warming)
        s(A) = water area factor of the nearest water body
        f(LSI) = water shape factor of the nearest water body
        d = distance to the nearest water pixel (m)
        D(A) = cooling distance of the nearest water body (m)

    Parameters:
        water_area_array (numpy.ndarray): array of water areas, used only for
            its nodata
        water_distance_array (numpy.ndarray): array of distances to the
            nearest water (m); nodata where no water is in reach
        water_area_factor_array (numpy.ndarray): array of area factors
        water_shape_factor_array (numpy.ndarray): array of shape factors
        water_cooling_distance_array (numpy.ndarray): array of cooling
            distances (m)
        water_cooling_capacity (float): c

    Returns:
        numpy.ndarray: array of HM added by water; 0 where no water is in
        reach, nodata where water_area is nodata
    """
    result = np.full(water_area_array.shape, _INDEX_NODATA, dtype=np.float32)
    valid_mask = _create_valid_mask(water_area_array)
    result[valid_mask] = 0

    in_reach_mask = valid_mask & _create_valid_mask(
        water_distance_array,
        water_area_factor_array,
        water_shape_factor_array,
        water_cooling_distance_array,
    )
    d = water_distance_array[in_reach_mask]
    s = water_area_factor_array[in_reach_mask]
    f = water_shape_factor_array[in_reach_mask]
    cooling_distance = water_cooling_distance_array[in_reach_mask]

    result[in_reach_mask] = (
        water_cooling_capacity * s * np.exp(-_WATER_DECAY_RATE * d / cooling_distance)
    ) * f

    return result


def green_area_weight_op(
    green_area_sum_array: np.ndarray,
    green_area_sum_nodata: float | None,
    pixel_area_ha: float,
    threshold_ha: float,
    scale_ha: float,
) -> np.ndarray:
    """Calculate w_green = 1 / (1 + exp(-(A_green - threshold) / scale))
    where:
        A_green = green area within the green area cooling distance (ha)
        threshold = green area at which the weight is 0.5 (ha)
        scale = logistic scale (ha)

    Parameters:
        green_area_sum_array (numpy.ndarray): array of green pixel counts
            within the cooling distance. Nodata counts as no green area.
        green_area_sum_nodata (float): nodata value of the green area sum, or None
        pixel_area_ha (float): area of one pixel (ha)
        threshold_ha (float): threshold
        scale_ha (float): scale. Must be > 0.

    Returns:
        numpy.ndarray: array of green area weights (0-1)
    """
    area_ha = green_area_sum_array.astype(np.float64) * pixel_area_ha
    if green_area_sum_nodata is not None:
        area_ha[
            pygeoprocessing.array_equals_nodata(
                green_area_sum_array, green_area_sum_nodata
            )
        ] = 0
    area_ha[~np.isfinite(area_ha)] = 0

    # NOTE Logistic written with tanh to avoid exp overflow
    return (0.5 * (1 + np.tanh((area_ha - threshold_ha) / scale_ha / 2))).astype(
        np.float32
    )


def hm_op(
    cc_array: np.ndarray,
    cc_park_array: np.ndarray,
    green_area_weight_array: np.ndarray,
    cc_water_park_array: np.ndarray,
) -> np.ndarray:
    """Calculate HM = min(CC + w_green * max(CC_park - CC, 0) + CC_water_park, 1)
    where:
        CC = cooling capacity, from the UCM
        CC_park = exponentially decayed CC of green areas, from the UCM
        w_green = green area sigmoid weight
        CC_water_park = HM added by nearby water

    This replaces ``ucm.hm_op``, which uses max(CC, CC_park) when the
    surrounding green area is at least 2 ha and CC otherwise. The water term
    is added directly rather than compared with CC, so water and surrounding
    vegetation cool together (Du et al. 2016). HM is not floored at 0, so a
    negative water term (warming) also applies to built-up pixels.

    Parameters:
        cc_array (numpy.ndarray): array of CC values
        cc_park_array (numpy.ndarray): array of CC_park values
        green_area_weight_array (numpy.ndarray): array of w_green values
        cc_water_park_array (numpy.ndarray): array of CC_water_park values

    Returns:
        numpy.ndarray: array of HM values; nodata where CC is nodata. Where a
        park array is nodata, that term adds nothing.
    """
    result = np.full(cc_array.shape, _INDEX_NODATA, dtype=np.float32)
    valid_mask = _create_valid_mask(cc_array)

    def _valid_or_zero(park_array):
        # Where the park array is nodata, that term adds nothing
        park_valid_mask = _create_valid_mask(park_array) & np.isfinite(park_array)
        return np.where(park_valid_mask, park_array, 0)

    green_uplift = np.maximum(_valid_or_zero(cc_park_array) - cc_array, 0)
    hm = (
        cc_array
        + green_area_weight_array * green_uplift
        + _valid_or_zero(cc_water_park_array)
    )
    result[valid_mask] = np.minimum(hm[valid_mask], 1)

    return result


@validation.invest_validator
def validate(args, limit_to=None):
    return validation.validate(args, MODEL_SPEC)
