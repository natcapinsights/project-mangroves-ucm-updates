"""Sigmoid green-area and water-area post-processing for the InVEST UCM.

``execute`` runs the stock InVEST Urban Cooling Model (UCM), then recomputes
the heat mitigation (HM) index and everything downstream of it.

Stock UCM uses a hard 2 ha threshold. A pixel takes ``max(CC, CC_park)`` if
the green area within the cooling distance is at least 2 ha, and ``CC``
otherwise. Here the threshold is replaced by a sigmoid weight, and the same
calculation is applied to water areas (the ``water_area`` column of the
biophysical table)::

    w_x   = 1 / (1 + exp(-(A_x - threshold_x) / scale_x))    x = green, water
    green = w_green * max(CC_park       - CC, 0)
    water = w_water * max(CC_water_park - CC, 0)
    HM    = min(CC + green + water, 1)

``A_x`` is the green (or water) area in hectares within
``{green,water}_area_cooling_distance``. Green and water areas each have
their own threshold and scale (``{green,water}_area_threshold_ha`` and
``{green,water}_area_sigmoid_scale_ha``).

``CC_water_park`` is built the same way UCM builds ``CC_park``, except that
the masked raster is ``water_cooling_capacity`` on water pixels and 0
elsewhere, rather than the UCM CC. It is spread with an exponential kernel
over ``water_area_cooling_distance``. HM matches stock
InVEST when there are no water areas, ``green_area_threshold_ha`` is 2, and
``green_area_sigmoid_scale_ha -> 0``. The only exception is pixels whose
green area is exactly 2 ha, where the weight is 0.5 rather than 1.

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
import pygeoprocessing.kernels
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
_DEFAULT_WATER_AREA_THRESHOLD_HA = 0.03
_DEFAULT_WATER_AREA_SIGMOID_SCALE_HA = 0.5
_DEFAULT_WATER_CC = 0.95
_DEFAULT_WATER_COOLING_DISTANCE = 100.0


def execute(args: dict[str, Any]) -> dict[str, Any]:
    """Run the UCM, then recompute HM with sigmoid green and water areas.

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
        args['water_area_threshold_ha'] (float): (optional) as
            ``green_area_threshold_ha``, for water areas. Defaults to 0.03,
            between the areas at which the log fits of Kang et al. (2023) and
            Tan et al. (2021) reach zero cooling.
        args['water_area_sigmoid_scale_ha'] (float): (optional) as
            ``green_area_sigmoid_scale_ha``, for water areas. Defaults to 0.5.
        args['water_cooling_capacity'] (float): (optional) cooling capacity
            (0-1) given to every water area pixel. It replaces the UCM CC of
            water pixels when building ``CC_water_park``. Defaults to 0.95.
        args['water_area_cooling_distance'] (float): (optional) distance, in
            metres, over which water areas have a cooling effect. It is used
            for ``CC_water_park`` and the water area sum, in place of
            ``green_area_cooling_distance``. Defaults to 100.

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
    # Water areas: the same steps UCM uses for green areas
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

    # Water areas take the fixed water cooling capacity, everything else 0
    water_cc = _default(args["water_cooling_capacity"], _DEFAULT_WATER_CC)
    pygeoprocessing.raster_calculator(
        [(reg["water_area"], 1), (water_cc, "raw")],
        _water_cc_op,
        reg["water_cc"],
        gdal.GDT_Float32,
        TARGET_NODATA,
    )
    water_kernel_dist = int(
        np.round(
            _default(
                args["water_area_cooling_distance"], _DEFAULT_WATER_COOLING_DISTANCE
            )
            / cell_size
        )
    )
    ucm.convolve_2d_by_exponential(
        water_kernel_dist, reg["water_cc"], reg["cc_water_park"]
    )
    # Count water pixels within the water cooling distance, as UCM does for
    # green areas
    pygeoprocessing.kernels.dichotomous_kernel(
        target_kernel_path=reg["water_area_kernel"],
        max_distance=water_kernel_dist,
        normalize=False,
    )
    pygeoprocessing.convolve_2d(
        (reg["water_area"], 1),
        (reg["water_area_kernel"], 1),
        reg["water_area_sum"],
        ignore_nodata_and_edges=True,
        working_dir=args["workspace_dir"],
    )

    # ------------------------------------------------------------------
    # Sigmoid weights and HM
    # ------------------------------------------------------------------
    sigmoid_defaults = {
        "green": (_DEFAULT_GREEN_AREA_THRESHOLD_HA, _DEFAULT_GREEN_AREA_SIGMOID_SCALE_HA),
        "water": (_DEFAULT_WATER_AREA_THRESHOLD_HA, _DEFAULT_WATER_AREA_SIGMOID_SCALE_HA),
    }
    for area, (default_threshold_ha, default_scale_ha) in sigmoid_defaults.items():
        area_sum_key, weight_key = f"{area}_area_sum", f"{area}_area_weight"
        threshold_ha = _default(args[f"{area}_area_threshold_ha"], default_threshold_ha)
        scale_ha = _default(args[f"{area}_area_sigmoid_scale_ha"], default_scale_ha)
        nodata = pygeoprocessing.get_raster_info(reg[area_sum_key])["nodata"][0]
        pygeoprocessing.raster_calculator(
            [
                (reg[area_sum_key], 1),
                (nodata, "raw"),
                (pixel_area_ha, "raw"),
                (threshold_ha, "raw"),
                (scale_ha, "raw"),
            ],
            _sigmoid_weight_op,
            reg[weight_key],
            gdal.GDT_Float32,
            TARGET_NODATA,
        )

    pygeoprocessing.raster_calculator(
        [
            (reg["cc"], 1),
            (reg["cc_park"], 1),
            (reg["green_area_weight"], 1),
            (reg["cc_water_park"], 1),
            (reg["water_area_weight"], 1),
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


def _water_cc_op(water_area: np.ndarray, water_cc: float) -> np.ndarray:
    """Give water area pixels a fixed cooling capacity.

    Args:
        water_area (numpy.ndarray): 1 where the LULC is a water area, 0 where
            it is not, ``TARGET_NODATA`` where LULC is nodata.
        water_cc (float): cooling capacity to give water area pixels.

    Returns:
        numpy.ndarray: float32 array that is ``water_cc`` on water areas, 0
        elsewhere, and ``TARGET_NODATA`` where ``water_area`` is nodata.
    """
    result = np.full(water_area.shape, TARGET_NODATA, dtype=np.float32)
    valid = ~pygeoprocessing.array_equals_nodata(water_area, TARGET_NODATA)
    result[valid] = np.where(water_area[valid] == 1, water_cc, 0)
    return result


def _sigmoid_weight_op(
    area_sum: np.ndarray,
    area_sum_nodata: float | None,
    pixel_area_ha: float,
    threshold_ha: float,
    scale_ha: float,
) -> np.ndarray:
    """Calculate the sigmoid weight of the surrounding green or water area.

    ``w = 1 / (1 + exp(-(area_ha - threshold_ha) / scale_ha))``

    Args:
        area_sum (numpy.ndarray): number of green (or water) pixels within
            the cooling distance.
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
    w_water: np.ndarray,
) -> np.ndarray:
    """Calculate HM from CC and the weighted green and water park effects.

    ``HM = min(CC + w_green * max(CC_park - CC, 0)
    + w_water * max(CC_water_park - CC, 0), 1)``

    This replaces ``ucm.hm_op``, which uses ``max(CC, CC_park)`` when the
    surrounding green area is at least 2 ha and ``CC`` otherwise.

    Args:
        cc (numpy.ndarray): cooling capacity from the UCM.
        cc_park (numpy.ndarray): exponentially decayed CC of green areas,
            from the UCM.
        w_green (numpy.ndarray): green area sigmoid weight (0-1).
        cc_water_park (numpy.ndarray): exponentially decayed CC of water
            areas.
        w_water (numpy.ndarray): water area sigmoid weight (0-1).

    Returns:
        numpy.ndarray: float32 HM. It is ``TARGET_NODATA`` where ``cc`` is
        nodata. Where a park raster is nodata, that term adds nothing.
    """
    result = np.full(cc.shape, TARGET_NODATA, dtype=np.float32)
    valid = ~pygeoprocessing.array_equals_nodata(cc, TARGET_NODATA)

    def _uplift(park: np.ndarray) -> np.ndarray:
        # Where the park raster is nodata, there is no uplift (as in ucm.hm_op)
        park_valid = ~pygeoprocessing.array_equals_nodata(park, TARGET_NODATA)
        park_valid &= np.isfinite(park)
        return np.where(park_valid, np.maximum(park - cc, 0), 0)

    hm = cc + w_green * _uplift(cc_park) + w_water * _uplift(cc_water_park)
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
