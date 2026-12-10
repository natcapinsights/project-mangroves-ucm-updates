"""Model spec for the UCM with sigmoid green-area and distance-decay water-area cooling.

The spec extends the InVEST Urban Cooling Model (UCM) spec. It:

* keeps every UCM input, adds a ``water_area`` column to the biophysical
  table, and adds inputs for the green sigmoid weight and the water
  area, distance and shape terms;
* keeps every UCM output, so the file registry also points at the UCM
  intermediates; and
* adds post-processed copies of the outputs that change (HM onwards) in a
  ``POSTPROCESSING_DIR`` subfolder, plus the new water-area intermediates.
"""

from natcap.invest import gettext
from natcap.invest import spec
from natcap.invest.spec import u
from natcap.invest.urban_cooling_model import MODEL_SPEC as UCM_SPEC

# Folder (relative to the workspace) that holds the post-processed outputs
POSTPROCESSING_DIR = "postprocessing"
# Prefix added to the ids of UCM outputs that are recomputed by post-processing
POSTPROCESSED_PREFIX = "postprocessed_"

# ----------------------------------------------------------------------
# Inputs
# ----------------------------------------------------------------------
_ucm_biophysical = UCM_SPEC.get_input("biophysical_table_path")
_biophysical = _ucm_biophysical.model_copy(
    deep=True,
    update={
        "columns": [
            *_ucm_biophysical.columns,
            spec.BooleanInput(
                id="water_area",
                about=gettext(
                    "Enter 1 to indicate that the LULC is considered a water area."
                    " Enter 0 to indicate that the LULC is not considered a water"
                    " area. Mirrors the 'green_area' column."
                ),
            ),
        ]
    },
)


_new_inputs = [
    spec.NumberInput(
        id="green_area_threshold_ha",
        name=gettext("green area threshold"),
        about=gettext(
            "Surrounding green area at which the green sigmoid weight is 0.5."
            " InVEST uses a hard threshold of 2 ha. Defaults to 2."
        ),
        units=u.hectare,
        expression="value >= 0",
        required=False,
    ),
    spec.NumberInput(
        id="green_area_sigmoid_scale_ha",
        name=gettext("green area sigmoid scale"),
        about=gettext(
            "Logistic scale of the green sigmoid weight. Smaller values give a"
            " sharper transition, approaching the InVEST hard threshold as it"
            " goes to 0. Defaults to 0.5."
        ),
        units=u.hectare,
        expression="value > 0",
        required=False,
    ),
    spec.RatioInput(
        id="water_cooling_capacity",
        name=gettext("water cooling capacity"),
        about=gettext(
            "Heat mitigation added at the edge of a compact water body at"
            " least 'water area saturation' in area. It is added on top of the"
            " local cooling capacity and the green area effect. A negative"
            " value makes water warm its surroundings instead (e.g. at night),"
            " and HM can then fall below 0. Defaults to 0.95."
        ),
        units=None,
        required=False,
    ),
    spec.NumberInput(
        id="water_area_cooling_distance",
        name=gettext("water cooling distance"),
        about=gettext(
            "Cooling distance of a 1 ha water body: the distance from the"
            " water edge at which its cooling effect has decayed to 5% of its"
            " edge value. Defaults to 180."
        ),
        units=u.meter,
        expression="value > 0",
        required=False,
    ),
    spec.NumberInput(
        id="water_area_cooling_distance_slope",
        name=gettext("water cooling distance slope"),
        about=gettext(
            "Metres added to the water cooling distance for each unit of"
            " ln(water body area in ha). 0 gives one fixed distance for every"
            " water body. Defaults to 60."
        ),
        units=u.meter,
        expression="value >= 0",
        required=False,
    ),
    spec.NumberInput(
        id="water_shape_exponent",
        name=gettext("water shape exponent"),
        about=gettext(
            "Exponent k of the water shape factor LSI^-k, which reduces the"
            " cooling strength of complex water bodies. 0 turns it off;"
            " 0.66 matches Sun & Chen (2012). Defaults to 0."
        ),
        units=u.none,
        expression="value >= 0",
        required=False,
    ),
    spec.NumberInput(
        id="water_area_min_ha",
        name=gettext("minimum water body area"),
        about=gettext(
            "Water body area at or below which a water body has no cooling"
            " effect. Defaults to 0.03."
        ),
        units=u.hectare,
        expression="value > 0",
        required=False,
    ),
    spec.NumberInput(
        id="water_area_saturation_ha",
        name=gettext("water area saturation"),
        about=gettext(
            "Water body area at and above which the cooling strength and"
            " distance stop growing. Between the minimum area and this area,"
            " they grow with the logarithm of area. Must be greater than the"
            " minimum water body area. Defaults to 1000."
        ),
        units=u.hectare,
        expression="value > 0",
        required=False,
    ),
]

_inputs = [
    _biophysical if i.id == "biophysical_table_path" else i for i in UCM_SPEC.inputs
] + _new_inputs

# ----------------------------------------------------------------------
# Outputs
# ----------------------------------------------------------------------
# UCM outputs that change once HM changes. Each gets a copy in the
# post-processing folder (mirroring the UCM layout) with a prefixed id.
_RECOMPUTED_OUTPUT_IDS = [
    "hm",
    "t_air_nomix",
    "t_air",
    "t_air_aoi_stats",
    "wbgt",
    "light_work_loss_percent",
    "heavy_work_loss_percent",
    "wbgt_stats_pickle",
    "light_loss_stats_pickle",
    "heavy_loss_stats_pickle",
    "t_air_stats_pickle",
    "buildings_with_stats",
    "uhi_results",
]
_postprocessed_outputs = [
    UCM_SPEC.get_output(output_id).model_copy(
        deep=True,
        update={
            "id": f"{POSTPROCESSED_PREFIX}{output_id}",
            "path": f"{POSTPROCESSING_DIR}/{UCM_SPEC.get_output(output_id).path}",
        },
    )
    for output_id in _RECOMPUTED_OUTPUT_IDS
]


def _intermediate_raster_output(output_id: str, filename: str, about: str):
    """Make a float raster output in the post-processing intermediate folder."""
    return spec.SingleBandRasterOutput(
        id=output_id,
        path=f"{POSTPROCESSING_DIR}/intermediate/{filename}",
        about=gettext(about),
        data_type=float,
        units=None,
    )


_new_outputs = [
    _intermediate_raster_output(
        "water_area",
        "water_area.tif",
        "Map of which pixels are water areas (from the 'water_area' column).",
    ),
    spec.SingleBandRasterOutput(
        id="water_body_labels",
        path=f"{POSTPROCESSING_DIR}/intermediate/water_body_labels.tif",
        about=gettext(
            "Water body number (1, 2, ...) of each water pixel; 0 on other"
            " pixels."
        ),
        data_type=int,
        units=None,
    ),
    _intermediate_raster_output(
        "water_distance",
        "water_distance.tif",
        "Distance (m) to the nearest water pixel; 0 on water. Nodata beyond"
        " 3 times the largest water cooling distance.",
    ),
    spec.SingleBandRasterOutput(
        id="nearest_water_body",
        path=f"{POSTPROCESSING_DIR}/intermediate/nearest_water_body.tif",
        about=gettext(
            "Number of the water body that the nearest water pixel belongs to"
            " (as in water_body_labels). Nodata beyond 3 times the largest"
            " water cooling distance."
        ),
        data_type=int,
        units=None,
    ),
    _intermediate_raster_output(
        "water_body_area",
        "water_body_area.tif",
        "Area (ha) of the water body that the nearest water pixel belongs to."
        " Nodata beyond 3 times the largest water cooling distance.",
    ),
    _intermediate_raster_output(
        "water_area_factor",
        "water_area_factor.tif",
        "Log area factor (0-1) of the nearest water body. Nodata beyond"
        " 3 times the largest water cooling distance.",
    ),
    _intermediate_raster_output(
        "water_body_lsi",
        "water_body_lsi.tif",
        "Landscape shape index of the nearest water body (1 = circle)."
        " Nodata beyond 3 times the largest water cooling distance.",
    ),
    _intermediate_raster_output(
        "water_shape_factor",
        "water_shape_factor.tif",
        "Shape factor (0-1) of the nearest water body; 1 when turned off."
        " Nodata beyond 3 times the largest water cooling distance.",
    ),
    _intermediate_raster_output(
        "water_cooling_distance",
        "water_cooling_distance.tif",
        "Cooling distance (m) of the nearest water body. Nodata beyond"
        " 3 times the largest water cooling distance.",
    ),
    _intermediate_raster_output(
        "cc_water_park",
        "cc_water_park.tif",
        "Heat mitigation added by nearby water, decaying with distance from the"
        " water edge.",
    ),
    _intermediate_raster_output(
        "green_area_weight",
        "green_area_weight.tif",
        "Sigmoid weight (0-1) of the green area effect.",
    ),
]

MODEL_SPEC = spec.ModelSpec(
    model_id="ucm_sigmoid_water",
    model_title="Urban Cooling with sigmoid green and water areas",
    about=gettext(
        "Runs the InVEST Urban Cooling model, then recomputes the heat"
        " mitigation index with a sigmoid (rather than hard-threshold) green"
        " area effect plus a water effect that decays with distance from the"
        " water edge, and whose strength and reach grow with the logarithm"
        " of water body area. It"
        " then reruns the air temperature chain in a 'postprocessing'"
        " subfolder of the workspace."
    ),
    userguide="",
    module_name="",
    validate_spatial_overlap=True,
    different_projections_ok=True,
    input_field_order=[
        *UCM_SPEC.input_field_order,
        ["green_area_threshold_ha", "green_area_sigmoid_scale_ha"],
        ["water_cooling_capacity", "water_area_min_ha", "water_area_saturation_ha"],
        ["water_area_cooling_distance", "water_area_cooling_distance_slope"],
        ["water_shape_exponent"],
    ],
    inputs=_inputs,
    outputs=[*UCM_SPEC.outputs, *_postprocessed_outputs, *_new_outputs],
)
