"""Model spec for the UCM with sigmoid green-area and water-area cooling.

The spec extends the InVEST Urban Cooling Model (UCM) spec. It:

* keeps every UCM input, adds a ``water_area`` column to the biophysical
  table, and adds threshold and scale inputs for the green and water
  sigmoid weights;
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


def _sigmoid_inputs(area: str, default_threshold: str, default_scale: str):
    """Threshold and scale inputs for the green or water sigmoid weight."""
    return [
        spec.NumberInput(
            id=f"{area}_area_threshold_ha",
            name=gettext(f"{area} area threshold"),
            about=gettext(
                f"Surrounding {area} area at which the {area} sigmoid weight is"
                " 0.5. InVEST uses a hard threshold of 2 ha for green areas."
                f" Defaults to {default_threshold}."
            ),
            units=u.hectare,
            expression="value >= 0",
            required=False,
        ),
        spec.NumberInput(
            id=f"{area}_area_sigmoid_scale_ha",
            name=gettext(f"{area} area sigmoid scale"),
            about=gettext(
                f"Logistic scale of the {area} sigmoid weight. Smaller values"
                " give a sharper transition, approaching a hard threshold as it"
                f" goes to 0. Defaults to {default_scale}."
            ),
            units=u.hectare,
            expression="value > 0",
            required=False,
        ),
    ]


_new_inputs = [
    *_sigmoid_inputs("green", "2", "0.5"),
    *_sigmoid_inputs("water", "0.03", "0.5"),
    spec.RatioInput(
        id="water_cooling_capacity",
        name=gettext("water cooling capacity"),
        about=gettext(
            "Cooling capacity given to every water area pixel when"
            " calculating the cooling effect of nearby water. Defaults to 0.95."
        ),
        units=None,
        required=False,
    ),
    spec.NumberInput(
        id="water_area_cooling_distance",
        name=gettext("water cooling distance"),
        about=gettext(
            "Distance over which water areas have a cooling effect. Defaults"
            " to 100."
        ),
        units=u.meter,
        expression="value >= 0",
        required=False,
    ),
]

_inputs = [
    _biophysical if i.id == "biophysical_table_path" else i
    for i in UCM_SPEC.inputs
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


def _raster_output(output_id: str, filename: str, about: str):
    """Make a float raster output in the post-processing intermediate folder."""
    return spec.SingleBandRasterOutput(
        id=output_id,
        path=f"{POSTPROCESSING_DIR}/intermediate/{filename}",
        about=gettext(about),
        data_type=float,
        units=None,
    )


_new_outputs = [
    _raster_output(
        "water_area", "water_area.tif",
        "Map of which pixels are water areas (from the 'water_area' column).",
    ),
    _raster_output(
        "water_cc", "water_cc.tif",
        "The water cooling capacity on water areas, 0 elsewhere.",
    ),
    _raster_output(
        "water_area_kernel", "water_area_kernel.tif",
        "Kernel used to count water pixels within the water cooling distance.",
    ),
    _raster_output(
        "cc_water_park", "cc_water_park.tif",
        "Exponentially decayed cooling capacity of nearby water areas.",
    ),
    _raster_output(
        "water_area_sum", "water_area_sum.tif",
        "Number of water pixels within the water cooling distance.",
    ),
    _raster_output(
        "green_area_weight", "green_area_weight.tif",
        "Sigmoid weight (0-1) of the green area effect.",
    ),
    _raster_output(
        "water_area_weight", "water_area_weight.tif",
        "Sigmoid weight (0-1) of the water area effect.",
    ),
]

MODEL_SPEC = spec.ModelSpec(
    model_id="ucm_sigmoid_water",
    model_title="Urban Cooling with sigmoid green and water areas",
    about=gettext(
        "Runs the InVEST Urban Cooling model, then recomputes the heat"
        " mitigation index with a sigmoid (rather than hard-threshold) green"
        " area effect plus an analogous water area effect, and reruns the"
        " air temperature chain in a 'postprocessing' subfolder of the"
        " workspace."
    ),
    userguide="",
    module_name="",
    validate_spatial_overlap=True,
    different_projections_ok=True,
    input_field_order=[
        *UCM_SPEC.input_field_order,
        ["green_area_threshold_ha", "green_area_sigmoid_scale_ha"],
        ["water_area_threshold_ha", "water_area_sigmoid_scale_ha"],
        ["water_cooling_capacity", "water_area_cooling_distance"],
    ],
    inputs=_inputs,
    outputs=[*UCM_SPEC.outputs, *_postprocessed_outputs, *_new_outputs],
)
