"""Run InVEST Urban Cooling Model and optional waterbody post-processing."""

import logging
import sys
from pathlib import Path
import yaml
import geopandas as gpd

import nci
import nci_data_library
from nci_data_library.models import UCM
import data_extractor

# src/ is not a package: its modules import each other by name (e.g.
# ``from model_spec import ...``), so put src/ itself on the path.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import waterbody_postprocessing  # noqa: E402

logging.basicConfig(
    level=logging.DEBUG,
    format=nci.LOGGER_FORMAT,
)
LOGGER = logging.getLogger(__name__)


def download_ucm_data(data_folder: Path):

    aoi_buffer_gpkg = data_folder / "aoi_3km-buffer.gpkg"
    if not aoi_buffer_gpkg.exists():
        # Download singapore administrative boundaries using geoBoundaries
        aoi_gpkg = data_extractor.get_country_admin_boundaries_geoboundaries(
            "singapore",
            data_folder,
        )

        # Buffer 3km
        aoi_gdf = gpd.read_file(aoi_gpkg)
        aoi_gdf["geometry"] = aoi_gdf.buffer(3000)
        aoi_gdf.to_file(aoi_buffer_gpkg, driver="GPKG")

    # Extract LULC Worldcover
    lulc_raster_path = data_extractor.get_esa_worldcover(
        aoi_buffer_gpkg,
        "singapore",
        data_folder,
    )

    return aoi_buffer_gpkg, lulc_raster_path


# def main(config: str | Path) -> None:

# TODO Delete
# config = Path("configs/test.yml")
config = Path("/Users/cnootenboom/repos/project-mangroves-ucm-updates/configs/test.yml")

with open(config) as yaml_data_file:
    args = yaml.load(yaml_data_file, Loader=yaml.FullLoader)

# Workspace definition
data_folder = Path(args["data_folder"])
target_folder = Path(args["target_folder"])

# Download data
aoi_vector_path, lulc_raster_path = download_ucm_data(data_folder)

#
ucm_input_args = {
    "workspace_dir": str(target_folder),
    "lulc": str(lulc_raster_path),
    "aoi_vector_path": str(aoi_vector_path),
    "bio-table": str(args["biophysical_table_path"]),  # TODO
    "t_ref": 0,  # NOTE This is a placeholder value for extracting from the raster below
    "uhi_max": 0,  # NOTE This is a placeholder value for extracting from the raster below
}
ucm_args = nci_data_library.model_package_downloaders.get_model_data(
    UCM,
    aoi_vector_path,
    data_folder,
    model_args=ucm_input_args,
) # TODO Update to new data library method

# Extract t_ref and uhi_max from the rasters
ucm_args["t_ref"] = str(
    nci_data_library.tools.get_raster_min(ucm_args["temperature_raster_path"])
) # TODO Update to new data library method
ucm_args["uhi_max"] = str(
    nci_data_library.tools.get_raster_max(ucm_args["uhi_magnitude_raster_path"])
) # TODO Update to new data library method


# Interpolate et0
ref_et0_raster_path = Path(ucm_args["ref_eto_raster_path"])
interpolated_et0_raster = ref_et0_raster_path.with_stem(
    f"{ref_et0_raster_path.stem}_interpolated_nearest"
)
nci.raster.interpolate_raster(
    ref_et0_raster_path,
    interpolated_et0_raster,
    aoi_vector_path=aoi_vector_path,
    fill_value=0,
    target_nodata=0,
)
ucm_args["ref_eto_raster_path"] = str(interpolated_et0_raster)


# TODO Create Albedo calculation from Copernicus

# TODO Create LCZ overlay for LULC

# Sigmoid green/water area post-processing args (all optional)
for key in (
    "green_area_threshold_ha",
    "green_area_sigmoid_scale_ha",
    "water_cooling_capacity",
    "water_area_cooling_distance",
    "water_area_cooling_distance_slope",
    "water_shape_exponent",
    "water_area_min_ha",
    "water_area_saturation_ha",
):
    if args.get(key) is not None:
        ucm_args[key] = args[key]

# Run the Urban Cooling Model and post-processing
LOGGER.info("Running the Urban Cooling Model...")
file_registry = waterbody_postprocessing.execute(ucm_args)
LOGGER.info("Workflow completed. Outputs: %s", file_registry)


# if __name__ == "__main__":
#     main(config="configs/test.yml")
