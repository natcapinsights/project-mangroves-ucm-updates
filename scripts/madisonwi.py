"""Run the InVEST Urban Cooling Model and water-body post-processing for Madison, WI.

The AOI is the extent of the WSC air temperature stations (see
``scripts/validate_madisonwi.py``), buffered and projected to a UTM CRS, so the
model covers every station.

Usage::

    python scripts/madisonwi.py [configs/madisonwi.yml]
"""

import argparse
import logging
import sys
from pathlib import Path

import geopandas as gpd
import pandas as pd
import yaml
from shapely.geometry import box

import nci
import nci_data_library
from nci_data_library.models import UCM
import data_extractor

# src/ is not a package: its modules import each other by name (e.g.
# ``from model_spec import ...``), so put src/ itself on the path.
REPO_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_DIR / "src"))
import waterbody_postprocessing  # noqa: E402

LOGGER = logging.getLogger(__name__)

DEFAULT_CONFIG = REPO_DIR / "configs" / "madisonwi.yml"
STATIONS_FILENAME = "WSC_Station_locations.csv"

# Post-processing args passed through from the config when set
POSTPROCESSING_KEYS = (
    "green_area_threshold_ha",
    "green_area_sigmoid_scale_ha",
    "water_cooling_capacity",
    "water_area_cooling_distance",
    "water_area_cooling_distance_slope",
    "water_shape_exponent",
    "water_area_min_ha",
    "water_area_saturation_ha",
)


def load_config(config_path: str | Path) -> dict:
    """Read a YAML config file."""
    with open(config_path) as f:
        return yaml.safe_load(f)


def make_station_aoi(
    stations_csv: Path, aoi_path: Path, buffer_m: float, crs: str
) -> Path:
    """Write an AOI covering the stations' bounding box plus a buffer.

    Args:
        stations_csv (Path): station table with LATITUDE and LONGITUDE columns.
        aoi_path (Path): output GeoPackage. Kept if it already exists.
        buffer_m (float): buffer around the station bounding box, in metres.
        crs (str): projected CRS of the AOI (e.g. "EPSG:32616").

    Returns:
        Path: ``aoi_path``.
    """
    if aoi_path.exists():
        return aoi_path
    stations = pd.read_csv(stations_csv)
    points = gpd.GeoSeries(
        gpd.points_from_xy(stations["LONGITUDE"], stations["LATITUDE"]),
        crs="EPSG:4326",
    ).to_crs(crs)
    aoi = gpd.GeoDataFrame(
        {"name": ["madisonwi_wsc_stations"]},
        geometry=[box(*points.total_bounds).buffer(buffer_m, join_style="mitre")],
        crs=crs,
    )
    aoi_path.parent.mkdir(parents=True, exist_ok=True)
    aoi.to_file(aoi_path, driver="GPKG")
    return aoi_path


def biophysical_table_with_water(
    table_path: Path, data_folder: Path, water_lucodes: list[int]
) -> Path:
    """Return a biophysical table with a 'water_area' column.

    If ``table_path`` already has the column it is returned unchanged.
    Otherwise a copy is written to ``data_folder`` with ``water_area`` = 1 for
    ``water_lucodes`` and 0 for every other class.
    """
    table = pd.read_csv(table_path, encoding="utf-8-sig")
    if "water_area" in table.columns:
        return table_path
    table["water_area"] = table["lucode"].isin(water_lucodes).astype(int)
    target = data_folder / f"{table_path.stem}_water_area.csv"
    table.to_csv(target, index=False)
    LOGGER.warning(
        "%s has no 'water_area' column; wrote %s with water_area = 1 for"
        " lucodes %s",
        table_path,
        target,
        water_lucodes,
    )
    return target


def build_ucm_args(config: dict) -> dict:
    """Download the Madison data and build the post-processing args.

    Returns:
        dict: args for ``waterbody_postprocessing.execute``.
    """
    data_folder = Path(config["data_folder"])
    target_folder = Path(config["target_folder"])
    data_folder.mkdir(parents=True, exist_ok=True)

    aoi_vector_path = make_station_aoi(
        Path(config["validation"]["data_folder"]) / STATIONS_FILENAME,
        data_folder / "aoi_wsc-stations_buffer.gpkg",
        float(config.get("aoi_buffer_m", 3000)),
        config.get("aoi_crs", "EPSG:32616"),
    )
    lulc_raster_path = data_extractor.get_esa_worldcover(
        aoi_vector_path,
        "madisonwi",
        data_folder,
        year=int(config.get("esa_worldcover_year", 2021)),
    )
    biophysical_table_path = biophysical_table_with_water(
        Path(config["biophysical_table_path"]),
        data_folder,
        config.get("water_lucodes", [80]),
    )

    ucm_input_args = {
        "workspace_dir": str(target_folder),
        "lulc": str(lulc_raster_path),
        "aoi_vector_path": str(aoi_vector_path),
        "bio-table": str(biophysical_table_path),
        "t_ref": 0,  # placeholder, set from the temperature raster below
        "uhi_max": 0,  # placeholder, set from the UHI raster below
    }
    ucm_args = nci_data_library.model_package_downloaders.get_model_data(
        UCM,
        aoi_vector_path,
        data_folder,
        model_args=ucm_input_args,
    ) # TODO Update to new data library method

    # t_ref and uhi_max from the downloaded rasters
    ucm_args["t_ref"] = str(
        nci_data_library.tools.get_raster_min(ucm_args["temperature_raster_path"])
    ) # TODO Update to new data library method
    ucm_args["uhi_max"] = str(
        nci_data_library.tools.get_raster_max(ucm_args["uhi_magnitude_raster_path"])
    ) # TODO Update to new data library method

    # Fill gaps in ET0 (e.g. over water) with the nearest value
    ref_et0_raster_path = Path(ucm_args["ref_eto_raster_path"])
    interpolated_et0_raster = ref_et0_raster_path.with_stem(
        f"{ref_et0_raster_path.stem}_interpolated_nearest"
    )
    if not interpolated_et0_raster.exists():
        nci.raster.interpolate_raster(
            ref_et0_raster_path,
            interpolated_et0_raster,
            aoi_vector_path=aoi_vector_path,
            fill_value=0,
            target_nodata=0,
        )
    ucm_args["ref_eto_raster_path"] = str(interpolated_et0_raster)

    for key in POSTPROCESSING_KEYS:
        if config.get(key) is not None:
            ucm_args[key] = config[key]
    return ucm_args


def main(config_path: str | Path = DEFAULT_CONFIG) -> dict:
    """Run the UCM and post-processing for Madison.

    Returns:
        dict: the merged UCM and post-processing file registry.
    """
    config = load_config(config_path)
    ucm_args = build_ucm_args(config)
    LOGGER.info("Running the Urban Cooling Model and post-processing...")
    file_registry = waterbody_postprocessing.execute(ucm_args)
    LOGGER.info("Workflow completed. Workspace: %s", ucm_args["workspace_dir"])
    return file_registry


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format=nci.LOGGER_FORMAT)
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("config", nargs="?", default=DEFAULT_CONFIG)
    main(parser.parse_args().config)
