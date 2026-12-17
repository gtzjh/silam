"""Check annual birch masks, seams, and NoData accounting."""

import argparse
import csv
import logging
import math
import os
from pathlib import Path
import subprocess  # ruff: ignore[suspicious-subprocess-import]
import sys
import tempfile

import geopandas
from netCDF4 import Dataset
from netCDF4 import num2date
import numpy as np
from pyproj import Transformer
import rasterio
from rasterio.transform import from_origin
from rasterio.transform import rowcol
from rasterio.warp import transform_bounds
import shapely
from shapely.geometry import box

EARLY_YEAR, LATE_YEAR = 2020, 2021
WEST_ZONE, EAST_ZONE = 32, 33
AREA_CRS = 3035
GRID_ROW = 35
BIRCH_CLASS = 2
BIRCH_PROBABILITY_BAND = 2
CLASS_BAND = 6
PREDICTION_NODATA = -32768
SHA256_HEX_LENGTH = 64
AREA_CLOSURE_TOLERANCE = 0.001

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("acceptance", choices=["A6"])
parser.parse_args()
logging.basicConfig(
    level=logging.INFO, format="%(message)s", stream=sys.stdout
)
logger = logging.getLogger(__name__)

source = Path(os.environ["S"]).resolve()
data = Path(os.environ["D"])
run = Path(os.environ["R"])
images = Path(os.environ["IMG"])
if Path.cwd() != source:
    message = f"Run A6 from {source}"
    raise AssertionError(message)
command = [sys.executable, "-B", "preprocessing/03_prepare_birch_map.py"]
checks = run / "checks" / "A6"
checks.mkdir(parents=True, exist_ok=True)
fixture = Path(tempfile.mkdtemp(prefix="a06_seam-", dir=checks))
logger.info("A6 evidence: %s", fixture)

lon = 8.525 + 0.05 * np.arange(120)
lat = 47.025 + 0.05 * np.arange(80)
grid_lon, grid_lat = np.meshgrid(lon, lat)
project = Transformer.from_crs(4326, AREA_CRS, always_xy=True)
grid = shapely.box(
    grid_lon - 0.025, grid_lat - 0.025, grid_lon + 0.025, grid_lat + 0.025
)
grid = shapely.transform(
    shapely.segmentize(grid, 0.0025), project.transform, interleaved=False
)
areas = shapely.area(grid)
columns = (69, 70)
state_pieces = []
for column in columns:
    x, y = grid[GRID_ROW, column].centroid.coords[0]
    # Each region covers one tenth of a model cell.
    # The class is uniform within each region, including its cut pixels.
    width = 1450.0
    height = areas[GRID_ROW, column] / (10 * width)
    state_pieces.extend(
        [
            box(x - 1500, y + 500, x - 1500 + width, y + 500 + height),
            box(x + 50, y + 500, x + 50 + width, y + 500 + height),
            box(x - width / 2, y - 1900, x + width / 2, y - 1900 + height),
        ]
    )
state = shapely.union_all(state_pieces)
fixture_state_areas = shapely.area(shapely.intersection(grid, state))
if np.count_nonzero(fixture_state_areas) != len(columns):
    message = "Synthetic state must occupy two grid cells"
    raise AssertionError(message)
np.testing.assert_allclose(
    fixture_state_areas[GRID_ROW, list(columns)]
    / areas[GRID_ROW, list(columns)],
    0.3,
)

synthetic: dict[str, np.ndarray] = {}
small_nodata = {
    "unknown_cloud": 10,
    "unknown_lulc_gap": 0,
    "unknown_forest": 2,
}
for scenario, year, expected, error in [
    ("class_and_seam", EARLY_YEAR, [0.2, 0.1], None),
    ("other_year", LATE_YEAR, [0.1, 0.2], None),
    ("changed_probability", EARLY_YEAR, [0.2, 0.1], None),
    ("known_nonforest", EARLY_YEAR, [0.2, 0.1], None),
    ("unknown_cloud", EARLY_YEAR, None, None),
    ("unknown_lulc_gap", LATE_YEAR, None, None),
    ("unknown_forest", EARLY_YEAR, None, None),
    ("seam_cut", EARLY_YEAR, None, None),
    ("conflicting_duplicate", EARLY_YEAR, None, "conflict"),
    ("wrong_year", EARLY_YEAR, None, "year"),
    (
        "missing_prediction",
        EARLY_YEAR,
        None,
        "missing or failed prediction tile",
    ),
    ("uncovered_state", EARLY_YEAR, None, "footprint"),
]:
    root = fixture / scenario
    mapping = root / "LargeImages"
    fixture_images = mapping / "predictions" / "fixture"
    analysis = mapping / "analysis"
    analysis.mkdir(parents=True)
    static = root / "inputs" / "static"
    static.mkdir(parents=True)
    fixture_state = state
    if scenario == "seam_cut":
        fixture_state = shapely.transform(
            shapely.segmentize(box(11.9996, 48.77, 12.0004, 48.78), 0.00005),
            project.transform,
            interleaved=False,
        )
    geopandas.GeoDataFrame(
        {"AGS": ["09"]}, geometry=[fixture_state], crs=AREA_CRS
    ).to_file(static / "bayern.gpkg", driver="GPKG", index=False)

    records = []
    footprints = []
    expected_unknown_area = 0.0
    for zone, name in [
        (WEST_ZONE, "west.tif"),
        (EAST_ZONE, "east.tif"),
        (WEST_ZONE, "west-copy.tif"),
    ]:
        epsg = 32600 + zone
        east_limit = 12.0 if scenario == "uncovered_state" else 12.06
        west, south, east, north = transform_bounds(
            "EPSG:4326", f"EPSG:{epsg}", 11.94, 48.744, east_limit, 48.806
        )
        west = math.floor(west / 10) * 10
        north = math.ceil(north / 10) * 10
        width = math.ceil((east - west) / 10)
        height = math.ceil((north - south) / 10)
        bounds = (west, north - 10 * height, west + 10 * width, north)
        tile_transform = from_origin(west, north, 10, 10)
        tile_profile = {
            "driver": "GTiff",
            "width": width,
            "height": height,
            "crs": f"EPSG:{epsg}",
            "transform": tile_transform,
            "compress": "deflate",
        }
        tile_year = (
            str(LATE_YEAR)
            if scenario == "wrong_year" and name == "west.tif"
            else str(year)
        )
        records.append(
            {"TILE": name, "YEAR": tile_year, "UTM": f"{zone}N", "ERR": 0}
        )
        footprints.append(box(*bounds))
        if scenario == "missing_prediction" and name == "east.tif":
            continue

        transformer = Transformer.from_crs(4326, epsg, always_xy=True)
        _, northing = transformer.transform(
            lon[columns[zone - WEST_ZONE]], lat[GRID_ROW]
        )
        above_center = north - 10 * (np.arange(height) + 0.5) > northing
        birch_on_north = (zone == WEST_ZONE) == (year == EARLY_YEAR)
        labels = np.where(
            above_center == birch_on_north, BIRCH_CLASS, 0
        ).astype("int16")
        labels = np.broadcast_to(labels[:, None], (height, width)).copy()
        if zone == WEST_ZONE and (
            scenario == "known_nonforest" or scenario in small_nodata
        ):
            original_lulc = np.where(labels == BIRCH_CLASS, 2, 5).astype(
                "uint8"
            )
            if scenario == "known_nonforest":
                original_lulc[:, : width // 2][
                    labels[:, : width // 2] == 0
                ] = 11
                labels[labels == 0] = PREDICTION_NODATA
            else:
                # Remove one interior birch pixel in the western cell.
                piece = state_pieces[0 if year == EARLY_YEAR else 2]
                to_utm = Transformer.from_crs(AREA_CRS, epsg, always_xy=True)
                easting, northing = to_utm.transform(
                    piece.centroid.x, piece.centroid.y
                )
                pixel_row, pixel_column = rowcol(
                    tile_transform, easting, northing
                )
                left, top = tile_transform * (pixel_column, pixel_row)
                to_area = Transformer.from_crs(epsg, AREA_CRS, always_xy=True)
                missing_pixel = shapely.transform(
                    box(left, top - 10, left + 10, top),
                    to_area.transform,
                    interleaved=False,
                )
                if (
                    not piece.covers(missing_pixel)
                    or labels[pixel_row, pixel_column] != BIRCH_CLASS
                ):
                    message = f"{scenario}: missing pixel outside birch region"
                    raise AssertionError(message)
                expected_unknown_area = missing_pixel.area
                original_lulc[pixel_row, pixel_column] = small_nodata[scenario]
                labels[pixel_row, pixel_column] = PREDICTION_NODATA
            if name == "west.tif":
                lulc = mapping / "LULC" / f"32U_{year}.tif"
                lulc.parent.mkdir()
                with rasterio.open(
                    lulc,
                    "w",
                    count=1,
                    dtype="uint8",
                    nodata=0,
                    **tile_profile,
                ) as land_cover:
                    land_cover.write(original_lulc, 1)
        if scenario == "seam_cut":
            labels.fill(BIRCH_CLASS if zone == WEST_ZONE else 0)
        if scenario == "conflicting_duplicate" and name == "west-copy.tif":
            labels = np.where(labels == BIRCH_CLASS, 0, BIRCH_CLASS).astype(
                "int16"
            )

        path = fixture_images / str(year) / f"{zone}N" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        with rasterio.open(
            path,
            "w",
            count=CLASS_BAND,
            dtype="int16",
            nodata=PREDICTION_NODATA,
            tiled=True,
            blockxsize=128,
            blockysize=128,
            **tile_profile,
        ) as tile:
            for band, description in enumerate(
                [
                    "probability_Alnus",
                    "probability_Betula",
                    "probability_Fagus",
                    "probability_Populus",
                    "probability_background",
                    "predicted_class",
                ],
                1,
            ):
                tile.set_band_description(band, description)
                if band == CLASS_BAND:
                    tile.write(labels, band)
                else:
                    probability = np.zeros_like(labels)
                    if band == BIRCH_PROBABILITY_BAND:
                        probability[labels == 0] = 10000
                        if scenario == "changed_probability":
                            probability.fill(5000)
                    probability[labels == PREDICTION_NODATA] = (
                        PREDICTION_NODATA
                    )
                    tile.write(probability, band)
            tile.update_tags(
                model_group="tree",
                source_tile_path=path.relative_to(fixture_images).as_posix(),
            )
    geometries = (
        geopandas.GeoSeries(footprints[:1], crs=32632).to_crs(4326).tolist()
    )
    geometries += (
        geopandas.GeoSeries(footprints[1:2], crs=32633).to_crs(4326).tolist()
    )
    geometries += (
        geopandas.GeoSeries(footprints[2:], crs=32632).to_crs(4326).tolist()
    )
    geopandas.GeoDataFrame(records, geometry=geometries, crs=4326).to_file(
        analysis / f"tile_label_counts_{year}.shp", index=False
    )
    # Use the current interpreter and fixture paths to invoke the CLI.
    result = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
        [
            *command,
            "--year",
            str(year),
            "--images",
            str(fixture_images),
            "--root",
            str(root),
        ],
        cwd=source,
        capture_output=True,
        text=True,
        check=False,
    )
    (root / "command.log").write_text(
        f"returncode={result.returncode}\n"
        f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}",
        encoding="utf-8",
    )
    output = root / "inputs" / "birch" / str(year)
    if error is not None:
        if result.returncode == 0 or error not in result.stderr.lower():
            raise AssertionError(scenario, result.returncode, result.stderr)
        if (output / "mask.nc").exists():
            message = f"{scenario} published a mask"
            raise AssertionError(message)
        continue
    if result.returncode != 0 or not (output / "mask.nc").is_file():
        message = f"{scenario}: missing annual mask"
        raise AssertionError(message, result.returncode, result.stderr)
    with Dataset(output / "mask.nc") as nc:
        birch = np.asarray(nc["birch_fraction"][0])
        state_fraction = np.asarray(nc["state_fraction"][0])
        if scenario in small_nodata:
            np.testing.assert_allclose(
                nc.unknown_nodata_area_m2,
                expected_unknown_area,
                atol=0.001,
                rtol=0,
            )
            np.testing.assert_allclose(
                nc.unknown_nodata_fraction_of_state,
                expected_unknown_area / fixture_state.area,
                atol=1e-10,
                rtol=0,
            )
    if scenario == "seam_cut":
        cell_fractions = (
            shapely.area(shapely.intersection(grid, fixture_state)) / areas
        )
        np.testing.assert_allclose(
            state_fraction, cell_fractions, atol=1e-8, rtol=0
        )
        cell_fractions[:, columns[1] :] = 0
        np.testing.assert_allclose(birch, cell_fractions, atol=1e-8, rtol=0)
        if not np.any(birch > 0):
            message = "The western side of the seam must contain birch"
            raise AssertionError(message)
        logger.info("seam_cut: pixel footprints clipped along 12°E")
        continue
    if scenario in small_nodata:
        baseline = "class_and_seam" if year == EARLY_YEAR else "other_year"
        expected_birch = synthetic[baseline].astype(np.float64)
        expected_birch[GRID_ROW, columns[0]] -= (
            expected_unknown_area / areas[GRID_ROW, columns[0]]
        )
        np.testing.assert_allclose(birch, expected_birch, atol=2e-8, rtol=0)
    else:
        if expected is None:
            message = f"{scenario}: missing expected fractions"
            raise AssertionError(message)
        np.testing.assert_allclose(
            birch[GRID_ROW, list(columns)], expected, atol=1e-6, rtol=0
        )
    np.testing.assert_allclose(
        state_fraction[GRID_ROW, list(columns)], 0.3, atol=1e-6, rtol=0
    )
    if np.count_nonzero(birch) != len(columns):
        message = f"{scenario}: nonzero source outside test state"
        raise AssertionError(message)
    if np.count_nonzero(state_fraction) != len(columns):
        message = f"{scenario}: wrong state clipping"
        raise AssertionError(message)
    if scenario == "known_nonforest" or scenario in small_nodata:
        with (output / "tiles.csv").open(
            encoding="utf-8", newline=""
        ) as stream:
            documented = list(csv.DictReader(stream))
        known_area = math.fsum(
            float(tile["known_nodata_area_m2"]) for tile in documented
        )
        unknown_areas = [
            float(tile["unknown_nodata_area_m2"]) for tile in documented
        ]
        if scenario == "known_nonforest" and (
            not math.isfinite(known_area)
            or known_area <= 0
            or any(unknown_areas)
        ):
            raise AssertionError(scenario, known_area, unknown_areas)
        if scenario in small_nodata:
            if known_area != 0 or sum(area > 0 for area in unknown_areas) != 1:
                raise AssertionError(scenario, known_area, unknown_areas)
            np.testing.assert_allclose(
                math.fsum(unknown_areas),
                expected_unknown_area,
                atol=0.001,
                rtol=0,
            )
    synthetic[scenario] = birch
    logger.info(
        "%s %s: %s, unknown NoData %.6f m²",
        scenario,
        year,
        birch[GRID_ROW, list(columns)].tolist(),
        expected_unknown_area,
    )

np.testing.assert_array_equal(
    synthetic["class_and_seam"], synthetic["changed_probability"]
)
np.testing.assert_array_equal(
    synthetic["class_and_seam"], synthetic["known_nonforest"]
)
if np.array_equal(synthetic["class_and_seam"], synthetic["other_year"]):
    message = "Annual inputs must produce distinct masks"
    raise AssertionError(message)
logger.info("A6 synthetic checks passed")

boundary = data / "inputs" / "static" / "bayern.gpkg"
if not boundary.is_file():
    sys.exit(f"BLOCKED A6: missing {boundary}")
state_polygons = geopandas.read_file(boundary)
if (
    state_polygons.crs is None
    or state_polygons.crs.to_epsg() != AREA_CRS
    or not state_polygons.is_valid.all()
):
    message = "Expected valid state polygons in EPSG:3035"
    raise AssertionError(message)
state = shapely.union_all(state_polygons.geometry.to_numpy())
expected_state = shapely.area(shapely.intersection(grid, state)) / areas
state_area = math.fsum((expected_state * areas).ravel())
for year in (EARLY_YEAR, LATE_YEAR):
    output = data / "inputs" / "birch" / str(year)
    mask = output / "mask.nc"
    tile_log = output / "tiles.csv"
    if not mask.is_file() or not tile_log.is_file():
        sys.exit(f"BLOCKED A6 {year}: missing {mask} or {tile_log}")
    with Dataset(mask) as nc:
        if (
            nc.title != "birch_mask"
            or int(nc.year) != year
            or nc.species != "POLLEN_BIRCH"
        ):
            raise AssertionError(year, nc.title, nc.year, nc.species)
        np.testing.assert_allclose(nc["lon"][:], lon, atol=1e-8, rtol=0)
        np.testing.assert_allclose(nc["lat"][:], lat, atol=1e-8, rtol=0)
        if (
            nc["lon"].units != "degrees_east"
            or nc["lat"].units != "degrees_north"
        ):
            message = f"{year}: invalid coordinate units"
            raise AssertionError(message)
        time = nc["time"]
        if (
            time.shape != (1,)
            or np.asarray(num2date(time[:], time.units)).item().year != year
        ):
            message = f"{year}: invalid annual time coordinate"
            raise AssertionError(message)
        for field in ("birch_fraction", "state_fraction"):
            variable = nc[field]
            if variable.dimensions != ("time", "lat", "lon"):
                raise AssertionError(year, field, variable.dimensions)
            if variable.dtype != np.dtype("float32") or variable.units != "1":
                raise AssertionError(
                    year, field, variable.dtype, variable.units
                )
            if np.ma.getmaskarray(variable[:]).any():
                raise AssertionError(year, field, "missing fraction")
        birch = np.asarray(nc["birch_fraction"][0], dtype=np.float64)
        state_fraction = np.asarray(nc["state_fraction"][0], dtype=np.float64)
        recorded_unknown_area = float(nc.unknown_nodata_area_m2)
        recorded_unknown_fraction = float(nc.unknown_nodata_fraction_of_state)

    if not np.isfinite(birch).all() or not np.isfinite(state_fraction).all():
        message = f"{year}: nonfinite fraction"
        raise AssertionError(message)
    if not (
        (birch >= 0) & (birch <= state_fraction) & (state_fraction <= 1)
    ).all():
        message = f"{year}: fractions violate 0 <= birch <= state <= 1"
        raise AssertionError(message)
    if np.count_nonzero(birch[state_fraction == 0]) != 0:
        message = f"{year}: nonzero source outside the state"
        raise AssertionError(message)
    np.testing.assert_allclose(
        state_fraction, expected_state, atol=1e-6, rtol=0
    )
    with tile_log.open(encoding="utf-8", newline="") as stream:
        tiles = list(csv.DictReader(stream))
    if not tiles or any(int(tile["year"]) != year for tile in tiles):
        message = f"{year}: invalid annual tile ledger"
        raise AssertionError(message)
    if any(
        not (images / tile["tile"]).is_file()
        or len(tile["sha256"]) != SHA256_HEX_LENGTH
        for tile in tiles
    ):
        message = f"{year}: missing tile or missing SHA256 in tile ledger"
        raise AssertionError(message)
    real_unknown_areas = [
        float(tile["unknown_nodata_area_m2"]) for tile in tiles
    ]
    if any(not math.isfinite(area) or area < 0 for area in real_unknown_areas):
        message = f"{year}: invalid unknown NoData area in tile ledger"
        raise AssertionError(message)
    unknown_area = math.fsum(real_unknown_areas)
    if not 0 <= recorded_unknown_fraction <= 1:
        raise AssertionError(year, recorded_unknown_fraction)
    np.testing.assert_allclose(
        recorded_unknown_area, unknown_area, atol=0.001, rtol=0
    )
    np.testing.assert_allclose(
        recorded_unknown_fraction,
        unknown_area / state_area,
        atol=1e-12,
        rtol=0,
    )
    input_area = math.fsum(float(tile["birch_area_m2"]) for tile in tiles)
    grid_area = math.fsum((birch * areas).ravel())
    if not math.isfinite(input_area) or input_area <= 0:
        raise AssertionError(year, input_area)
    relative_error = abs(grid_area - input_area) / input_area
    if relative_error > AREA_CLOSURE_TOLERANCE:
        raise AssertionError(year, input_area, grid_area, relative_error)
    logger.info(
        "A6 %s: class-2 area %.3f m², grid %.3f m², error %.6f%%",
        year,
        input_area,
        grid_area,
        relative_error * 100,
    )
    logger.info(
        "A6 %s: unknown NoData %.6f m² (%.9f%% of state area)",
        year,
        unknown_area,
        recorded_unknown_fraction * 100,
    )

logger.info("PASS A6")
