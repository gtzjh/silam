"""A6: enforce annual class, area, seam, and NoData rules through the CLI."""

import argparse
import csv
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import geopandas as gpd
from netCDF4 import Dataset, num2date
import numpy as np
from pyproj import Transformer
import rasterio
from rasterio.transform import from_origin
from rasterio.warp import transform_bounds
import shapely
from shapely.geometry import box

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("acceptance", choices=["A6"])
parser.parse_args()

source = Path(os.environ["S"]).resolve()
data = Path(os.environ["D"])
run = Path(os.environ["R"])
images = Path(os.environ["IMG"])
assert Path.cwd() == source, f"Run A6 from {source}"
command = [sys.executable, "-B", "preprocessing/03_prepare_birch_map.py"]
checks = run / "checks" / "A6"
checks.mkdir(parents=True, exist_ok=True)
fixture = Path(tempfile.mkdtemp(prefix="a06_seam-", dir=checks))
print(f"A6 evidence: {fixture}", flush=True)

lon = 8.525 + 0.05 * np.arange(120)
lat = 47.025 + 0.05 * np.arange(80)
grid_lon, grid_lat = np.meshgrid(lon, lat)
project = Transformer.from_crs(4326, 3035, always_xy=True)
grid = shapely.box(grid_lon - 0.025, grid_lat - 0.025, grid_lon + 0.025, grid_lat + 0.025)
grid = shapely.transform(shapely.segmentize(grid, 0.0025), project.transform, interleaved=False)
areas = shapely.area(grid)
row = 35
columns = (69, 70)
state_pieces = []
for column in columns:
    x, y = grid[row, column].centroid.coords[0]
    # Three disjoint regions each cover exactly one tenth of the model cell.
    # The selected class is uniform within each region, including its cut pixels.
    width = 1450.0
    height = areas[row, column] / (10 * width)
    state_pieces.extend(
        [
            box(x - 1500, y + 500, x - 1500 + width, y + 500 + height),
            box(x + 50, y + 500, x + 50 + width, y + 500 + height),
            box(x - width / 2, y - 1900, x + width / 2, y - 1900 + height),
        ]
    )
state = shapely.union_all(state_pieces)
assert np.count_nonzero(shapely.area(shapely.intersection(grid, state))) == 2
assert np.allclose(shapely.area(shapely.intersection(grid[row, list(columns)], state)) / areas[row, list(columns)], 0.3)

synthetic = {}
for scenario, year, expected, error in [
    ("class_and_seam", 2020, [0.2, 0.1], None),
    ("other_year", 2021, [0.1, 0.2], None),
    ("changed_probability", 2020, [0.2, 0.1], None),
    ("known_nonforest", 2020, [0.2, 0.1], None),
    ("unknown_nodata", 2020, None, "nodata"),
    ("unknown_forest", 2020, None, "nodata"),
    ("unknown_cloud", 2020, None, "nodata"),
    ("seam_cut", 2020, None, None),
    ("conflicting_duplicate", 2020, None, "conflict"),
    ("wrong_year", 2020, None, "year"),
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
            project.transform, interleaved=False,
        )
    gpd.GeoDataFrame(
        {"AGS": ["09"]}, geometry=[fixture_state], crs=3035
    ).to_file(static / "bayern.gpkg", driver="GPKG", index=False)

    records = []
    footprints = []
    for zone, name in [(32, "west.tif"), (33, "east.tif"), (32, "west-copy.tif")]:
        epsg = 32600 + zone
        west, south, east, north = transform_bounds(
            "EPSG:4326", f"EPSG:{epsg}", 11.94, 48.744, 12.06, 48.806
        )
        west = math.floor(west / 10) * 10
        north = math.ceil(north / 10) * 10
        width = math.ceil((east - west) / 10)
        height = math.ceil((north - south) / 10)
        bounds = (west, north - 10 * height, west + 10 * width, north)
        transformer = Transformer.from_crs(4326, epsg, always_xy=True)
        _, northing = transformer.transform(lon[columns[zone - 32]], lat[row])
        above_center = north - 10 * (np.arange(height) + 0.5) > northing
        birch_on_north = (zone == 32) == (year == 2020)
        labels = np.where(above_center == birch_on_north, 2, 0).astype("int16")
        labels = np.broadcast_to(labels[:, None], (height, width)).copy()
        if zone == 32 and scenario in ("known_nonforest", "unknown_forest", "unknown_cloud"):
            original_lulc = np.where(labels == 2, 2, 5).astype("uint8")
            if scenario == "known_nonforest":
                original_lulc[:, :width // 2][labels[:, :width // 2] == 0] = 11
            if scenario == "unknown_cloud":
                original_lulc[labels == 2] = 10
            if name == "west.tif":
                lulc = mapping / "LULC" / f"32U_{year}.tif"
                lulc.parent.mkdir()
                with rasterio.open(
                    lulc, "w", driver="GTiff", width=width, height=height, count=1,
                    dtype="uint8", crs=f"EPSG:{epsg}", nodata=0,
                    transform=from_origin(west, north, 10, 10), compress="deflate",
                ) as land_cover:
                    land_cover.write(original_lulc, 1)
        if zone == 32 and scenario in ("unknown_nodata", "unknown_forest", "unknown_cloud"):
            labels[labels == 2] = -32768
        if zone == 32 and scenario == "known_nonforest":
            labels[labels == 0] = -32768
        if scenario == "seam_cut":
            labels.fill(2 if zone == 32 else 0)
        if scenario == "conflicting_duplicate" and name == "west-copy.tif":
            labels = np.where(labels == 2, 0, 2).astype("int16")

        path = fixture_images / str(year) / f"{zone}N" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        with rasterio.open(
            path, "w", driver="GTiff", width=width, height=height, count=6,
            dtype="int16", crs=f"EPSG:{epsg}", nodata=-32768,
            transform=from_origin(west, north, 10, 10), tiled=True,
            blockxsize=128, blockysize=128, compress="deflate",
        ) as tile:
            for band, description in enumerate(
                ["probability_Alnus", "probability_Betula", "probability_Fagus",
                 "probability_Populus", "probability_background", "predicted_class"], 1,
            ):
                tile.set_band_description(band, description)
                if band == 6:
                    tile.write(labels, band)
                else:
                    probability = np.zeros_like(labels)
                    if band == 2:
                        probability[labels == 0] = 10000
                        if scenario == "changed_probability":
                            probability.fill(5000)
                    probability[labels == -32768] = -32768
                    tile.write(probability, band)
            tile.update_tags(
                model_group="tree", source_tile_path=path.relative_to(fixture_images).as_posix()
            )
        tile_year = str(year)
        if scenario == "wrong_year" and name == "west.tif":
            tile_year = "2021"
        records.append({"TILE": name, "YEAR": tile_year, "UTM": f"{zone}N", "ERR": 0})
        footprints.append(box(*bounds))
    geometries = gpd.GeoSeries(footprints[:1], crs=32632).to_crs(4326).tolist()
    geometries += gpd.GeoSeries(footprints[1:2], crs=32633).to_crs(4326).tolist()
    geometries += gpd.GeoSeries(footprints[2:], crs=32632).to_crs(4326).tolist()
    gpd.GeoDataFrame(records, geometry=geometries, crs=4326).to_file(
        analysis / f"tile_label_counts_{year}.shp", index=False
    )
    result = subprocess.run(
        command + ["--year", str(year), "--images", str(fixture_images), "--root", str(root)],
        cwd=source, capture_output=True, text=True, check=False,
    )
    (root / "command.log").write_text(
        f"returncode={result.returncode}\nstdout:\n{result.stdout}\nstderr:\n{result.stderr}",
        encoding="utf-8",
    )
    output = root / "inputs" / "birch" / str(year)
    if error is not None:
        assert result.returncode != 0 and error in result.stderr.lower(), (
            scenario, result.returncode, result.stderr
        )
        assert not (output / "mask.nc").exists(), f"{scenario} published a mask"
        continue
    assert result.returncode == 0 and (output / "mask.nc").is_file(), (
        f"{scenario}: missing annual mask", result.returncode, result.stderr
    )
    with Dataset(output / "mask.nc") as nc:
        birch = np.asarray(nc["birch_fraction"][0])
        state_fraction = np.asarray(nc["state_fraction"][0])
    if scenario == "seam_cut":
        cell_fractions = shapely.area(shapely.intersection(grid, fixture_state)) / areas
        np.testing.assert_allclose(state_fraction, cell_fractions, atol=1e-8, rtol=0)
        cell_fractions[:, columns[1]:] = 0
        np.testing.assert_allclose(birch, cell_fractions, atol=1e-8, rtol=0)
        assert np.any(birch > 0)
        print("seam_cut: pixel footprints clipped along 12°E")
        continue
    np.testing.assert_allclose(birch[row, list(columns)], expected, atol=1e-6, rtol=0)
    np.testing.assert_allclose(state_fraction[row, list(columns)], 0.3, atol=1e-6, rtol=0)
    assert np.count_nonzero(birch) == 2, f"{scenario}: nonzero source outside test state"
    assert np.count_nonzero(state_fraction) == 2, f"{scenario}: wrong state clipping"
    if scenario == "known_nonforest":
        with (output / "tiles.csv").open(encoding="utf-8", newline="") as stream:
            documented = list(csv.DictReader(stream))
        assert math.fsum(float(tile["known_nodata_area_m2"]) for tile in documented) > 0
        assert math.fsum(float(tile["unknown_nodata_area_m2"]) for tile in documented) == 0
    synthetic[scenario] = birch
    print(f"{scenario} {year}: {birch[row, list(columns)].tolist()}")

np.testing.assert_array_equal(synthetic["class_and_seam"], synthetic["changed_probability"])
np.testing.assert_array_equal(synthetic["class_and_seam"], synthetic["known_nonforest"])
assert not np.array_equal(synthetic["class_and_seam"], synthetic["other_year"])
print("A6 synthetic checks passed", flush=True)

boundary = data / "inputs" / "static" / "bayern.gpkg"
if not boundary.is_file():
    sys.exit(f"BLOCKED A6: missing {boundary}")
state_polygons = gpd.read_file(boundary)
assert state_polygons.crs.to_epsg() == 3035 and state_polygons.is_valid.all()
state = shapely.union_all(state_polygons.geometry.to_numpy())
expected_state = shapely.area(shapely.intersection(grid, state)) / areas
for year in (2020, 2021):
    output = data / "inputs" / "birch" / str(year)
    mask = output / "mask.nc"
    tile_log = output / "tiles.csv"
    if not mask.is_file() or not tile_log.is_file():
        sys.exit(f"BLOCKED A6 {year}: missing {mask} or {tile_log}")
    with Dataset(mask) as nc:
        assert nc.title == "birch_mask", (year, nc.title)
        assert int(nc.year) == year, (year, nc.year)
        assert nc.species == "POLLEN_BIRCH", (year, nc.species)
        np.testing.assert_allclose(nc["lon"][:], lon, atol=1e-8, rtol=0)
        np.testing.assert_allclose(nc["lat"][:], lat, atol=1e-8, rtol=0)
        assert nc["lon"].units == "degrees_east" and nc["lat"].units == "degrees_north"
        time = nc["time"]
        assert time.shape == (1,) and num2date(time[0], time.units).year == year
        for field in ("birch_fraction", "state_fraction"):
            variable = nc[field]
            assert variable.dimensions == ("time", "lat", "lon"), (year, field, variable.dimensions)
            assert variable.dtype == np.dtype("float32") and variable.units == "1", (year, field)
            assert not np.ma.getmaskarray(variable[:]).any(), (year, field, "missing fraction")
        birch = np.asarray(nc["birch_fraction"][0], dtype=np.float64)
        state_fraction = np.asarray(nc["state_fraction"][0], dtype=np.float64)

    assert np.isfinite(birch).all() and np.isfinite(state_fraction).all(), year
    assert ((0 <= birch) & (birch <= state_fraction) & (state_fraction <= 1)).all(), year
    assert np.count_nonzero(birch[state_fraction == 0]) == 0, year
    np.testing.assert_allclose(state_fraction, expected_state, atol=1e-6, rtol=0)
    with tile_log.open(encoding="utf-8", newline="") as stream:
        tiles = list(csv.DictReader(stream))
    assert tiles and all(int(tile["year"]) == year for tile in tiles), year
    assert all((images / tile["tile"]).is_file() and len(tile["sha256"]) == 64 for tile in tiles), year
    assert sum(float(tile["unknown_nodata_area_m2"]) for tile in tiles) == 0, year
    input_area = math.fsum(float(tile["birch_area_m2"]) for tile in tiles)
    grid_area = math.fsum((birch * areas).ravel())
    assert input_area > 0, (year, input_area)
    relative_error = abs(grid_area - input_area) / input_area
    assert relative_error <= 0.001, (year, input_area, grid_area, relative_error)
    print(f"A6 {year}: class-2 area {input_area:.3f} m²; grid {grid_area:.3f} m²; error {relative_error:.6%}")

print("PASS A6")
