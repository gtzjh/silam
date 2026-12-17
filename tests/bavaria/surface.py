"""Check A5 against synthetic inputs and the published static data."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess  # ruff: ignore[suspicious-subprocess-import]
import sys
import tempfile
from zipfile import ZipFile

import eccodes
import geopandas
from netCDF4 import Dataset
from netCDF4 import num2date
import numpy as np
from pyproj import Transformer
import rasterio
from rasterio.transform import from_origin
from shapely.geometry import box
from shapely.geometry import Point
import xarray as xr

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("check", choices=["A5"])
parser.parse_args()

s = Path(os.environ["S"]).resolve()
d = Path(os.environ["D"]).resolve()
r = Path(os.environ["R"]).resolve()
if Path.cwd() != s:
    message = f"A5 must run from {s}"
    raise AssertionError(message)
script = s / "preprocessing/02_prepare_physiography.py"
if not script.is_file():
    message = (
        f"BLOCKED A5: missing conversion entry point {script.relative_to(s)}"
    )
    raise AssertionError(message)

lat = np.arange(46.5, 51.5 + 0.25, 0.25)
lon = np.arange(8.0, 15.0 + 0.25, 0.25)
shape = (lat.size, lon.size)
fields = {
    "geopotential_at_surface": ("m**2 s**-2", 981.0),
    "land_sea_mask": ("1", 1.0),
    "high_vegetation_cover": ("1", 0.4),
    "low_vegetation_cover": ("1", 0.3),
}
expected_years = {"c4_frac": 2019, "irrigated_area": 2020}
products = ("phys.sfc", "c4_frac.nc", "irrigated_area.nc", "bayern.gpkg")

checks = r / "checks/A5"
checks.mkdir(parents=True, exist_ok=True)
a05_units = Path(tempfile.mkdtemp(prefix="a05_units-", dir=checks))
raw = a05_units / "raw/physiography"
raw.mkdir(parents=True)

era5 = xr.Dataset(
    {
        name: (
            ("latitude", "longitude"),
            np.full(shape, value),
            {"units": units},
        )
        for name, (units, value) in fields.items()
    },
    coords={"latitude": lat[::-1], "longitude": lon},
)
era5["land_sea_mask"][-1, 0] = 0.0
era5["high_vegetation_cover"][-1, 0] = 0.0
era5["low_vegetation_cover"][-1, 0] = 0.0
era5.to_netcdf(raw / "arco-physiography.nc")

c4_lat = np.arange(46.4375, 51.625, 0.125)
c4_lon = np.arange(7.9375, 15.125, 0.125)
c4_values = np.full((2, c4_lat.size, c4_lon.size), 0.25)
c4_values[0] = 0.9
c4_values[1, 0, 0] = np.nan
c4_values[1, 1, :2] = 0.75
c4 = xr.Dataset(
    {
        "C4_total": (
            ("year", "lat", "lon"),
            c4_values,
            {"units": "1", "long_name": "Total C4 vegetation fraction"},
        )
    },
    coords={"year": [2018, 2019], "lat": c4_lat, "lon": c4_lon},
)
C4_NAME = "C4_distribution_NUS_v2.2.nc"
c4.to_netcdf(raw / C4_NAME)

EQUAL_AREA_EPSG = 3035
to_equal_area = Transformer.from_crs(4326, EQUAL_AREA_EPSG, always_xy=True)
west, south, east, north = to_equal_area.transform_bounds(
    lon[0] - 0.125, lat[0] - 0.125, lon[-1] + 0.125, lat[-1] + 0.125
)
west = np.floor(west / 1000) * 1000 - 1000
north = np.ceil(north / 1000) * 1000 + 1000
width = int(np.ceil((east - west) / 1000)) + 1
height = int(np.ceil((north - south) / 1000)) + 1
cell_x, cell_y = to_equal_area.transform(lon[0], lat[0])
column = int((cell_x - west) // 1000)
row = int((north - cell_y) // 1000)
first_cell = box(
    lon[0] - 0.125, lat[0] - 0.125, lon[0] + 0.125, lat[0] + 0.125
).segmentize(0.002)
first_area = (
    geopandas.GeoSeries([first_cell], crs=4326).to_crs(3035).area.iloc[0]
)
munich_y = int(np.searchsorted(lat, 48.25))
munich_x = int(np.searchsorted(lon, 11.5))
uncovered_cells = [(48.75, 11.0), (49.25, 12.5)]
raster_windows = {}
for latitude, longitude in [(48.25, 11.5), *uncovered_cells]:
    cell_west, cell_south, cell_east, cell_north = (
        to_equal_area.transform_bounds(
            longitude - 0.125,
            latitude - 0.125,
            longitude + 0.125,
            latitude + 0.125,
        )
    )
    raster_windows[latitude, longitude] = (
        slice(
            int(np.floor((north - cell_north) / 1000)),
            int(np.ceil((north - cell_south) / 1000)),
        ),
        slice(
            int(np.floor((cell_west - west) / 1000)),
            int(np.ceil((cell_east - west) / 1000)),
        ),
    )
IRRIGATION_TIFF = "Total_IR_A_2020.tif"
IRRIGATION_ZIP_NAME = "Total_IR.zip"
with ZipFile(raw / IRRIGATION_ZIP_NAME, "w") as irrigation_zip:
    for year, hectares in [(2019, 30.0), (2020, 10.0)]:
        name = f"Total_IR_A_{year}.tif"
        with rasterio.open(
            a05_units / name,
            "w",
            driver="GTiff",
            width=width,
            height=height,
            count=1,
            dtype="float32",
            nodata=-9999,
            crs="EPSG:3035",
            transform=from_origin(west, north, 1000, 1000),
        ) as raster:
            raster.set_band_unit(1, "ha")
            hectares_per_cell = np.full(
                (height, width), hectares, dtype="float32"
            )
            if year == expected_years["irrigated_area"]:
                hectares_per_cell[row, column] = 60
                hectares_per_cell[row, column + 1] = -9999
                hectares_per_cell[raster_windows[48.25, 11.5]] = 0
                for coordinates in uncovered_cells:
                    hectares_per_cell[raster_windows[coordinates]] = -9999
            raster.write(hectares_per_cell, 1)
        irrigation_zip.write(a05_units / name, name)

for scenario, extent in {
    "valid": (10.0, 47.4, 13.3, 50.0),
    "wrong_boundary": (5.8, 47.1, 15.1, 55.1),
}.items():
    source = a05_units / scenario
    source.mkdir()
    geopandas.GeoDataFrame(
        {"art": ["Bundesland"], "rs": ["09"], "name": ["Bayern"]},
        geometry=[box(*extent)],
        crs=4326,
    ).to_crs(25832).to_file(
        source / "VerwaltungsEinheit.shp", encoding="UTF-8"
    )
    with ZipFile(source / "alkis-verwaltung.zip", "w") as boundary_zip:
        for path in sorted(source.glob("VerwaltungsEinheit.*")):
            boundary_zip.write(path, path.name)

irrigation_inputs = {
    "valid_tiff": IRRIGATION_TIFF,
    "valid_tiff_preferred": IRRIGATION_TIFF,
    "valid": IRRIGATION_ZIP_NAME,
}
for scenario in (*irrigation_inputs, "out_of_range", "wrong_boundary"):
    case = a05_units / scenario
    case.mkdir(exist_ok=True)
    case_raw = case / "raw/physiography"
    case_raw.mkdir(parents=True)
    os.link(raw / C4_NAME, case_raw / C4_NAME)
    if irrigation_inputs.get(scenario) == IRRIGATION_TIFF:
        os.link(a05_units / IRRIGATION_TIFF, case_raw / IRRIGATION_TIFF)
    if scenario != "valid_tiff":
        os.link(raw / IRRIGATION_ZIP_NAME, case_raw / IRRIGATION_ZIP_NAME)
    boundary_case = (
        "wrong_boundary" if scenario == "wrong_boundary" else "valid"
    )
    os.link(
        a05_units / boundary_case / "alkis-verwaltung.zip",
        case_raw / "alkis-verwaltung.zip",
    )
    era5_fixture = era5.copy(deep=True)
    if scenario == "out_of_range":
        era5_fixture["high_vegetation_cover"][0, 0] = 1.01
    era5_fixture.to_netcdf(case_raw / "arco-physiography.nc")
    result = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
        [
            sys.executable,
            "-B",
            str(script.relative_to(s)),
            "--fixture",
            "--raw",
            str(case / "raw"),
            "--root",
            str(case),
        ],
        cwd=s,
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=False,
    )
    (case / "conversion.log").write_text(
        result.stdout + result.stderr, encoding="utf-8"
    )
    if scenario in irrigation_inputs:
        if result.returncode != 0:
            message = f"{scenario}: {result.stderr or result.stdout}"
            raise AssertionError(message)
    else:
        if result.returncode == 0:
            message = f"{scenario} was accepted"
            raise AssertionError(message)
        diagnostic = {
            "out_of_range": "high_vegetation_cover",
            "wrong_boundary": "Bayern",
        }[scenario]
        if diagnostic not in result.stderr + result.stdout:
            message = f"{scenario}: missing {diagnostic} diagnostic"
            raise AssertionError(message)
        if any(
            (case / "inputs/static" / name).exists()
            for name in (*products, "manifest.json")
        ):
            message = f"{scenario} published static outputs after failure"
            raise AssertionError(message)

for scenario, diagnostic in {
    "wrong_irrigation_projection": "EPSG:3035",
    "unverified_irrigation_zip": "published Zenodo MD5",
    "all_irrigation_nodata": "no valid source coverage",
    "out_of_range_irrigation": "outside [0,100]",
}.items():
    case = a05_units / scenario
    case_raw = case / "raw/physiography"
    case_raw.mkdir(parents=True)
    if scenario == "unverified_irrigation_zip":
        os.link(raw / IRRIGATION_ZIP_NAME, case_raw / IRRIGATION_ZIP_NAME)
    else:
        with rasterio.open(a05_units / IRRIGATION_TIFF) as source:
            profile = dict(source.profile)
            data = source.read(1)
        if scenario == "wrong_irrigation_projection":
            profile["crs"] = "EPSG:4326"
        if scenario == "all_irrigation_nodata":
            data.fill(-9999)
        if scenario == "out_of_range_irrigation":
            data[row, column] = 101
        with rasterio.open(
            case_raw / IRRIGATION_TIFF, "w", **profile
        ) as raster:
            raster.set_band_unit(1, "ha")
            raster.write(data, 1)
    fixture_option = (
        [] if scenario == "unverified_irrigation_zip" else ["--fixture"]
    )
    result = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
        [
            sys.executable,
            "-B",
            str(script.relative_to(s)),
            *fixture_option,
            "--only",
            "irrigation",
            "--raw",
            str(case / "raw"),
            "--root",
            str(case),
        ],
        cwd=s,
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=False,
    )
    output = result.stdout + result.stderr
    (case / "conversion.log").write_text(output, encoding="utf-8")
    if result.returncode == 0:
        message = f"{scenario} was accepted"
        raise AssertionError(message)
    if diagnostic not in output:
        message = f"{scenario}: {output}"
        raise AssertionError(message)
    if (case / "inputs/static/irrigated_area.nc").exists():
        raise AssertionError(scenario)
    if (case / "inputs/static/manifest.json").exists():
        raise AssertionError(scenario)

for scenario, input_name in irrigation_inputs.items():
    case = a05_units / scenario
    static = case / "inputs/static"
    with (static / "manifest.json").open(encoding="utf-8") as stream:
        manifest = json.load(stream)
    source = manifest["inputs"]["irrigated_area"]
    path = case / "raw/physiography" / input_name
    if source["path"] != input_name:
        raise AssertionError(source)
    with path.open("rb") as stream:
        if (
            source["sha256"]
            != hashlib.file_digest(stream, "sha256").hexdigest()
        ):
            raise AssertionError(source)
    if source["year"] != expected_years["irrigated_area"]:
        raise AssertionError(source)
    if source["version"] != "2":
        raise AssertionError(source)
    if input_name == IRRIGATION_ZIP_NAME:
        if source["member"] != IRRIGATION_TIFF:
            raise AssertionError(source)
    elif "member" in source:
        raise AssertionError(source)

with Dataset(a05_units / "valid/inputs/static/irrigated_area.nc") as zipped:
    for scenario in ("valid_tiff", "valid_tiff_preferred"):
        path = a05_units / scenario / "inputs/static/irrigated_area.nc"
        with Dataset(path) as direct:
            for name in ("irrigated_area", "valid_fraction"):
                np.testing.assert_array_equal(
                    direct[name][:].filled(np.nan),
                    zipped[name][:].filled(np.nan),
                    err_msg=name,
                )
    if zipped["irrigated_area"][0, munich_y, munich_x] != 0:
        message = "The fully observed synthetic zero cell has irrigation"
        raise AssertionError(message)
    np.testing.assert_allclose(
        zipped["valid_fraction"][0, munich_y, munich_x], 1, rtol=0, atol=1e-7
    )
    for latitude, longitude in uncovered_cells:
        y = int(np.searchsorted(lat, latitude))
        x = int(np.searchsorted(lon, longitude))
        if zipped["irrigated_area"][0, y, x] != 0:
            raise AssertionError((latitude, longitude))
        if zipped["valid_fraction"][0, y, x] != 0:
            raise AssertionError((latitude, longitude))

sys.stdout.write(
    "PASS A5 irrigation: TIFF preference, valid zero and missing support\n"
)

for scenario in ("c4_percentage", "c4_missing_unit"):
    case = a05_units / scenario
    case_raw = case / "raw/physiography"
    case_raw.mkdir(parents=True)
    percentage_values = c4_values[:, ::-1, :].transpose(0, 2, 1) * 100
    percentage = xr.Dataset(
        {"C4_area": (("years", "lon", "lat"), percentage_values)},
        coords={"years": [2018.0, 2019.0], "lat": c4_lat[::-1], "lon": c4_lon},
    )
    if scenario == "c4_percentage":
        percentage.attrs["C4 area abundance in each pixel"] = (
            "unit: percentage of land surface area, range: 0-100"
        )
    percentage.to_netcdf(case_raw / C4_NAME)
    result = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
        [
            sys.executable,
            "-B",
            str(script.relative_to(s)),
            "--fixture",
            "--only",
            "c4",
            "--raw",
            str(case / "raw"),
            "--root",
            str(case),
        ],
        cwd=s,
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=False,
    )
    output = result.stdout + result.stderr
    (case / "conversion.log").write_text(output, encoding="utf-8")
    product = case / "inputs/static/c4_frac.nc"
    if scenario == "c4_percentage":
        if result.returncode != 0:
            message = f"{scenario}: {output}"
            raise AssertionError(message)
        with (
            xr.open_dataset(
                a05_units / "valid/inputs/static/c4_frac.nc"
            ) as fraction,
            xr.open_dataset(product) as converted,
        ):
            for name in ("time", "lat", "lon"):
                np.testing.assert_array_equal(
                    converted[name].values, fraction[name].values, err_msg=name
                )
            for name in ("c4_frac", "valid_fraction"):
                if converted[name].dims != fraction[name].dims:
                    raise AssertionError(name)
                np.testing.assert_allclose(
                    converted[name].values,
                    fraction[name].values,
                    rtol=0,
                    atol=1e-7,
                    err_msg=name,
                )
    else:
        if result.returncode == 0:
            message = f"{scenario} was accepted"
            raise AssertionError(message)
        if "2019 C4 C4_area has no verifiable fraction unit" not in output:
            raise AssertionError(output)
        if product.exists():
            raise AssertionError(scenario)

to_rectangular_equal_area = Transformer.from_crs(4326, 6933, always_xy=True)
_, c4_edge_y = to_rectangular_equal_area.transform(
    [lon[0]] * 3, [lat[0] - 0.125, lat[0], lat[0] + 0.125]
)
south_height, north_height = np.diff(c4_edge_y)
expected_c4 = (0.25 * south_height + 2 * 0.75 * north_height) / (
    south_height + 2 * north_height
)
expected_coverage = (south_height + 2 * north_height) / (
    2 * (south_height + north_height)
)
parameter_ids = {"z": 129, "lsm": 172, "cvh": 28, "cvl": 27}
common_grib_metadata = {
    "edition": 1,
    "centre": 98,
    "subCentre": 0,
    "table2Version": 128,
    "typeOfLevel": "surface",
    "gridType": "regular_ll",
    "Ni": lon.size,
    "Nj": lat.size,
    "numberOfMissing": 0,
}
grib_metadata = {"shortName": "", "paramId": 0, **common_grib_metadata}

for label, static in [
    ("synthetic", a05_units / "valid/inputs/static"),
    ("production", d / "inputs/static"),
]:
    for name in (*products, "manifest.json"):
        if not (static / name).is_file():
            message = f"BLOCKED A5: {label} missing {static / name}"
            raise AssertionError(message)
    observed = {}
    with (static / "phys.sfc").open("rb") as stream:
        while handle := eccodes.codes_grib_new_from_file(stream):
            try:
                metadata = {
                    key: eccodes.codes_get(handle, key, type(expected))
                    for key, expected in grib_metadata.items()
                }
                y, x = (
                    eccodes.codes_get_array(handle, key).round(8)
                    for key in ("latitudes", "longitudes")
                )
                values = eccodes.codes_get_values(handle)
            finally:
                eccodes.codes_release(handle)
            name = metadata.pop("shortName")
            parameter_id = metadata.pop("paramId")
            if not (name in parameter_ids and name not in observed):
                raise AssertionError(name)
            if metadata != common_grib_metadata:
                raise AssertionError(metadata)
            if parameter_id != parameter_ids[name]:
                raise AssertionError(name)
            np.testing.assert_array_equal(np.unique(y), lat, err_msg=name)
            np.testing.assert_array_equal(np.unique(x), lon, err_msg=name)
            if not np.isfinite(values).all():
                raise AssertionError(name)
            if name != "z" and not ((values >= 0) & (values <= 1)).all():
                raise AssertionError(name)
            observed[name] = values[np.lexsort((x, y))].reshape(shape)
    if set(observed) != set(parameter_ids):
        raise AssertionError(observed.keys())
    fraction_tolerance = 1e-6
    if np.any(observed["cvh"] + observed["cvl"] > 1 + fraction_tolerance):
        raise AssertionError(label)
    if not np.any(observed["lsm"] > 0):
        raise AssertionError(label)

    areas = {}
    coverage = {}
    for name, year in expected_years.items():
        with Dataset(static / f"{name}.nc") as dataset:
            if dataset.title != name:
                raise AssertionError(name)
            field = dataset.variables[name]
            if not (
                field.dimensions == ("time", "lat", "lon")
                and field.shape == (1, *shape)
            ):
                raise AssertionError(name)
            if field.units != "1":
                raise AssertionError(name)
            if dataset["lat"].units != "degrees_north":
                raise AssertionError(name)
            if dataset["lon"].units != "degrees_east":
                raise AssertionError(name)
            np.testing.assert_array_equal(dataset["lat"][:], lat, err_msg=name)
            np.testing.assert_array_equal(dataset["lon"][:], lon, err_msg=name)
            time = dataset["time"]
            if "UTC" not in time.units:
                raise AssertionError(time.units)
            date = num2date(
                time[0], time.units, getattr(time, "calendar", "standard")
            )
            if isinstance(date, np.ndarray) or date.year != year:
                raise AssertionError(name)
            valid = dataset["valid_fraction"]
            if not (
                valid.dimensions == field.dimensions and valid.units == "1"
            ):
                raise AssertionError(name)
            coverage[name] = valid[0].filled(np.nan)
            if not np.isfinite(coverage[name]).all():
                raise AssertionError(name)
            if not ((coverage[name] >= 0) & (coverage[name] <= 1)).all():
                raise AssertionError(name)
            unobserved = np.argwhere(coverage[name] == 0)
            if name == "c4_frac" and unobserved.size:
                preview = [
                    (float(lat[y]), float(lon[x])) for y, x in unobserved[:6]
                ]
                message = (
                    f"BLOCKED A5: {label} {name} has cells without valid "
                    f"support. First coordinates (lat, lon): {preview}"
                )
                raise AssertionError(message)
            if not np.any(coverage[name] > 0):
                message = f"{label}: all {name} is missing"
                raise AssertionError(message)
            values = field[0].filled(np.nan)
            if not (
                np.isfinite(values).all()
                and ((values >= 0) & (values <= 1)).all()
            ):
                raise AssertionError(name)
            if not np.all(values[coverage[name] == 0] == 0):
                raise AssertionError((label, name))
            areas[name] = values

    boundary = geopandas.read_file(static / "bayern.gpkg", layer="bayern")
    if boundary.crs.to_epsg() != EQUAL_AREA_EPSG or len(boundary) != 1:
        raise AssertionError(label)
    if str(boundary["state_code"].iloc[0]) != "09":
        raise AssertionError(label)
    state = boundary.geometry.iloc[0]
    if not (
        not state.is_empty
        and state.is_valid
        and (state.geom_type in {"Polygon", "MultiPolygon"})
    ):
        raise AssertionError(label)
    if not state.contains(Point(*to_equal_area.transform(11.5755, 48.1374))):
        raise AssertionError(label)
    if state.covers(Point(*to_equal_area.transform(12.3731, 51.3397))):
        raise AssertionError(label)
    state_area_km2 = state.area / 1e6
    min_area_km2, max_area_km2 = 60_000, 80_000
    if not (min_area_km2 <= state_area_km2 <= max_area_km2):
        raise AssertionError(label)

    manifest = json.loads(
        (static / "manifest.json").read_text(encoding="utf-8")
    )
    if manifest["synthetic"] != (label == "synthetic"):
        raise AssertionError(label)
    for name, valid in coverage.items():
        report = manifest["valid_source_coverage"][name]
        missing_coordinates = [
            [float(lat[y]), float(lon[x])] for y, x in np.argwhere(valid == 0)
        ]
        if report["unsupported_cells"] != missing_coordinates:
            raise AssertionError((label, name))
        if label == "synthetic":
            partial_cells = np.count_nonzero((valid > 0) & (valid < 1))
            if report["partial_cells"] != partial_cells:
                raise AssertionError((label, name, report))
        np.testing.assert_allclose(
            [report["minimum"], report["mean"]],
            [valid.min(), valid.mean(dtype=np.float64)],
            rtol=0,
            atol=1e-7,
            err_msg=f"{label} {name} coverage",
        )
    if label == "production":
        production_raw = d / "raw/physiography"
        for name, filename in {
            "c4_frac": C4_NAME,
            "irrigated_area": IRRIGATION_TIFF,
        }.items():
            path = production_raw / filename
            if not path.is_file():
                message = f"BLOCKED A5: production missing {path}"
                raise AssertionError(message)
            source = manifest["inputs"][name]
            if source["path"] != filename:
                raise AssertionError(source)
            if "member" in source:
                raise AssertionError(source)
            with path.open("rb") as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
            if source["sha256"] != digest:
                raise AssertionError(source)
        np.testing.assert_allclose(
            [
                areas["irrigated_area"][munich_y, munich_x],
                coverage["irrigated_area"][munich_y, munich_x],
            ],
            [0.002355914339, 1.0],
            rtol=0,
            atol=1e-7,
            err_msg="irrigation fraction and TIFF coverage near Munich",
        )
        if not np.any(areas["irrigated_area"] > 0):
            message = "A5 production irrigation has no positive contribution"
            raise AssertionError(message)
    for name in products:
        if (
            manifest["outputs"][name]["sha256"]
            != hashlib.sha256((static / name).read_bytes()).hexdigest()
        ):
            raise AssertionError(name)

    if label == "synthetic":
        np.testing.assert_allclose(
            observed["z"][0, 0], 981.0, rtol=0, atol=1e-5
        )
        relief_m = observed["z"][0, 0] / 9.815
        np.testing.assert_allclose(relief_m, 100.0, rtol=0, atol=0.2)
        np.testing.assert_array_equal(
            [observed["lsm"][0, 0], observed["lsm"][-1, -1]], [0, 1]
        )
        lai = 3 * observed["cvh"][-1, -1] + 2 * observed["cvl"][-1, -1]
        irrigation = areas["irrigated_area"][-1, -1]
        np.testing.assert_allclose(lai, 1.8, rtol=0, atol=1e-5)
        np.testing.assert_allclose(irrigation, 0.1, rtol=0, atol=1e-6)
        np.testing.assert_allclose(
            [areas["c4_frac"][0, 0], coverage["c4_frac"][0, 0]],
            [expected_c4, expected_coverage],
            rtol=0,
            atol=1e-6,
            err_msg="C4 fraction and coverage",
        )
        np.testing.assert_allclose(
            [areas["irrigated_area"][0, 0], coverage["irrigated_area"][0, 0]],
            [0.1 + 400_000 / first_area, 1 - 1_000_000 / first_area],
            rtol=0,
            atol=1e-6,
            err_msg="irrigation fraction and coverage",
        )
        sys.stdout.write(
            f"PASS A5 synthetic: relief={relief_m:.4f} m, "
            f"LAI={lai:.6f}, irrigation={irrigation:.6f}\n"
        )
    else:
        sys.stdout.write(
            f"A5 production: {lat.size}x{lon.size}, "
            f"Bavaria area={state_area_km2:.2f} km²\n"
        )
        for name in expected_years:
            sys.stdout.write(
                f"{name}: values "
                f"{areas[name].min():.6f} to {areas[name].max():.6f}, "
                f"minimum coverage {coverage[name].min():.6f}, "
                f"unsupported cells {np.count_nonzero(coverage[name] == 0)}\n"
            )

sys.stdout.write("PASS A5\n")
