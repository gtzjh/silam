"""Check A5 against synthetic inputs and the published static data."""

import argparse
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from zipfile import ZipFile

import eccodes
import geopandas as gpd
import numpy as np
import rasterio
import xarray as xr
from netCDF4 import Dataset, num2date
from pyproj import Transformer
from rasterio.transform import from_origin
from shapely.geometry import Point, box

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("check", choices=["A5"])
parser.parse_args()

s = Path(os.environ["S"]).resolve()
d = Path(os.environ["D"]).resolve()
r = Path(os.environ["R"]).resolve()
assert Path.cwd() == s, f"A5 must run from {s}"
assert sys.flags.optimize == 0, "A5 requires enabled assertions"
script = s / "preprocessing/02_prepare_physiography.py"
assert script.is_file(), f"BLOCKED A5: missing conversion entry point {script.relative_to(s)}"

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
        name: (("latitude", "longitude"), np.full(shape, value), {"units": units})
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
c4_name = "C4_distribution_NUS_v2.2.nc"
c4.to_netcdf(raw / c4_name)

to_equal_area = Transformer.from_crs(4326, 3035, always_xy=True)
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
first_area = gpd.GeoSeries([first_cell], crs=4326).to_crs(3035).area.iloc[0]
zero_y = int(np.searchsorted(lat, 48.25))
zero_x = int(np.searchsorted(lon, 11.5))
zero_west, zero_south, zero_east, zero_north = to_equal_area.transform_bounds(
    lon[zero_x] - 0.125, lat[zero_y] - 0.125, lon[zero_x] + 0.125, lat[zero_y] + 0.125
)
zero_rows = slice(
    int(np.floor((north - zero_north) / 1000)), int(np.ceil((north - zero_south) / 1000))
)
zero_columns = slice(
    int(np.floor((zero_west - west) / 1000)), int(np.ceil((zero_east - west) / 1000))
)
irrigation_tiff = "Total_IR_A_2020.tif"
irrigation_zip_name = "Total_IR.zip"
with ZipFile(raw / irrigation_zip_name, "w") as irrigation_zip:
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
            hectares_per_cell = np.full((height, width), hectares, dtype="float32")
            if year == 2020:
                hectares_per_cell[row, column] = 60
                hectares_per_cell[row, column + 1] = -9999
                hectares_per_cell[zero_rows, zero_columns] = 0
            raster.write(hectares_per_cell, 1)
        irrigation_zip.write(a05_units / name, name)

for scenario, extent in {
    "valid": (10.0, 47.4, 13.3, 50.0),
    "wrong_boundary": (5.8, 47.1, 15.1, 55.1),
}.items():
    source = a05_units / scenario
    source.mkdir()
    gpd.GeoDataFrame(
        {"art": ["Bundesland"], "rs": ["09"], "name": ["Bayern"]},
        geometry=[box(*extent)],
        crs=4326,
    ).to_crs(25832).to_file(source / "VerwaltungsEinheit.shp", encoding="UTF-8")
    with ZipFile(source / "alkis-verwaltung.zip", "w") as boundary_zip:
        for path in sorted(source.glob("VerwaltungsEinheit.*")):
            boundary_zip.write(path, path.name)

for scenario in ("valid", "valid_tiff", "out_of_range", "wrong_boundary"):
    case = a05_units / scenario
    case.mkdir(exist_ok=True)
    case_raw = case / "raw/physiography"
    case_raw.mkdir(parents=True)
    os.link(raw / c4_name, case_raw / c4_name)
    if scenario == "valid_tiff":
        os.link(a05_units / irrigation_tiff, case_raw / irrigation_tiff)
    else:
        os.link(raw / irrigation_zip_name, case_raw / irrigation_zip_name)
    boundary_case = "wrong_boundary" if scenario == "wrong_boundary" else "valid"
    os.link(a05_units / boundary_case / "alkis-verwaltung.zip", case_raw / "alkis-verwaltung.zip")
    era5_fixture = era5.copy(deep=True)
    if scenario == "out_of_range":
        era5_fixture["high_vegetation_cover"][0, 0] = 1.01
    era5_fixture.to_netcdf(case_raw / "arco-physiography.nc")
    result = subprocess.run(
        [sys.executable, "-B", str(script.relative_to(s)), "--fixture",
         "--raw", str(case / "raw"), "--root", str(case)],
        cwd=s,
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=False,
    )
    (case / "conversion.log").write_text(result.stdout + result.stderr, encoding="utf-8")
    if scenario in {"valid", "valid_tiff"}:
        assert result.returncode == 0, f"{scenario}: {result.stderr or result.stdout}"
    else:
        assert result.returncode != 0, f"{scenario} was accepted"
        diagnostic = {
            "out_of_range": "high_vegetation_cover",
            "wrong_boundary": "Bayern",
        }[scenario]
        assert diagnostic in result.stderr + result.stdout, f"{scenario}: missing {diagnostic} diagnostic"
        assert not any((case / "inputs/static" / name).exists() for name in (*products, "manifest.json"))

for scenario, diagnostics in {
    "wrong_irrigation_projection": ("EPSG:3035",),
    "unverified_irrigation_zip": ("published Zenodo MD5",),
    "ambiguous_irrigation_source": (
        f"exactly one of {irrigation_zip_name} or {irrigation_tiff}",
    ),
    "unsupported_irrigation_coverage": (
        "lacks documented irrigation coverage for the G4 grid", "Switzerland", "Liechtenstein",
    ),
}.items():
    case = a05_units / scenario
    case_raw = case / "raw/physiography"
    case_raw.mkdir(parents=True)
    if scenario == "wrong_irrigation_projection":
        with (
            rasterio.open(a05_units / irrigation_tiff) as source,
            rasterio.open(
                case_raw / irrigation_tiff, "w",
                **(dict(source.profile) | {"crs": "EPSG:4326"}),
            ) as raster,
        ):
            raster.set_band_unit(1, "ha")
            raster.write(source.read(1), 1)
    elif scenario == "unsupported_irrigation_coverage":
        with (
            rasterio.open(a05_units / irrigation_tiff) as source,
            rasterio.open(
                case_raw / irrigation_tiff, "w", **(dict(source.profile) | {"nodata": None})
            ) as raster,
        ):
            raster.write(np.zeros((source.height, source.width), dtype=source.dtypes[0]), 1)
    elif scenario != "unverified_irrigation_zip":
        os.link(a05_units / irrigation_tiff, case_raw / irrigation_tiff)
    if scenario in {"ambiguous_irrigation_source", "unverified_irrigation_zip"}:
        os.link(raw / irrigation_zip_name, case_raw / irrigation_zip_name)
    result = subprocess.run(
        [
            sys.executable, "-B", str(script.relative_to(s)), "--only", "irrigation",
            "--raw", str(case / "raw"), "--root", str(case),
        ],
        cwd=s,
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=False,
    )
    output = result.stdout + result.stderr
    (case / "conversion.log").write_text(output, encoding="utf-8")
    assert result.returncode != 0, f"{scenario} was accepted"
    assert all(diagnostic in output for diagnostic in diagnostics), f"{scenario}: {output}"
    assert not (case / "inputs/static/irrigated_area.nc").exists(), scenario
    assert not (case / "inputs/static/manifest.json").exists(), scenario

zero_fixture = a05_units / "zero_irrigation_fixture"
zero_raw = a05_units / "unsupported_irrigation_coverage/raw"
result = subprocess.run(
    [
        sys.executable, "-B", str(script.relative_to(s)), "--fixture", "--only", "irrigation",
        "--raw", str(zero_raw), "--root", str(zero_fixture),
    ],
    cwd=s,
    capture_output=True,
    text=True,
    encoding="utf-8",
    check=False,
)
output = result.stdout + result.stderr
(a05_units / "zero_irrigation_fixture.log").write_text(output, encoding="utf-8")
assert result.returncode == 0, output
with Dataset(zero_fixture / "inputs/static/irrigated_area.nc") as dataset:
    np.testing.assert_array_equal(dataset["irrigated_area"][:].filled(np.nan), 0)
    np.testing.assert_allclose(dataset["valid_fraction"][:].filled(np.nan), 1, rtol=0, atol=1e-7)

for scenario, input_name in {
    "valid": irrigation_zip_name,
    "valid_tiff": irrigation_tiff,
}.items():
    case = a05_units / scenario
    static = case / "inputs/static"
    with (static / "manifest.json").open(encoding="utf-8") as stream:
        manifest = json.load(stream)
    source = manifest["inputs"]["irrigated_area"]
    path = case / "raw/physiography" / input_name
    assert source["path"] == input_name, source
    with path.open("rb") as stream:
        assert source["sha256"] == hashlib.file_digest(stream, "sha256").hexdigest(), source
    assert source["year"] == expected_years["irrigated_area"], source
    assert source["version"] == "2", source
    if input_name == irrigation_zip_name:
        assert source["member"] == irrigation_tiff, source
    else:
        assert "member" not in source, source

with (
    Dataset(a05_units / "valid/inputs/static/irrigated_area.nc") as zipped,
    Dataset(a05_units / "valid_tiff/inputs/static/irrigated_area.nc") as direct,
):
    for name in ("irrigated_area", "valid_fraction"):
        np.testing.assert_array_equal(
            direct[name][:].filled(np.nan), zipped[name][:].filled(np.nan), err_msg=name
        )
    for dataset in (zipped, direct):
        assert dataset["irrigated_area"][0, zero_y, zero_x] == 0
        np.testing.assert_allclose(dataset["valid_fraction"][0, zero_y, zero_x], 1, rtol=0, atol=1e-7)
print("PASS A5 irrigation: direct 2020 TIFF and ZIP agree on fractions and coverage")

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
    percentage.to_netcdf(case_raw / c4_name)
    result = subprocess.run(
        [
            sys.executable, "-B", str(script.relative_to(s)), "--fixture", "--only", "c4",
            "--raw", str(case / "raw"), "--root", str(case),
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
        assert result.returncode == 0, f"{scenario}: {output}"
        with (
            xr.open_dataset(a05_units / "valid/inputs/static/c4_frac.nc") as fraction,
            xr.open_dataset(product) as converted,
        ):
            for name in ("time", "lat", "lon"):
                np.testing.assert_array_equal(converted[name].values, fraction[name].values, err_msg=name)
            for name in ("c4_frac", "valid_fraction"):
                assert converted[name].dims == fraction[name].dims, name
                np.testing.assert_allclose(
                    converted[name].values, fraction[name].values, rtol=0, atol=1e-7, err_msg=name
                )
    else:
        assert result.returncode != 0, f"{scenario} was accepted"
        assert "2019 C4 C4_area has no verifiable fraction unit" in output, output
        assert not product.exists(), scenario

to_rectangular_equal_area = Transformer.from_crs(4326, 6933, always_xy=True)
_, c4_edge_y = to_rectangular_equal_area.transform(
    [lon[0]] * 3, [lat[0] - 0.125, lat[0], lat[0] + 0.125]
)
south_height, north_height = np.diff(c4_edge_y)
expected_c4 = (0.25 * south_height + 2 * 0.75 * north_height) / (south_height + 2 * north_height)
expected_coverage = (south_height + 2 * north_height) / (2 * (south_height + north_height))
parameter_ids = {"z": 129, "lsm": 172, "cvh": 28, "cvl": 27}

for label, static in [
    ("synthetic", a05_units / "valid/inputs/static"),
    ("production", d / "inputs/static"),
]:
    for name in (*products, "manifest.json"):
        assert (static / name).is_file(), f"BLOCKED A5: {label} missing {static / name}"
    observed = {}
    with (static / "phys.sfc").open("rb") as stream:
        while handle := eccodes.codes_grib_new_from_file(stream):
            try:
                name = eccodes.codes_get(handle, "shortName")
                assert name in parameter_ids and name not in observed, name
                assert eccodes.codes_get(handle, "edition") == 1, name
                assert eccodes.codes_get(handle, "centre", int) == 98, name
                assert eccodes.codes_get(handle, "subCentre") == 0, name
                assert eccodes.codes_get(handle, "table2Version") == 128, name
                assert eccodes.codes_get(handle, "paramId") == parameter_ids[name], name
                assert eccodes.codes_get(handle, "typeOfLevel") == "surface", name
                assert eccodes.codes_get(handle, "gridType") == "regular_ll", name
                assert eccodes.codes_get(handle, "Ni") == lon.size, name
                assert eccodes.codes_get(handle, "Nj") == lat.size, name
                assert eccodes.codes_get(handle, "numberOfMissing") == 0, name
                y = eccodes.codes_get_array(handle, "latitudes").round(8)
                x = eccodes.codes_get_array(handle, "longitudes").round(8)
                np.testing.assert_array_equal(np.unique(y), lat, err_msg=name)
                np.testing.assert_array_equal(np.unique(x), lon, err_msg=name)
                values = eccodes.codes_get_values(handle)
                assert np.isfinite(values).all(), name
                if name != "z":
                    assert ((values >= 0) & (values <= 1)).all(), name
                observed[name] = values[np.lexsort((x, y))].reshape(shape)
            finally:
                eccodes.codes_release(handle)
    assert set(observed) == set(parameter_ids), observed.keys()
    assert np.all(observed["cvh"] + observed["cvl"] <= 1.000001), label
    assert np.any(observed["lsm"] > 0), label

    areas = {}
    coverage = {}
    for name, year in expected_years.items():
        with Dataset(static / f"{name}.nc") as dataset:
            assert dataset.title == name, name
            field = dataset.variables[name]
            assert field.dimensions == ("time", "lat", "lon") and field.shape == (1, *shape), name
            assert field.units == "1", name
            assert dataset["lat"].units == "degrees_north", name
            assert dataset["lon"].units == "degrees_east", name
            np.testing.assert_array_equal(dataset["lat"][:], lat, err_msg=name)
            np.testing.assert_array_equal(dataset["lon"][:], lon, err_msg=name)
            time = dataset["time"]
            assert "UTC" in time.units, time.units
            assert num2date(time[0], time.units, getattr(time, "calendar", "standard")).year == year, name
            valid = dataset["valid_fraction"]
            assert valid.dimensions == field.dimensions and valid.units == "1", name
            coverage[name] = valid[0].filled(np.nan)
            assert np.isfinite(coverage[name]).all(), name
            assert ((coverage[name] >= 0) & (coverage[name] <= 1)).all(), name
            unobserved = np.argwhere(coverage[name] == 0)
            preview = [(float(lat[y]), float(lon[x])) for y, x in unobserved[:6]]
            assert not len(unobserved), (
                f"BLOCKED A5: {label} {name} has {len(unobserved)} cells without valid source support. "
                f"First coordinates (lat, lon): {preview}"
            )
            values = field[0].filled(np.nan)
            assert np.isfinite(values).all() and ((values >= 0) & (values <= 1)).all(), name
            areas[name] = values

    boundary = gpd.read_file(static / "bayern.gpkg", layer="bayern")
    assert boundary.crs.to_epsg() == 3035 and len(boundary) == 1, label
    assert str(boundary["state_code"].iloc[0]) == "09", label
    state = boundary.geometry.iloc[0]
    assert not state.is_empty and state.is_valid and state.geom_type in {"Polygon", "MultiPolygon"}, label
    assert state.contains(Point(*to_equal_area.transform(11.5755, 48.1374))), label
    assert not state.covers(Point(*to_equal_area.transform(12.3731, 51.3397))), label
    assert 60_000 <= state.area / 1e6 <= 80_000, label

    manifest = json.loads((static / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["synthetic"] == (label == "synthetic"), label
    if label == "production":
        production_raw = d / "raw/physiography"
        irrigation_inputs = [
            production_raw / name for name in (irrigation_zip_name, irrigation_tiff)
            if (production_raw / name).is_file()
        ]
        assert len(irrigation_inputs) == 1, "A5 requires one current production irrigation source"
        for name, path in {
            "c4_frac": production_raw / c4_name,
            "irrigated_area": irrigation_inputs[0],
        }.items():
            assert path.is_file(), f"BLOCKED A5: production missing {path}"
            source = manifest["inputs"][name]
            assert source["path"] == path.name, source
            with path.open("rb") as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
            assert source["sha256"] == digest, source
    for name in products:
        assert manifest["outputs"][name]["sha256"] == hashlib.sha256((static / name).read_bytes()).hexdigest(), name

    if label == "synthetic":
        assert abs(observed["z"][0, 0] - 981.0) < 1e-5, observed["z"][0, 0]
        relief_m = observed["z"][0, 0] / 9.815
        assert abs(relief_m - 100.0) <= 0.2, relief_m
        assert observed["lsm"][0, 0] == 0 and observed["lsm"][-1, -1] == 1, observed["lsm"]
        lai = 3 * observed["cvh"][-1, -1] + 2 * observed["cvl"][-1, -1]
        irrigation = areas["irrigated_area"][-1, -1]
        assert abs(lai - 1.8) < 1e-5 and abs(irrigation - 0.1) < 1e-6, (lai, irrigation)
        assert abs(areas["c4_frac"][0, 0] - expected_c4) < 1e-6, areas["c4_frac"][0, 0]
        assert abs(coverage["c4_frac"][0, 0] - expected_coverage) < 1e-6, coverage["c4_frac"][0, 0]
        assert abs(areas["irrigated_area"][0, 0] - (0.1 + 400_000 / first_area)) < 1e-6
        assert abs(coverage["irrigated_area"][0, 0] - (1 - 1_000_000 / first_area)) < 1e-6
        print(f"PASS A5 synthetic: relief={relief_m:.4f} m, LAI={lai:.6f}, irrigation={irrigation:.6f}")
    else:
        print(f"A5 production: {lat.size}x{lon.size}, Bavaria area={state.area / 1e6:.2f} km²")
        for name in expected_years:
            print(f"{name}: values {areas[name].min():.6f}–{areas[name].max():.6f}, "
                  f"minimum coverage {coverage[name].min():.6f}")

print("PASS A5")
