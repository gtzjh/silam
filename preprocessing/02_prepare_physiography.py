# pylint: disable=invalid-name
"""Prepare SILAM static meteorology and the Bavarian state polygon.

Use alkis-verwaltung.zip, C4_distribution_NUS_v2.2.nc and
Total_IR_A_2020.tif in --raw/physiography. Total_IR.zip is accepted
when the extracted TIFF is absent. For the BKG
alternative, supply the official VG250_LAN shapefile and its sidecars,
with their source URL, date and SHA256 values in
VG250_LAN.source.json. The ERA5 source is public ARCO. A regional
arco-physiography.nc can supply synthetic inputs with --fixture.
"""
# pylint: enable=invalid-name

import argparse
from datetime import datetime
from datetime import timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess  # ruff: ignore[suspicious-subprocess-import] - Read the local Git revision with fixed arguments.
import sys
import tempfile
from urllib.request import urlopen
from zipfile import ZipFile

import eccodes
import geopandas
from numcodecs import get_codec
import numpy as np
from pyproj import Transformer
from rasterio.io import MemoryFile
from rasterio.windows import Window
import shapely
from shapely.geometry import Point
import xarray as xr

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--raw", required=True, type=Path)
parser.add_argument("--root", required=True, type=Path)
parser.add_argument(
    "--fixture",
    action="store_true",
    help="Use synthetic A5 inputs in an isolated root.",
)
parser.add_argument(
    "--only",
    choices=["boundary", "era5", "c4", "irrigation"],
    help="Prepare one component independently of the full run.",
)
args = parser.parse_args()

raw = args.raw / "physiography"
inputs = args.root / "inputs"
out = inputs / "static"
selected = (
    {args.only} if args.only else {"boundary", "era5", "c4", "irrigation"}
)
bvv = raw / "alkis-verwaltung.zip"
bkg = raw / "VG250_LAN.shp"
bkg_components = [
    bkg.with_suffix(suffix)
    for suffix in (".shp", ".shx", ".dbf", ".prj", ".cpg")
]
bkg_receipt = raw / "VG250_LAN.source.json"
era5 = raw / "arco-physiography.nc"
c4_path = raw / "C4_distribution_NUS_v2.2.nc"
irrigation_zip = raw / "Total_IR.zip"
irrigation_tiff = raw / "Total_IR_A_2020.tif"
ARCO_URL = (
    "https://storage.googleapis.com/gcp-public-data-arco-era5/"
    "ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
)
ALKIS_URL = (
    "https://geodaten.bayern.de/odd/m/4/verwaltung/alkis-verwaltung.zip"
)
BKG_URL = (
    "https://gdz.bkg.bund.de/index.php/default/"
    "verwaltungsgebiete-1-250-000-stand-01-01-vg250-01-01.html"
)
C4_URL = "https://doi.org/10.5281/zenodo.10516423"
IRRIGATION_URL = "https://doi.org/10.5281/zenodo.15569388"
C4_AREA_UNITS_ATTRIBUTE = "C4 area abundance in each pixel"
C4_AREA_UNITS_METADATA = "unit: percentage of land surface area, range: 0-100"
EQUAL_AREA_EPSG = 3035
BKG_STATE_LEVEL = 2
BKG_MAIN_GEOMETRY = 4
MIN_BAVARIA_AREA_KM2 = 60_000
MAX_BAVARIA_AREA_KM2 = 80_000
ARCO_ZARR_VERSION = 2
ARCO_MAX_METADATA_BYTES = 2_000_000
ARCO_MAX_CHUNK_BYTES = 5_000_000
MAX_VEGETATION_COVER = 1.000001
C4_YEAR = 2019
C4_DIMENSION_COUNT = 3
MIN_SOURCE_GRID_CENTERS = 2
COVERAGE_TOLERANCE = 1e-10
SOURCE_PIXEL_METRES = 1000
HECTARES_PER_SOURCE_PIXEL = 100
IRRIGATION_COVERAGE_DEFINITION = (
    "Fraction of the target cell covered by valid encoded raster pixels. "
    "Areas without valid source pixels contribute zero to the cell total."
)
required = []
if "boundary" in selected:
    required.extend(
        [bvv]
        if bvv.exists() or not bkg.exists()
        else [*bkg_components, bkg_receipt]
    )
if "era5" in selected and args.fixture:
    required.append(era5)
if "c4" in selected:
    required.append(c4_path)
irrigation_path = (
    irrigation_tiff if irrigation_tiff.exists() else irrigation_zip
)
if "irrigation" in selected:
    required.append(irrigation_path)
missing = [str(path) for path in required if not path.is_file()]
if missing:
    msg = f"Missing source files: {', '.join(missing)}"
    raise SystemExit(msg)
if not args.fixture:
    for name, digest in [
        (c4_path, "1716c1c19b3b4071f44acf9675fa3257"),
        (irrigation_zip, "211e49a8b155a64b36f11323c008bd40"),
    ]:
        if name in required:
            with name.open("rb") as stream:
                if hashlib.file_digest(stream, "md5").hexdigest() != digest:
                    msg = (
                        f"{name.name} does not match the published "
                        f"Zenodo MD5 {digest}"
                    )
                    raise SystemExit(msg)

lat = np.arange(46.5, 51.75, 0.25)
lon = np.arange(8.0, 15.25, 0.25)
shape = (lat.size, lon.size)
lon_edges = np.r_[lon - 0.125, lon[-1] + 0.125]
lat_edges = np.r_[lat - 0.125, lat[-1] + 0.125]
reference_time = datetime(2020, 3, 1, tzinfo=timezone.utc)
source_details = {}
coverage_details = {}
inputs.mkdir(parents=True, exist_ok=True)
with tempfile.TemporaryDirectory(dir=inputs, prefix=".static-") as directory:
    stage = Path(directory)
    if "boundary" in selected:
        boundary_path = bvv if bvv.is_file() else bkg
        with boundary_path.open("rb") as source:
            boundary_hash = hashlib.file_digest(source, "sha256").hexdigest()
        if boundary_path == bvv:
            with ZipFile(bvv) as archive:
                members = [
                    path
                    for path in archive.namelist()
                    if Path(path).name.casefold() == "verwaltungseinheit.shp"
                ]
            if len(members) != 1:
                msg = (
                    f"Bayern ALKIS has no unique VerwaltungsEinheit.shp: "
                    f"{members}"
                )
                raise SystemExit(msg)
            records = geopandas.read_file(
                f"zip://{bvv.resolve()}!{members[0]}", encoding="UTF-8"
            )
            columns = {column.casefold(): column for column in records.columns}
            if not {"art", "rs", "name"} <= columns.keys():
                msg = (
                    "Bayern ALKIS is missing state-level attributes: "
                    f"{records.columns.tolist()}"
                )
                raise SystemExit(msg)
            level = (
                records[columns["art"]]
                .fillna("")
                .astype(str)
                .str.strip()
                .str.casefold()
            )
            state_keys = (
                records[columns["rs"]].fillna("").astype(str).str.strip()
            )
            names = (
                records[columns["name"]]
                .fillna("")
                .astype(str)
                .str.strip()
                .str.casefold()
            )
            bavaria = records[
                level.eq("bundesland")
                & state_keys.str.fullmatch("09(?:0{1,13})?")
                & names.isin(["bayern", "freistaat bayern"])
            ]
            snapshot = ""
            if "aktualit" in columns:
                snapshot = ", ".join(
                    sorted(
                        bavaria[columns["aktualit"]]
                        .dropna()
                        .astype(str)
                        .unique()
                    )
                )
            source_details["boundary"] = {
                "path": boundary_path.name,
                "sha256": boundary_hash,
                "source": ALKIS_URL,
                "publisher": "Bayerische Vermessungsverwaltung",
                "license": "CC BY 4.0",
                "source_layer": members[0],
                "feature_update": snapshot,
            }
        else:
            receipt = json.loads(bkg_receipt.read_text(encoding="utf-8"))
            if (
                not receipt.get("url")
                or not receipt.get("archive_url")
                or not receipt.get("snapshot")
            ):
                msg = (
                    "Bayern VG250 receipt needs source and archive URLs "
                    "and a snapshot date"
                )
                raise SystemExit(msg)
            for component in bkg_components:
                with component.open("rb") as stream:
                    digest = hashlib.file_digest(stream, "sha256").hexdigest()
                if receipt.get("sha256", {}).get(component.name) != digest:
                    msg = (
                        f"Bayern VG250 receipt does not match {component.name}"
                    )
                    raise SystemExit(msg)
            records = geopandas.read_file(bkg)
            if not {"ADE", "GF", "BSG", "ARS", "GEN"} <= set(records.columns):
                msg = (
                    "Bayern VG250 is missing state-level attributes: "
                    f"{records.columns.tolist()}"
                )
                raise SystemExit(msg)
            bavaria = records[
                (records["ADE"] == BKG_STATE_LEVEL)
                & (records["GF"] == BKG_MAIN_GEOMETRY)
                & (records["BSG"] == 1)
                & records["ARS"].astype(str).eq("09")
                & records["GEN"].eq("Bayern")
            ]
            source_details["boundary"] = {
                "path": boundary_path.name,
                "sha256": receipt["sha256"],
                "source": receipt["url"],
                "archive_url": receipt["archive_url"],
                "publisher": (
                    "GeoBasis-DE / Bundesamt für Kartographie und Geodäsie"
                ),
                "license": "https://www.govdata.de/dl-de/by-2-0",
                "attribution": "© GeoBasis-DE / BKG 2021 (Daten verändert)",
                "product": BKG_URL,
                "source_layer": "VG250_LAN",
                "snapshot": receipt["snapshot"],
                "scale": "1:250,000",
                "feature_filter": "ADE=2, GF=4, BSG=1, ARS=09, GEN=Bayern",
                "excluded_special_water_area": (
                    "Bayern (Bodensee), GF=1, BSG=9"
                ),
            }

        if len(bavaria) != 1 or bavaria.crs is None:
            msg = (
                "Bayern requires one official state-level record with a "
                f"CRS, found {len(bavaria)}"
            )
            raise SystemExit(msg)
        original = bavaria.geometry.iloc[0]
        if (
            original is None
            or original.is_empty
            or original.geom_type not in {"Polygon", "MultiPolygon"}
        ):
            msg = "Bayern state source is missing a polygon"
            raise SystemExit(msg)
        source_validity = shapely.is_valid_reason(original)
        before = bavaria.to_crs(3035).geometry.iloc[0]
        projected = before
        if not original.is_valid or not before.is_valid:
            rebuilt = shapely.make_valid(original, method="linework")
            parts = shapely.get_parts(shapely.get_parts(rebuilt))
            polygons = [
                part
                for part in parts
                if part.geom_type == "Polygon" and part.area > 0
            ]
            repaired = shapely.union_all(polygons)
            if repaired.is_empty:
                msg = (
                    "Bayern topology repair found no positive-area "
                    f"polygon: {source_validity}"
                )
                raise SystemExit(msg)
            projected = (
                geopandas.GeoSeries([repaired], crs=bavaria.crs)
                .to_crs(3035)
                .iloc[0]
            )
            if abs(projected.area - before.area) > max(1, 1e-9 * before.area):
                area_change = projected.area - before.area
                msg = (
                    f"Bayern topology repair area delta: {area_change:.6f} m²"
                )
                raise SystemExit(msg)
        if not projected.is_valid:
            reason = shapely.is_valid_reason(projected)
            msg = f"Bayern state polygon is invalid: {reason}"
            raise SystemExit(msg)
        equal_area = Transformer.from_crs(4326, 3035, always_xy=True)
        munich = Point(*equal_area.transform(11.5755, 48.1374))
        leipzig = Point(*equal_area.transform(12.3731, 51.3397))
        area_km2 = projected.area / 1e6
        if (
            not projected.contains(munich)
            or projected.covers(leipzig)
            or not MIN_BAVARIA_AREA_KM2 <= area_km2 <= MAX_BAVARIA_AREA_KM2
        ):
            msg = (
                "Bayern state polygon failed Munich, Leipzig or area checks "
                f"({area_km2:.3f} km²)"
            )
            raise SystemExit(msg)
        boundary_info = source_details["boundary"]
        boundary_info.update(
            {
                "state_code": "09",
                "area_km2": area_km2,
                "source_validity": source_validity,
                "source_area_km2": before.area / 1e6,
                "repair_area_delta_m2": projected.area - before.area,
                "repair": "GEOS linework polygon parts"
                if projected is not before
                else None,
                "polygon_parts": int(shapely.get_num_geometries(projected)),
                "output_crs": "EPSG:3035",
            }
        )
        if args.fixture:
            boundary_info["source"] = "synthetic fixture"
        geopandas.GeoDataFrame(
            {
                "state_code": ["09"],
                "name": ["Bayern"],
                "source_sha256": [boundary_hash],
                "source_url": [boundary_info["source"]],
                "source_date": [
                    boundary_info.get(
                        "snapshot", boundary_info.get("feature_update", "")
                    )
                ],
                "attribution": [
                    boundary_info.get(
                        "attribution", boundary_info["publisher"]
                    )
                ],
            },
            geometry=[projected],
            crs=3035,
        ).to_file(
            stage / "bayern.gpkg", layer="bayern", driver="GPKG", index=False
        )

    if "era5" in selected:
        era5_fields = {
            "geopotential_at_surface": ("z", 129),
            "land_sea_mask": ("lsm", 172),
            "high_vegetation_cover": ("cvh", 28),
            "low_vegetation_cover": ("cvl", 27),
        }
        field_data = {}
        if args.fixture:
            with era5.open("rb") as source:
                digest = hashlib.file_digest(source, "sha256").hexdigest()
            source_details["era5"] = {
                "source": "synthetic fixture",
                "regional_file": era5.name,
                "sha256": digest,
            }
            with xr.open_dataset(era5) as dataset:
                for name in era5_fields:
                    if name not in dataset:
                        msg = f"ARCO regional input is missing {name}"
                        raise SystemExit(msg)
                    field = dataset[name]
                    if set(field.dims) != {"latitude", "longitude"}:
                        msg = (
                            f"ARCO regional field {name} has unexpected "
                            f"dimensions {field.dims}"
                        )
                        raise SystemExit(msg)
                    field = field.sel(latitude=lat, longitude=lon).transpose(
                        "latitude", "longitude"
                    )
                    field_data[name] = (
                        field.values,
                        field.attrs.get("units", ""),
                    )
        else:
            with urlopen(  # ruff: ignore[suspicious-url-open-usage]
                f"{ARCO_URL}/.zmetadata", timeout=45
            ) as response:
                meta_bytes = response.read(ARCO_MAX_METADATA_BYTES + 1)
            if len(meta_bytes) > ARCO_MAX_METADATA_BYTES:
                msg = "ARCO consolidated metadata exceeds the expected size"
                raise SystemExit(msg)
            metadata = json.loads(meta_bytes)["metadata"]
            chunk_hashes = {
                ".zmetadata": hashlib.sha256(meta_bytes).hexdigest()
            }
            bytes_read = len(meta_bytes)
            arrays = {}
            first_index = None
            for name in ("time", "latitude", "longitude", *era5_fields):
                definition = metadata[f"{name}/.zarray"]
                attributes = metadata[f"{name}/.zattrs"]
                dimensions = attributes["_ARRAY_DIMENSIONS"]
                grid_shape = (721, 1440)
                expected_dims = (
                    [name]
                    if name not in era5_fields
                    else ["time", "latitude", "longitude"]
                )
                if dimensions != expected_dims:
                    msg = f"ARCO {name} dimensions changed: {dimensions}"
                    raise SystemExit(msg)
                if (
                    definition["zarr_format"] != ARCO_ZARR_VERSION
                    or definition["order"] != "C"
                    or definition["filters"]
                    or definition.get("dimension_separator", ".") != "."
                ):
                    msg = f"ARCO {name} has unexpected Zarr encoding"
                    raise SystemExit(msg)
                if name in era5_fields:
                    chunk_shape = (1, *grid_shape)
                    if (
                        tuple(definition["chunks"]) != chunk_shape
                        or tuple(definition["shape"][1:]) != grid_shape
                    ):
                        msg = f"ARCO {name} chunk shape changed"
                        raise SystemExit(msg)
                    chunk_ids = [f"{first_index}.0.0"]
                else:
                    chunk_shape = tuple(definition["chunks"])
                    chunk_ids = ["0"]
                for chunk_id in chunk_ids:
                    object_name = f"{name}/{chunk_id}"
                    with urlopen(  # ruff: ignore[suspicious-url-open-usage]
                        f"{ARCO_URL}/{object_name}", timeout=45
                    ) as response:
                        payload = response.read(ARCO_MAX_CHUNK_BYTES + 1)
                    if len(payload) > ARCO_MAX_CHUNK_BYTES:
                        msg = (
                            f"ARCO chunk {object_name} exceeds the size limit"
                        )
                        raise SystemExit(msg)
                    bytes_read += len(payload)
                    chunk_hashes[object_name] = hashlib.sha256(
                        payload
                    ).hexdigest()
                    array = np.frombuffer(
                        get_codec(definition["compressor"]).decode(payload),
                        dtype=definition["dtype"],
                    ).reshape(chunk_shape)
                if name == "time":
                    if (
                        attributes["units"]
                        != "hours since 1900-01-01 00:00:00"
                        or attributes["calendar"] != "proleptic_gregorian"
                    ):
                        msg = "ARCO time units or calendar changed"
                        raise SystemExit(msg)
                    stamp = int(
                        (
                            reference_time
                            - datetime(1900, 1, 1, tzinfo=timezone.utc)
                        ).total_seconds()
                        / 3600
                    )
                    first_index = stamp - int(array[0])
                    if not 0 <= first_index < definition["shape"][0]:
                        msg = f"ARCO missing {reference_time.isoformat()}"
                        raise SystemExit(msg)
                    chunk_index, offset = divmod(first_index, chunk_shape[0])
                    object_name = f"time/{chunk_index}"
                    with urlopen(  # ruff: ignore[suspicious-url-open-usage]
                        f"{ARCO_URL}/{object_name}", timeout=45
                    ) as response:
                        payload = response.read(ARCO_MAX_CHUNK_BYTES + 1)
                    if len(payload) > ARCO_MAX_CHUNK_BYTES:
                        msg = (
                            f"ARCO chunk {object_name} exceeds the size limit"
                        )
                        raise SystemExit(msg)
                    bytes_read += len(payload)
                    chunk_hashes[object_name] = hashlib.sha256(
                        payload
                    ).hexdigest()
                    time_chunk = np.frombuffer(
                        get_codec(definition["compressor"]).decode(payload),
                        dtype=definition["dtype"],
                    )
                    if int(time_chunk[offset]) != stamp:
                        msg = f"ARCO timestamp mismatch: {reference_time}"
                        raise SystemExit(msg)
                elif name in {"latitude", "longitude"}:
                    expected = lat if name == "latitude" else lon
                    matches = array[:, None] == expected[None, :]
                    if not np.all(matches.sum(axis=0) == 1):
                        msg = (
                            f"ARCO {name} coordinate is missing or duplicated"
                        )
                        raise SystemExit(msg)
                    arrays[name] = matches.argmax(axis=0)
                else:
                    region = array[0][
                        np.ix_(arrays["latitude"], arrays["longitude"])
                    ]
                    field_data[name] = (region, attributes["units"])
            source_details["era5"] = {
                "source": ARCO_URL,
                "reference_time": reference_time.isoformat(),
                "bytes_read": bytes_read,
                "sha256": chunk_hashes,
                "attribution": (
                    "Contains modified Copernicus Climate Change Service "
                    "Information"
                ),
                "license": (
                    "https://cds.climate.copernicus.eu/licences/"
                    "licence-to-use-copernicus-products"
                ),
            }

        for name, (values, units) in field_data.items():
            if values.shape != shape or not np.isfinite(values).all():
                msg = (
                    f"ARCO {name} has missing or misaligned values "
                    "on the G4 weather grid"
                )
                raise SystemExit(msg)
            if name == "geopotential_at_surface":
                if units not in {"m**2 s**-2", "m2 s-2", "m^2 s^-2"}:
                    msg = f"ARCO {name} unit must be m²/s², found {units!r}"
                    raise SystemExit(msg)
            elif units not in {
                "1",
                "(0 - 1)",
                "fraction",
                "dimensionless",
            } or np.any((values < 0) | (values > 1)):
                msg = (
                    f"ARCO {name} must be a dimensionless proportion in [0,1]"
                )
                raise SystemExit(msg)
        if np.any(
            field_data["high_vegetation_cover"][0]
            + field_data["low_vegetation_cover"][0]
            > MAX_VEGETATION_COVER
        ):
            msg = (
                "ARCO high_vegetation_cover and low_vegetation_cover exceed 1"
            )
            raise SystemExit(msg)

        with (stage / "phys.sfc").open("wb") as stream:
            for name, (_, parameter_id) in era5_fields.items():
                keys = {
                    "centre": 98,
                    "subCentre": 0,
                    "table2Version": 128,
                    "paramId": parameter_id,
                    "typeOfLevel": "surface",
                    "Ni": lon.size,
                    "Nj": lat.size,
                    "latitudeOfFirstGridPointInDegrees": lat[-1],
                    "latitudeOfLastGridPointInDegrees": lat[0],
                    "longitudeOfFirstGridPointInDegrees": lon[0],
                    "longitudeOfLastGridPointInDegrees": lon[-1],
                    "iDirectionIncrementInDegrees": 0.25,
                    "jDirectionIncrementInDegrees": 0.25,
                    "iScansNegatively": 0,
                    "jScansPositively": 0,
                    "jPointsAreConsecutive": 0,
                    "dataDate": 20200301,
                    "dataTime": 0,
                    "bitsPerValue": 24,
                }
                handle = eccodes.codes_grib_new_from_samples(
                    "regular_ll_sfc_grib1"
                )
                try:
                    eccodes.codes_set_key_vals(handle, keys)
                    eccodes.codes_set_values(
                        handle, field_data[name][0][::-1].ravel()
                    )
                    eccodes.codes_write(handle, stream)
                finally:
                    eccodes.codes_release(handle)

    output_fields = {}
    if "c4" in selected:
        with c4_path.open("rb") as source:
            digest = hashlib.file_digest(source, "sha256").hexdigest()
        with xr.open_dataset(c4_path) as c4:
            c4_candidates = [
                name
                for name, variable in c4.data_vars.items()
                if isinstance(name, str)
                and variable.ndim == C4_DIMENSION_COUNT
                and name.casefold()
                in {
                    "c4_total",
                    "total_c4",
                    "c4_area",
                    "c4_fraction",
                    "c4_frac",
                }
            ]
            if len(c4_candidates) != 1:
                msg = (
                    "2019 C4 requires one identifiable total fraction field: "
                    f"{list(c4.data_vars)}"
                )
                raise SystemExit(msg)
            name = c4_candidates[0]
            fraction = c4[name]
            dimension_names = {}
            for role, allowed in {
                "time": {"time", "year", "years"},
                "lat": {"lat", "latitude"},
                "lon": {"lon", "longitude"},
            }.items():
                matches = [
                    dim
                    for dim in fraction.dims
                    if isinstance(dim, str)
                    and dim.casefold() in allowed
                    and dim in fraction.coords
                ]
                if len(matches) != 1:
                    msg = (
                        f"2019 C4 {name} cannot identify {role} "
                        f"in {fraction.dims}"
                    )
                    raise SystemExit(msg)
                dimension_names[role] = matches[0]
            time_dim = dimension_names["time"]
            lat_dim = dimension_names["lat"]
            lon_dim = dimension_names["lon"]
            time = fraction[time_dim]
            years = (
                time.dt.year.values
                if time.dtype.kind in {"M", "O"}
                else time.values
            )
            year_idx = np.flatnonzero(years == C4_YEAR)
            if year_idx.size != 1:
                msg = f"2019 C4 source requires a unique 2019 record: {years}"
                raise SystemExit(msg)
            fraction = fraction.isel({time_dim: int(year_idx[0])}).transpose(
                lat_dim, lon_dim
            )
            fraction = fraction.assign_coords(
                {lon_dim: (fraction[lon_dim] + 180) % 360 - 180}
            )
            fraction = fraction.sortby(lat_dim).sortby(lon_dim)
            variable_units = fraction.attrs.get("units", "")
            units = (
                variable_units.strip().casefold()
                if isinstance(variable_units, str)
                else None
            )
            percent_units = {"%", "percent", "percentage"}
            fraction_units = {
                "1",
                "fraction",
                "dimensionless",
                "m2 m-2",
                "m2/m2",
            }
            area_metadata = c4.attrs.get(C4_AREA_UNITS_ATTRIBUTE)
            units_source = None
            if (
                name.casefold() == "c4_area"
                and isinstance(area_metadata, str)
                and area_metadata == C4_AREA_UNITS_METADATA
            ):
                if units is None or (units and units not in percent_units):
                    message = (
                        f"2019 C4 {name} has conflicting fraction units: "
                        f"{variable_units!r} and {area_metadata!r}"
                    )
                    raise SystemExit(message)
                if not units:
                    units = "%"
                units_source = {C4_AREA_UNITS_ATTRIBUTE: area_metadata}
            if units not in percent_units | fraction_units:
                message = (
                    f"2019 C4 {name} has no verifiable fraction unit: "
                    f"{variable_units!r}"
                )
                raise SystemExit(message)
            source_lat = fraction[lat_dim].values.astype("float64")
            source_lon = fraction[lon_dim].values.astype("float64")

            edge_sets = []
            index_sets = []
            for coords, target in (
                (source_lat, lat_edges),
                (source_lon, lon_edges),
            ):
                if (
                    coords.size < MIN_SOURCE_GRID_CENTERS
                    or not np.isfinite(coords).all()
                ):
                    msg = "2019 C4 source coordinates are missing or invalid"
                    raise SystemExit(msg)
                delta = np.diff(coords)
                if not np.all(delta > 0) or not np.allclose(
                    delta, delta[0], rtol=1e-5, atol=1e-8
                ):
                    msg = "2019 C4 grid requires regular, unique centers"
                    raise SystemExit(msg)
                edges = np.r_[coords - delta[0] / 2, coords[-1] + delta[0] / 2]
                index = np.flatnonzero(
                    (edges[:-1] < target[-1]) & (edges[1:] > target[0])
                )
                if index.size == 0:
                    msg = "2019 C4 source does not overlap the G4 grid"
                    raise SystemExit(msg)
                edge_sets.append(edges[index[0] : index[-1] + 2])
                index_sets.append(index)
            values = fraction.isel(
                {lat_dim: index_sets[0], lon_dim: index_sets[1]}
            ).values.astype("float64")
            if units in percent_units:
                values /= 100
            valid = ~np.isnan(values)
            if np.any(valid & ((values < 0) | (values > 1))):
                msg = f"2019 C4 {name} contains values outside [0,1]"
                raise SystemExit(msg)

        rectangular = Transformer.from_crs(4326, 6933, always_xy=True)
        source_lat_edges, source_lon_edges = edge_sets[0], edge_sets[1]
        target_x, _ = rectangular.transform(
            lon_edges, np.full_like(lon_edges, 49)
        )
        _, target_y = rectangular.transform(
            np.full_like(lat_edges, 12), lat_edges
        )
        source_x, _ = rectangular.transform(
            source_lon_edges, np.full_like(source_lon_edges, 49)
        )
        _, source_y = rectangular.transform(
            np.full_like(source_lat_edges, 12), source_lat_edges
        )
        wx = np.maximum(
            0,
            np.minimum(target_x[1:, None], source_x[None, 1:])
            - np.maximum(target_x[:-1, None], source_x[None, :-1]),
        )
        wy = np.maximum(
            0,
            np.minimum(target_y[1:, None], source_y[None, 1:])
            - np.maximum(target_y[:-1, None], source_y[None, :-1]),
        )
        valid_area = wy @ valid.astype("float64") @ wx.T
        total_area = np.diff(target_y)[:, None] * np.diff(target_x)[None, :]
        summed = wy @ np.where(valid, values, 0) @ wx.T
        averaged = np.divide(
            summed,
            valid_area,
            out=np.full(shape, np.nan),
            where=valid_area > 0,
        )
        output_fields["c4_frac"] = (2019, averaged, valid_area / total_area)
        source_details["c4_frac"] = {
            "source": "synthetic fixture" if args.fixture else C4_URL,
            "path": c4_path.name,
            "sha256": digest,
            "version": "2.2",
            "license": "CC BY 4.0",
            "year": 2019,
            "variable": name,
            "units": units,
            "method": "area-weighted fraction over valid source support",
        }
        if units_source is not None:
            source_details["c4_frac"]["units_source"] = units_source

    if "irrigation" in selected:
        member = None
        if irrigation_path == irrigation_zip:
            with irrigation_path.open("rb") as source:
                digest = hashlib.file_digest(source, "sha256").hexdigest()
            with ZipFile(irrigation_path) as archive:
                members = [
                    name
                    for name in archive.namelist()
                    if Path(name).name == irrigation_tiff.name
                ]
                if len(members) != 1:
                    message = (
                        f"ECIRAv2 requires exactly one {irrigation_tiff.name} "
                        f"member: {members}"
                    )
                    raise SystemExit(message)
                member = members[0]
                raster_content = archive.read(member)
        else:
            raster_content = irrigation_path.read_bytes()
            digest = hashlib.sha256(raster_content).hexdigest()
        with (
            MemoryFile(raster_content) as raster_file,
            raster_file.open() as raster,
        ):
            affine = raster.transform
            expected_grid = (
                raster.crs is not None
                and raster.crs.to_epsg() == EQUAL_AREA_EPSG
                and (affine.a, affine.b, affine.d, affine.e)
                == (SOURCE_PIXEL_METRES, 0, 0, -SOURCE_PIXEL_METRES)
            )
            if (
                raster.driver != "GTiff"
                or raster.count != 1
                or not expected_grid
            ):
                msg = (
                    "ECIRAv2 2020 requires an EPSG:3035 1 km north-up "
                    "single-band GeoTIFF"
                )
                raise SystemExit(msg)
            if raster.units[0] not in {None, "", "ha", "hectares"}:
                msg = f"ECIRAv2 2020 has unexpected units: {raster.units[0]}"
                raise SystemExit(msg)
            if raster.scales != (1.0,) or raster.offsets != (0.0,):
                msg = "ECIRAv2 2020 requires scale 1 and offset 0"
                raise SystemExit(msg)

            left, bottom = np.meshgrid(lon_edges[:-1], lat_edges[:-1])
            right, top = np.meshgrid(lon_edges[1:], lat_edges[1:])
            polygons = shapely.segmentize(
                shapely.box(left, bottom, right, top), 0.005
            )
            transformer = Transformer.from_crs(4326, 3035, always_xy=True)
            polygons = shapely.transform(
                polygons, transformer.transform, interleaved=False
            )
            bounds = shapely.bounds(polygons)
            cols_begin = np.maximum(
                0, np.floor((bounds[:, :, 0] - affine.c) / 1000).astype(int)
            )
            cols_end = np.minimum(
                raster.width,
                np.ceil((bounds[:, :, 2] - affine.c) / 1000).astype(int),
            )
            rows_begin = np.maximum(
                0, np.floor((affine.f - bounds[:, :, 3]) / 1000).astype(int)
            )
            rows_end = np.minimum(
                raster.height,
                np.ceil((affine.f - bounds[:, :, 1]) / 1000).astype(int),
            )
            col0, col1 = cols_begin.min(), cols_end.max()
            row0, row1 = rows_begin.min(), rows_end.max()
            if col1 <= col0 or row1 <= row0:
                msg = "ECIRAv2 2020 raster does not cover the G4 grid"
                raise SystemExit(msg)
            hectares = raster.read(
                1,
                window=Window(col0, row0, col1 - col0, row1 - row0),
                masked=True,
            )
            valid = ~np.ma.getmaskarray(hectares)
            values = np.asarray(hectares.data, dtype=np.float64)
            valid_values = values[valid]
            if not np.isfinite(valid_values).all():
                message = "ECIRAv2 2020 has nonfinite unmasked hectares"
                raise SystemExit(message)
            if np.any(
                (valid_values < 0) | (valid_values > HECTARES_PER_SOURCE_PIXEL)
            ):
                message = (
                    "ECIRAv2 2020 has valid hectares outside [0,100] "
                    "per square kilometre"
                )
                raise SystemExit(message)

            overlap_area = np.zeros(shape)
            irrigation_area = np.zeros(shape)
            for y, x in np.ndindex(shape):
                begin_x, end_x = cols_begin[y, x], cols_end[y, x]
                begin_y, end_y = rows_begin[y, x], rows_end[y, x]
                if end_x <= begin_x or end_y <= begin_y:
                    continue
                rows, cols = np.meshgrid(
                    np.arange(begin_y, end_y),
                    np.arange(begin_x, end_x),
                    indexing="ij",
                )
                known = valid[rows - row0, cols - col0]
                rows, cols = rows[known], cols[known]
                pixel_x = affine.c + 1000 * cols
                pixel_y = affine.f - 1000 * rows
                pixels = shapely.box(
                    pixel_x, pixel_y - 1000, pixel_x + 1000, pixel_y
                )
                overlap = shapely.area(
                    shapely.intersection(polygons[y, x], pixels)
                )
                overlap_area[y, x] = overlap.sum()
                pixel_hectares = values[rows - row0, cols - col0]
                irrigation_area[y, x] = (
                    np.dot(overlap, pixel_hectares) / HECTARES_PER_SOURCE_PIXEL
                )

            total_area = shapely.area(polygons)
            irrigated_fraction = irrigation_area / total_area
        if not np.any(overlap_area > 0):
            message = (
                "ECIRAv2 2020 has no valid source coverage on the G4 grid"
            )
            raise SystemExit(message)
        if not args.fixture and not np.any(irrigation_area > 0):
            message = "ECIRAv2 2020 has no positive irrigation on the G4 grid"
            raise SystemExit(message)
        output_fields["irrigated_area"] = (
            2020,
            irrigated_fraction,
            overlap_area / total_area,
        )
        source_details["irrigated_area"] = {
            "source": "synthetic fixture" if args.fixture else IRRIGATION_URL,
            "path": irrigation_path.name,
            "sha256": digest,
            "version": "2",
            "license": "CC BY",
            "year": 2020,
            "units": "ha per 1 km² source cell",
            "method": (
                "allocated irrigated area divided by "
                "the entire weather cell area"
            ),
            "coverage_definition": IRRIGATION_COVERAGE_DEFINITION,
        }
        if member is not None:
            source_details["irrigated_area"]["member"] = member

    for name, (year, values, source_coverage) in output_fields.items():
        if np.any(
            (source_coverage < -COVERAGE_TOLERANCE)
            | (source_coverage > 1 + COVERAGE_TOLERANCE)
        ):
            msg = f"{year} {name} overlap exceeds the target cell area"
            raise SystemExit(msg)
        coverage = np.clip(source_coverage, 0, 1)
        y, x = np.where(coverage == 0)
        coverage_details[name] = {
            "minimum": float(coverage.min()),
            "mean": float(coverage.mean()),
            "partial_cells": int(
                np.sum((coverage > 0) & (coverage < 1 - COVERAGE_TOLERANCE))
            ),
            "unsupported_cells": [
                [float(lat[row]), float(lon[col])]
                for row, col in zip(y, x, strict=True)
            ],
        }
        details = json.dumps(coverage_details[name], sort_keys=True)
        sys.stdout.write(f"{year} {name} coverage {details}\n")
        sys.stdout.flush()
        if name == "c4_frac" and y.size:
            msg = (
                f"{year} {name} missing all valid source coverage "
                f"in {y.size} weather cells"
            )
            raise SystemExit(msg)
        if not np.isfinite(values).all() or np.any(
            (values < -COVERAGE_TOLERANCE) | (values > 1 + COVERAGE_TOLERANCE)
        ):
            msg = f"{year} {name} is not a finite proportion in [0,1]"
            raise SystemExit(msg)
        nc = xr.Dataset(
            {
                name: (
                    ("time", "lat", "lon"),
                    np.clip(values, 0, 1)[None].astype("float32"),
                    {"units": "1"},
                ),
                "valid_fraction": (
                    ("time", "lat", "lon"),
                    coverage[None].astype("float32"),
                    {
                        "units": "1",
                        "long_name": (
                            "Fraction of target cell with valid source support"
                        ),
                    },
                ),
            },
            coords={
                "time": (
                    "time",
                    [0],
                    {
                        "units": f"hours since {year}-01-01 00:00:00 UTC",
                        "calendar": "standard",
                    },
                ),
                "lat": ("lat", lat, {"units": "degrees_north"}),
                "lon": ("lon", lon, {"units": "degrees_east"}),
            },
            attrs={
                "title": name,
                "source_year": year,
                "source": source_details[name]["source"],
            },
        )
        if name == "irrigated_area":
            nc["valid_fraction"].attrs["comment"] = (
                IRRIGATION_COVERAGE_DEFINITION
            )
        nc.to_netcdf(stage / f"{name}.nc")

    input_summary = {"synthetic": args.fixture, "inputs": source_details}
    sys.stdout.write(json.dumps(input_summary, ensure_ascii=False) + "\n")
    sys.stdout.flush()
    staged_files = sorted(stage.iterdir())
    with (inputs / ".static.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        out.mkdir(exist_ok=True)
        current_manifest = out / "manifest.json"
        for product in staged_files:
            existing = out / product.name
            if not existing.exists():
                continue
            if product.name == "bayern.gpkg":
                existing_state = geopandas.read_file(existing, layer="bayern")
                incoming_state = geopandas.read_file(product, layer="bayern")
                same = (
                    existing_state.crs == incoming_state.crs
                    and list(existing_state.columns)
                    == list(incoming_state.columns)
                    and existing_state.drop(columns="geometry").equals(
                        incoming_state.drop(columns="geometry")
                    )
                    and existing_state.geometry.geom_equals_exact(
                        incoming_state.geometry, tolerance=0
                    ).all()
                )
            else:
                with product.open("rb") as left, existing.open("rb") as right:
                    same = (
                        hashlib.file_digest(left, "sha256").digest()
                        == hashlib.file_digest(right, "sha256").digest()
                    )
            if not same:
                msg = (
                    f"Static product conflicts with existing file: {existing}"
                )
                raise SystemExit(msg)
        for product in staged_files:
            existing = out / product.name
            if not existing.exists():
                os.link(product, existing)
            with existing.open("rb") as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
            sys.stdout.write(f"{digest}  {existing}\n")

        if args.only is None:
            products = {}
            for product in staged_files:
                with (out / product.name).open("rb") as stream:
                    products[product.name] = {
                        "sha256": hashlib.file_digest(
                            stream, "sha256"
                        ).hexdigest()
                    }
            manifest = {
                "synthetic": args.fixture,
                "grid": {
                    "epsg": 4326,
                    "longitude": lon.tolist(),
                    "latitude": lat.tolist(),
                },
                "inputs": source_details,
                "valid_source_coverage": coverage_details,
                "outputs": products,
            }
            git = shutil.which("git")
            if git is not None:
                revision = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
                    [git, "rev-parse", "HEAD"],
                    capture_output=True,
                    encoding="utf-8",
                    check=False,
                )
                if revision.returncode == 0:
                    manifest["code_sha"] = revision.stdout.strip()
            if not current_manifest.exists():
                pending = stage / "manifest.json"
                pending.write_text(
                    json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
                    encoding="utf-8",
                )
                os.link(pending, current_manifest)
            else:
                published = json.loads(
                    current_manifest.read_text(encoding="utf-8")
                )
                for key in (
                    "synthetic",
                    "grid",
                    "inputs",
                    "valid_source_coverage",
                    "outputs",
                ):
                    if published.get(key) != manifest[key]:
                        msg = f"Existing static manifest disagrees on {key}"
                        raise SystemExit(msg)
