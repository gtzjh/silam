"""Prepare SILAM static meteorology and the official Bavarian state polygon.

Use alkis-verwaltung.zip, C4_distribution_NUS_v2.2.nc and exactly one of
Total_IR.zip or Total_IR_A_2020.tif in --raw/physiography. For the BKG
alternative, supply the official VG250_LAN shapefile and its sidecars,
with their source URL, date and SHA256 values in
VG250_LAN.source.json. The ERA5 source is public ARCO. A regional
arco-physiography.nc in the same directory can supply synthetic test inputs
when --fixture is enabled.
"""

import argparse
import fcntl
import hashlib
import json
import os
import subprocess
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

import eccodes
import geopandas as gpd
import numpy as np
import shapely
import xarray as xr
from numcodecs import get_codec
from pyproj import Transformer
from rasterio.io import MemoryFile
from rasterio.windows import Window
from shapely.geometry import Point

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--raw", required=True, type=Path)
parser.add_argument("--root", required=True, type=Path)
parser.add_argument("--fixture", action="store_true", help="Use synthetic A5 inputs in an isolated root.")
parser.add_argument(
    "--only",
    choices=["boundary", "era5", "c4", "irrigation"],
    help="Prepare one component independently. A complete static set requires the full run.",
)
args = parser.parse_args()

raw = args.raw / "physiography"
inputs = args.root / "inputs"
out = inputs / "static"
selected = {args.only} if args.only else {"boundary", "era5", "c4", "irrigation"}
bvv = raw / "alkis-verwaltung.zip"
bkg = raw / "VG250_LAN.shp"
bkg_components = [bkg.with_suffix(suffix) for suffix in (".shp", ".shx", ".dbf", ".prj", ".cpg")]
bkg_receipt = raw / "VG250_LAN.source.json"
era5 = raw / "arco-physiography.nc"
c4_path = raw / "C4_distribution_NUS_v2.2.nc"
irrigation_zip = raw / "Total_IR.zip"
irrigation_tiff = raw / "Total_IR_A_2020.tif"
arco_url = "https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
alkis_url = "https://geodaten.bayern.de/odd/m/4/verwaltung/alkis-verwaltung.zip"
bkg_url = "https://gdz.bkg.bund.de/index.php/default/verwaltungsgebiete-1-250-000-stand-01-01-vg250-01-01.html"
c4_url = "https://doi.org/10.5281/zenodo.10516423"
irrigation_url = "https://doi.org/10.5281/zenodo.15569388"
C4_AREA_UNITS_ATTRIBUTE = "C4 area abundance in each pixel"
C4_AREA_UNITS_METADATA = "unit: percentage of land surface area, range: 0-100"
required = []
if "boundary" in selected:
    required.extend([bvv] if bvv.exists() or not bkg.exists() else [*bkg_components, bkg_receipt])
if "era5" in selected and args.fixture:
    required.append(era5)
if "c4" in selected:
    required.append(c4_path)
irrigation_sources = []
if "irrigation" in selected:
    irrigation_sources = [
        path for path in (irrigation_zip, irrigation_tiff) if path.exists()
    ]
    if len(irrigation_sources) > 1:
        message = (
            f"ECIRAv2 2020: provide exactly one of {irrigation_zip.name} "
            f"or {irrigation_tiff.name}"
        )
        raise SystemExit(message)
    required.extend(irrigation_sources)
missing = [str(path) for path in required if not path.is_file()]
if "irrigation" in selected and not irrigation_sources:
    missing.append(f"{irrigation_zip} or {irrigation_tiff}")
if missing:
    raise SystemExit(f"Missing source files: {', '.join(missing)}")
if not args.fixture:
    for name, digest in [
        (c4_path, "1716c1c19b3b4071f44acf9675fa3257"),
        (irrigation_zip, "211e49a8b155a64b36f11323c008bd40"),
    ]:
        if name in required:
            with name.open("rb") as stream:
                if hashlib.file_digest(stream, "md5").hexdigest() != digest:
                    raise SystemExit(f"{name.name} does not match the published Zenodo MD5 {digest}")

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
                    path for path in archive.namelist()
                    if Path(path).name.casefold() == "verwaltungseinheit.shp"
                ]
            if len(members) != 1:
                raise SystemExit(f"Bayern ALKIS has no unique VerwaltungsEinheit.shp: {members}")
            records = gpd.read_file(f"zip://{bvv.resolve()}!{members[0]}", encoding="UTF-8")
            columns = {column.casefold(): column for column in records.columns}
            if not {"art", "rs", "name"} <= columns.keys():
                raise SystemExit(f"Bayern ALKIS is missing state-level attributes: {records.columns.tolist()}")
            level = records[columns["art"]].fillna("").astype(str).str.strip().str.casefold()
            state_keys = records[columns["rs"]].fillna("").astype(str).str.strip()
            names = records[columns["name"]].fillna("").astype(str).str.strip().str.casefold()
            bavaria = records[level.eq("bundesland") & state_keys.str.fullmatch("09(?:0{1,13})?")
                              & names.isin(["bayern", "freistaat bayern"])]
            snapshot = ""
            if "aktualit" in columns:
                snapshot = ", ".join(sorted(bavaria[columns["aktualit"]].dropna().astype(str).unique()))
            source_details["boundary"] = {
                "path": boundary_path.name,
                "sha256": boundary_hash,
                "source": alkis_url,
                "publisher": "Bayerische Vermessungsverwaltung",
                "license": "CC BY 4.0",
                "source_layer": members[0],
                "feature_update": snapshot,
            }
        else:
            receipt = json.loads(bkg_receipt.read_text(encoding="utf-8"))
            if not receipt.get("url") or not receipt.get("archive_url") or not receipt.get("snapshot"):
                raise SystemExit("Bayern VG250 receipt needs source and archive URLs and a snapshot date")
            for component in bkg_components:
                with component.open("rb") as stream:
                    digest = hashlib.file_digest(stream, "sha256").hexdigest()
                if receipt.get("sha256", {}).get(component.name) != digest:
                    raise SystemExit(f"Bayern VG250 receipt does not match {component.name}")
            records = gpd.read_file(bkg)
            if not {"ADE", "GF", "BSG", "ARS", "GEN"} <= set(records.columns):
                raise SystemExit(f"Bayern VG250 is missing state-level attributes: {records.columns.tolist()}")
            bavaria = records[
                (records["ADE"] == 2) & (records["GF"] == 4) & (records["BSG"] == 1)
                & records["ARS"].astype(str).eq("09") & records["GEN"].eq("Bayern")
            ]
            source_details["boundary"] = {
                "path": boundary_path.name,
                "sha256": receipt["sha256"],
                "source": receipt["url"],
                "archive_url": receipt["archive_url"],
                "publisher": "GeoBasis-DE / Bundesamt für Kartographie und Geodäsie",
                "license": "https://www.govdata.de/dl-de/by-2-0",
                "attribution": "© GeoBasis-DE / BKG 2021 (Daten verändert)",
                "product": bkg_url,
                "source_layer": "VG250_LAN",
                "snapshot": receipt["snapshot"],
                "scale": "1:250,000",
                "feature_filter": "ADE=2, GF=4, BSG=1, ARS=09, GEN=Bayern",
                "excluded_special_water_area": "Bayern (Bodensee), GF=1, BSG=9",
            }

        if len(bavaria) != 1 or bavaria.crs is None:
            raise SystemExit(f"Bayern requires one official state-level record with a CRS, found {len(bavaria)}")
        original = bavaria.geometry.iloc[0]
        if original is None or original.is_empty or original.geom_type not in {"Polygon", "MultiPolygon"}:
            raise SystemExit("Bayern state source is missing a polygon")
        source_validity = shapely.is_valid_reason(original)
        before = bavaria.to_crs(3035).geometry.iloc[0]
        projected = before
        if not original.is_valid or not before.is_valid:
            rebuilt = shapely.make_valid(original, method="linework")
            parts = shapely.get_parts(shapely.get_parts(rebuilt))
            polygons = [part for part in parts if part.geom_type == "Polygon" and part.area > 0]
            repaired = shapely.union_all(polygons)
            if repaired.is_empty:
                raise SystemExit(f"Bayern topology repair found no positive-area polygon: {source_validity}")
            projected = gpd.GeoSeries([repaired], crs=bavaria.crs).to_crs(3035).iloc[0]
            if abs(projected.area - before.area) > max(1, 1e-9 * before.area):
                raise SystemExit(
                    f"Bayern topology repair changed area by {projected.area - before.area:.6f} m²"
                )
        if not projected.is_valid:
            raise SystemExit(f"Bayern state polygon is invalid: {shapely.is_valid_reason(projected)}")
        equal_area = Transformer.from_crs(4326, 3035, always_xy=True)
        munich = Point(*equal_area.transform(11.5755, 48.1374))
        leipzig = Point(*equal_area.transform(12.3731, 51.3397))
        area_km2 = projected.area / 1e6
        if not projected.contains(munich) or projected.covers(leipzig) or not 60_000 <= area_km2 <= 80_000:
            raise SystemExit(f"Bayern state polygon failed Munich, Leipzig or area checks ({area_km2:.3f} km²)")
        boundary_info = source_details["boundary"]
        boundary_info.update({
            "state_code": "09",
            "area_km2": area_km2,
            "source_validity": source_validity,
            "source_area_km2": before.area / 1e6,
            "repair_area_delta_m2": projected.area - before.area,
            "repair": "GEOS linework polygon parts" if projected is not before else None,
            "polygon_parts": int(shapely.get_num_geometries(projected)),
            "output_crs": "EPSG:3035",
        })
        if args.fixture:
            boundary_info["source"] = "synthetic fixture"
        gpd.GeoDataFrame(
            {"state_code": ["09"], "name": ["Bayern"],
             "source_sha256": [boundary_hash], "source_url": [boundary_info["source"]],
             "source_date": [boundary_info.get("snapshot", boundary_info.get("feature_update", ""))],
             "attribution": [boundary_info.get("attribution", boundary_info["publisher"])]},
            geometry=[projected],
            crs=3035,
        ).to_file(stage / "bayern.gpkg", layer="bayern", driver="GPKG", index=False)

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
                "source": "synthetic fixture", "regional_file": era5.name, "sha256": digest,
            }
            with xr.open_dataset(era5) as dataset:
                for name in era5_fields:
                    if name not in dataset:
                        raise SystemExit(f"ARCO regional input is missing {name}")
                    field = dataset[name]
                    if set(field.dims) != {"latitude", "longitude"}:
                        raise SystemExit(f"ARCO regional field {name} has unexpected dimensions {field.dims}")
                    field = field.sel(latitude=lat, longitude=lon).transpose("latitude", "longitude")
                    field_data[name] = (field.values, field.attrs.get("units", ""))
        else:
            try:
                with urlopen(f"{arco_url}/.zmetadata", timeout=45) as response:
                    meta_bytes = response.read(2_000_001)
                if len(meta_bytes) > 2_000_000:
                    raise SystemExit("ARCO consolidated metadata exceeds the expected size")
                metadata = json.loads(meta_bytes)["metadata"]
                chunk_hashes = {".zmetadata": hashlib.sha256(meta_bytes).hexdigest()}
                bytes_read = len(meta_bytes)
                arrays = {}
                first_index = None
                for name in ("time", "latitude", "longitude", *era5_fields):
                    definition = metadata[f"{name}/.zarray"]
                    attributes = metadata[f"{name}/.zattrs"]
                    dimensions = attributes["_ARRAY_DIMENSIONS"]
                    grid_shape = (721, 1440)
                    expected_dims = [name] if name not in era5_fields else ["time", "latitude", "longitude"]
                    if dimensions != expected_dims:
                        raise SystemExit(f"ARCO {name} dimensions changed: {dimensions}")
                    if (definition["zarr_format"] != 2 or definition["order"] != "C"
                            or definition["filters"] or definition.get("dimension_separator", ".") != "."):
                        raise SystemExit(f"ARCO {name} has unexpected Zarr encoding")
                    if name in era5_fields:
                        chunk_shape = (1, *grid_shape)
                        if tuple(definition["chunks"]) != chunk_shape or tuple(definition["shape"][1:]) != grid_shape:
                            raise SystemExit(f"ARCO {name} chunk shape changed")
                        chunk_ids = [f"{first_index}.0.0"]
                    else:
                        chunk_shape = tuple(definition["chunks"])
                        chunk_ids = ["0"]
                    for chunk_id in chunk_ids:
                        object_name = f"{name}/{chunk_id}"
                        with urlopen(f"{arco_url}/{object_name}", timeout=45) as response:
                            payload = response.read(5_000_001)
                        if len(payload) > 5_000_000:
                            raise SystemExit(f"ARCO {object_name} exceeds the expected chunk size")
                        bytes_read += len(payload)
                        chunk_hashes[object_name] = hashlib.sha256(payload).hexdigest()
                        array = np.frombuffer(
                            get_codec(definition["compressor"]).decode(payload),
                            dtype=definition["dtype"],
                        ).reshape(chunk_shape)
                    if name == "time":
                        if (attributes["units"] != "hours since 1900-01-01 00:00:00"
                                or attributes["calendar"] != "proleptic_gregorian"):
                            raise SystemExit("ARCO time units or calendar changed")
                        stamp = int((reference_time - datetime(1900, 1, 1, tzinfo=timezone.utc)).total_seconds() / 3600)
                        first_index = stamp - int(array[0])
                        if not 0 <= first_index < definition["shape"][0]:
                            raise SystemExit(f"ARCO has no {reference_time.isoformat()} snapshot")
                        chunk_index, offset = divmod(first_index, chunk_shape[0])
                        object_name = f"time/{chunk_index}"
                        with urlopen(f"{arco_url}/{object_name}", timeout=45) as response:
                            payload = response.read(5_000_001)
                        if len(payload) > 5_000_000:
                            raise SystemExit(f"ARCO {object_name} exceeds the expected chunk size")
                        bytes_read += len(payload)
                        chunk_hashes[object_name] = hashlib.sha256(payload).hexdigest()
                        time_chunk = np.frombuffer(
                            get_codec(definition["compressor"]).decode(payload), dtype=definition["dtype"]
                        )
                        if int(time_chunk[offset]) != stamp:
                            raise SystemExit(f"ARCO timestamp did not match {reference_time.isoformat()}")
                    elif name in {"latitude", "longitude"}:
                        expected = lat if name == "latitude" else lon
                        matches = array[:, None] == expected[None, :]
                        if not np.all(matches.sum(axis=0) == 1):
                            raise SystemExit(f"ARCO {name} coordinate is missing or duplicated")
                        arrays[name] = matches.argmax(axis=0)
                    else:
                        region = array[0][np.ix_(arrays["latitude"], arrays["longitude"])]
                        field_data[name] = (region, attributes["units"])
                source_details["era5"] = {
                    "source": arco_url,
                    "reference_time": reference_time.isoformat(),
                    "bytes_read": bytes_read,
                    "sha256": chunk_hashes,
                    "attribution": "Contains modified Copernicus Climate Change Service Information",
                    "license": "https://cds.climate.copernicus.eu/licences/licence-to-use-copernicus-products",
                }
            except (OSError, KeyError, ValueError) as error:
                raise SystemExit(f"Cannot read the verified public ARCO snapshot: {error}") from error

        for name, (values, units) in field_data.items():
            if values.shape != shape or not np.isfinite(values).all():
                raise SystemExit(f"ARCO {name} has missing or misaligned values on the G4 weather grid")
            if name == "geopotential_at_surface":
                if units not in {"m**2 s**-2", "m2 s-2", "m^2 s^-2"}:
                    raise SystemExit(f"ARCO {name} unit must be m²/s², found {units!r}")
            elif units not in {"1", "(0 - 1)", "fraction", "dimensionless"} or np.any((values < 0) | (values > 1)):
                raise SystemExit(f"ARCO {name} must be a dimensionless proportion in [0,1]")
        if np.any(field_data["high_vegetation_cover"][0] + field_data["low_vegetation_cover"][0] > 1.000001):
            raise SystemExit("ARCO high_vegetation_cover and low_vegetation_cover sum to more than 1")

        with (stage / "phys.sfc").open("wb") as stream:
            for name, (_, parameter_id) in era5_fields.items():
                handle = eccodes.codes_grib_new_from_samples("regular_ll_sfc_grib1")
                try:
                    for key, value in {
                        "centre": 98, "subCentre": 0, "table2Version": 128, "paramId": parameter_id,
                        "typeOfLevel": "surface", "Ni": lon.size, "Nj": lat.size,
                        "latitudeOfFirstGridPointInDegrees": lat[-1],
                        "latitudeOfLastGridPointInDegrees": lat[0],
                        "longitudeOfFirstGridPointInDegrees": lon[0],
                        "longitudeOfLastGridPointInDegrees": lon[-1],
                        "iDirectionIncrementInDegrees": 0.25, "jDirectionIncrementInDegrees": 0.25,
                        "iScansNegatively": 0, "jScansPositively": 0, "jPointsAreConsecutive": 0,
                        "dataDate": 20200301, "dataTime": 0, "bitsPerValue": 24,
                    }.items():
                        eccodes.codes_set(handle, key, value)
                    eccodes.codes_set_values(handle, field_data[name][0][::-1].ravel())
                    eccodes.codes_write(handle, stream)
                finally:
                    eccodes.codes_release(handle)

    output_fields = {}
    if "c4" in selected:
        with c4_path.open("rb") as source:
            digest = hashlib.file_digest(source, "sha256").hexdigest()
        with xr.open_dataset(c4_path) as c4:
            c4_candidates = [
                name for name, variable in c4.data_vars.items()
                if variable.ndim == 3
                and name.casefold() in {"c4_total", "total_c4", "c4_area", "c4_fraction", "c4_frac"}
            ]
            if len(c4_candidates) != 1:
                raise SystemExit(
                    f"2019 C4 requires one identifiable total fraction field: {list(c4.data_vars)}"
                )
            name = c4_candidates[0]
            fraction = c4[name]
            dimension_names = {}
            for role, allowed in {
                "time": {"time", "year", "years"},
                "lat": {"lat", "latitude"},
                "lon": {"lon", "longitude"},
            }.items():
                matches = [dim for dim in fraction.dims if dim.casefold() in allowed and dim in fraction.coords]
                if len(matches) != 1:
                    raise SystemExit(f"2019 C4 {name} cannot identify {role} in {fraction.dims}")
                dimension_names[role] = matches[0]
            time_dim = dimension_names["time"]
            lat_dim = dimension_names["lat"]
            lon_dim = dimension_names["lon"]
            time = fraction[time_dim]
            years = time.dt.year.values if time.dtype.kind in {"M", "O"} else time.values
            year_idx = np.flatnonzero(years == 2019)
            if year_idx.size != 1:
                raise SystemExit(f"2019 C4 source must contain exactly one record for 2019: {years}")
            fraction = fraction.isel({time_dim: int(year_idx[0])}).transpose(lat_dim, lon_dim)
            fraction = fraction.assign_coords({lon_dim: (fraction[lon_dim] + 180) % 360 - 180})
            fraction = fraction.sortby(lat_dim).sortby(lon_dim)
            variable_units = fraction.attrs.get("units", "")
            units = (
                variable_units.strip().casefold()
                if isinstance(variable_units, str) else None
            )
            percent_units = {"%", "percent", "percentage"}
            fraction_units = {"1", "fraction", "dimensionless", "m2 m-2", "m2/m2"}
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
            for coords, target in ((source_lat, lat_edges), (source_lon, lon_edges)):
                if coords.size < 2 or not np.isfinite(coords).all():
                    raise SystemExit("2019 C4 source coordinates are missing or invalid")
                delta = np.diff(coords)
                if not np.all(delta > 0) or not np.allclose(delta, delta[0], rtol=1e-5, atol=1e-8):
                    raise SystemExit("2019 C4 grid is not regular or contains duplicated centers")
                edges = np.r_[coords - delta[0] / 2, coords[-1] + delta[0] / 2]
                index = np.flatnonzero((edges[:-1] < target[-1]) & (edges[1:] > target[0]))
                if index.size == 0:
                    raise SystemExit("2019 C4 source does not overlap the G4 grid")
                edge_sets.append(edges[index[0]:index[-1] + 2])
                index_sets.append(index)
            values = fraction.isel({lat_dim: index_sets[0], lon_dim: index_sets[1]}).values.astype("float64")
            if units in percent_units:
                values /= 100
            valid = ~np.isnan(values)
            if np.any(valid & ((values < 0) | (values > 1))):
                raise SystemExit(f"2019 C4 {name} contains values outside [0,1]")

        rectangular = Transformer.from_crs(4326, 6933, always_xy=True)
        source_lat_edges, source_lon_edges = edge_sets
        target_x, _ = rectangular.transform(lon_edges, np.full_like(lon_edges, 49))
        _, target_y = rectangular.transform(np.full_like(lat_edges, 12), lat_edges)
        source_x, _ = rectangular.transform(source_lon_edges, np.full_like(source_lon_edges, 49))
        _, source_y = rectangular.transform(np.full_like(source_lat_edges, 12), source_lat_edges)
        wx = np.maximum(0, np.minimum(target_x[1:, None], source_x[None, 1:])
                        - np.maximum(target_x[:-1, None], source_x[None, :-1]))
        wy = np.maximum(0, np.minimum(target_y[1:, None], source_y[None, 1:])
                        - np.maximum(target_y[:-1, None], source_y[None, :-1]))
        valid_area = wy @ valid.astype("float64") @ wx.T
        total_area = np.diff(target_y)[:, None] * np.diff(target_x)[None, :]
        summed = wy @ np.where(valid, values, 0) @ wx.T
        averaged = np.divide(summed, valid_area, out=np.full(shape, np.nan), where=valid_area > 0)
        output_fields["c4_frac"] = (2019, averaged, valid_area / total_area)
        source_details["c4_frac"] = {
            "source": "synthetic fixture" if args.fixture else c4_url,
            "path": c4_path.name, "sha256": digest, "version": "2.2",
            "license": "CC BY 4.0",
            "year": 2019, "variable": name, "units": units,
            "method": "area-weighted fraction over valid source support",
        }
        if units_source is not None:
            source_details["c4_frac"]["units_source"] = units_source

    if irrigation_sources:
        irrigation_path = irrigation_sources[0]
        member = None
        if irrigation_path == irrigation_zip:
            with irrigation_path.open("rb") as source:
                digest = hashlib.file_digest(source, "sha256").hexdigest()
            with ZipFile(irrigation_path) as archive:
                members = [
                    name for name in archive.namelist()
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
                and raster.crs.to_epsg() == 3035
                and (affine.a, affine.b, affine.d, affine.e) == (1000, 0, 0, -1000)
            )
            if raster.driver != "GTiff" or raster.count != 1 or not expected_grid:
                raise SystemExit(
                    "ECIRAv2 2020 requires an EPSG:3035 1 km north-up "
                    "single-band GeoTIFF"
                )
            if raster.units[0] not in {None, "", "ha", "hectares"}:
                raise SystemExit(f"ECIRAv2 2020 has unexpected raster units: {raster.units[0]}")
            if raster.scales != (1.0,) or raster.offsets != (0.0,):
                raise SystemExit("ECIRAv2 2020 metadata unexpectedly applies a scale or an offset")

            left, bottom = np.meshgrid(lon_edges[:-1], lat_edges[:-1])
            right, top = np.meshgrid(lon_edges[1:], lat_edges[1:])
            polygons = shapely.segmentize(shapely.box(left, bottom, right, top), 0.005)
            transformer = Transformer.from_crs(4326, 3035, always_xy=True)
            polygons = shapely.transform(polygons, transformer.transform, interleaved=False)
            bounds = shapely.bounds(polygons)
            cols_begin = np.maximum(0, np.floor((bounds[:, :, 0] - affine.c) / 1000).astype(int))
            cols_end = np.minimum(raster.width, np.ceil((bounds[:, :, 2] - affine.c) / 1000).astype(int))
            rows_begin = np.maximum(0, np.floor((affine.f - bounds[:, :, 3]) / 1000).astype(int))
            rows_end = np.minimum(raster.height, np.ceil((affine.f - bounds[:, :, 1]) / 1000).astype(int))
            col0, col1 = cols_begin.min(), cols_end.max()
            row0, row1 = rows_begin.min(), rows_end.max()
            if col1 <= col0 or row1 <= row0:
                raise SystemExit("ECIRAv2 2020 raster does not cover the G4 grid")
            hectares = raster.read(1, window=Window(col0, row0, col1 - col0, row1 - row0), masked=True)
            values = hectares.astype("float64").filled(np.nan)
            valid = np.isfinite(values)
            if np.any(valid & ((values < 0) | (values > 100))):
                raise SystemExit("ECIRAv2 2020 has valid hectares outside [0,100] per square kilometre")

            overlap_area = np.zeros(shape)
            irrigation_area = np.zeros(shape)
            for y, x in np.ndindex(shape):
                begin_x, end_x = cols_begin[y, x], cols_end[y, x]
                begin_y, end_y = rows_begin[y, x], rows_end[y, x]
                if end_x <= begin_x or end_y <= begin_y:
                    continue
                rows, cols = np.meshgrid(
                    np.arange(begin_y, end_y), np.arange(begin_x, end_x), indexing="ij"
                )
                known = valid[rows - row0, cols - col0]
                rows, cols = rows[known], cols[known]
                pixel_x = affine.c + 1000 * cols
                pixel_y = affine.f - 1000 * rows
                pixels = shapely.box(pixel_x, pixel_y - 1000, pixel_x + 1000, pixel_y)
                overlap = shapely.area(shapely.intersection(polygons[y, x], pixels))
                overlap_area[y, x] = overlap.sum()
                irrigation_area[y, x] = np.dot(overlap, values[rows - row0, cols - col0]) / 100

            total_area = shapely.area(polygons)
            irrigated_fraction = irrigation_area / total_area
            irrigated_fraction[overlap_area == 0] = np.nan
        output_fields["irrigated_area"] = (2020, irrigated_fraction, overlap_area / total_area)
        source_details["irrigated_area"] = {
            "source": "synthetic fixture" if args.fixture else irrigation_url,
            "path": irrigation_path.name, "sha256": digest, "version": "2",
            "license": "CC BY",
            "year": 2020, "units": "ha per 1 km² source cell",
            "method": "allocated irrigated area divided by the entire weather cell area",
        }
        if member is not None:
            source_details["irrigated_area"]["member"] = member
        else:
            source_details["irrigated_area"]["archive_verification"] = (
                "not verified against the published Total_IR.zip MD5"
            )

        # GISCO 2020 confirms that this entire G4 weather cell is in Switzerland.
        # © EuroGeographics for the administrative boundaries.
        west, south, east, north = 8.125, 46.875, 8.375, 47.125
        if (
            not args.fixture
            and lon_edges[0] <= west <= east <= lon_edges[-1]
            and lat_edges[0] <= south <= north <= lat_edges[-1]
        ):
            window_values = values[valid]
            print(json.dumps({
                "inputs": {"irrigated_area": source_details["irrigated_area"]},
                "raster_window_valid_pixels": int(window_values.size),
                "raster_window_range_ha": (
                    [float(window_values.min()), float(window_values.max())] if window_values.size else None
                ),
                "unsupported_weather_cell": {
                    "country": "Switzerland", "bounds_wsen_epsg4326": [west, south, east, north],
                    "boundary_source": "https://gisco-services.ec.europa.eu/distribution/v2/countries/"
                                       "distribution/CH-region-01m-3035-2020.geojson",
                },
            }, ensure_ascii=False), flush=True)
            raise SystemExit(
                "ECIRAv2 2020 lacks documented irrigation coverage for the G4 grid. "
                "The published study area is the EU27 and the United Kingdom (https://doi.org/10.1038/s41597-025-05628-y). "
                f"The full weather cell at {west}–{east}°E, {south}–{north}°N lies in Switzerland. "
                "Liechtenstein also intersects G4 outside the documented study area. "
                "Raster values there have unknown irrigation support."
            )

    for name, (year, values, coverage) in output_fields.items():
        if np.any((coverage < -1e-10) | (coverage > 1 + 1e-10)):
            raise SystemExit(f"{year} {name} source cells overlap or valid area exceeds the target cell area")
        coverage = np.clip(coverage, 0, 1)
        y, x = np.where(coverage == 0)
        coverage_details[name] = {
            "minimum": float(coverage.min()),
            "mean": float(coverage.mean()),
            "partial_cells": int(np.sum((coverage > 0) & (coverage < 1 - 1e-10))),
            "unsupported_cells": [[float(lat[row]), float(lon[col])] for row, col in zip(y, x)],
        }
        print(f"{year} {name} coverage {json.dumps(coverage_details[name], sort_keys=True)}", flush=True)
        if y.size:
            raise SystemExit(f"{year} {name} missing all valid source coverage in {y.size} weather cells")
        if not np.isfinite(values).all() or np.any((values < -1e-10) | (values > 1 + 1e-10)):
            raise SystemExit(f"{year} {name} is not a finite proportion in [0,1]")
        nc = xr.Dataset(
            {
                name: (("time", "lat", "lon"), np.clip(values, 0, 1)[None].astype("float32"), {"units": "1"}),
                "valid_fraction": (
                    ("time", "lat", "lon"), coverage[None].astype("float32"),
                    {"units": "1", "long_name": "Fraction of target cell with valid source support"},
                ),
            },
            coords={
                "time": ("time", [0], {"units": f"hours since {year}-01-01 00:00:00 UTC", "calendar": "standard"}),
                "lat": ("lat", lat, {"units": "degrees_north"}),
                "lon": ("lon", lon, {"units": "degrees_east"}),
            },
            attrs={"title": name, "source_year": year, "source": source_details[name]["source"]},
        )
        nc.to_netcdf(stage / f"{name}.nc")

    print(json.dumps({"synthetic": args.fixture, "inputs": source_details}, ensure_ascii=False), flush=True)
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
                existing_state = gpd.read_file(existing, layer="bayern")
                incoming_state = gpd.read_file(product, layer="bayern")
                same = (
                    existing_state.crs == incoming_state.crs
                    and list(existing_state.columns) == list(incoming_state.columns)
                    and existing_state.drop(columns="geometry").equals(incoming_state.drop(columns="geometry"))
                    and existing_state.geometry.geom_equals_exact(incoming_state.geometry, tolerance=0).all()
                )
            else:
                with product.open("rb") as left, existing.open("rb") as right:
                    same = hashlib.file_digest(left, "sha256").digest() == hashlib.file_digest(right, "sha256").digest()
            if not same:
                raise SystemExit(f"Refusing to replace a different existing static product: {existing}")
        for product in staged_files:
            existing = out / product.name
            if not existing.exists():
                os.link(product, existing)
            with existing.open("rb") as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
            print(f"{digest}  {existing}")

        if args.only is None:
            products = {}
            for product in staged_files:
                with (out / product.name).open("rb") as stream:
                    products[product.name] = {"sha256": hashlib.file_digest(stream, "sha256").hexdigest()}
            manifest = {
                "synthetic": args.fixture,
                "grid": {"epsg": 4326, "longitude": lon.tolist(), "latitude": lat.tolist()},
                "inputs": source_details,
                "valid_source_coverage": coverage_details,
                "outputs": products,
            }
            revision = subprocess.run(
                ["git", "rev-parse", "HEAD"], capture_output=True, encoding="utf-8", check=False
            )
            if revision.returncode == 0:
                manifest["code_sha"] = revision.stdout.strip()
            if not current_manifest.exists():
                pending = stage / "manifest.json"
                pending.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
                os.link(pending, current_manifest)
            else:
                published = json.loads(current_manifest.read_text(encoding="utf-8"))
                for key in ("synthetic", "grid", "inputs", "valid_source_coverage", "outputs"):
                    if published.get(key) != manifest[key]:
                        raise SystemExit(f"Existing static manifest disagrees on {key}")
