"""Fit the shared EXP2 SPIn ratio."""  # pylint: disable=invalid-name
# pylint: enable=invalid-name
# The CLI and independent acceptance fixture share fixed input schemas.
# pylint: disable=duplicate-code

import argparse
import csv
import hashlib
import io
import json
import logging
import math
from pathlib import Path
import tempfile

import geopandas
from netCDF4 import Dataset
import numpy as np
from pyproj import Transformer
import scipy
from scipy.interpolate import RBFInterpolator
from shapely.geometry import box

YEARS = (2020, 2021)
EXPERIMENT = "EXP2"
MIN_DAYS = 30
SEASON_DAYS = 113
SMOOTHING = 10
KERNEL = "linear"
DEGREE = 0
DISTANCE_CRS = 3035
WEST, SOUTH, EAST, NORTH = 8.5, 47.0, 14.5, 51.0
HOLDOUTS = {"DEBAMB", "DEMIND"}
CANDIDATES = (
    "DEALTO",
    "DEBIED",
    "DEFEUC",
    "DEGARM",
    "DEHOF",
    "DEMARK",
    "DEMUST",
    "DEOBER",
    "DEUFS",
    "DEVIEC",
)
station_ids = set(CANDIDATES) | HOLDOUTS

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--runs", required=True, type=Path)
parser.add_argument("--static", required=True, type=Path)
args = parser.parse_args()
runs = args.runs.resolve()
out = runs / "calibration"
state_path = args.static.resolve() / "bayern.gpkg"
if out.exists():
    parser.exit(1, f"Calibration output already exists: {out}\n")
if not state_path.is_file():
    parser.exit(1, f"Missing state boundary: {state_path}\n")
logging.basicConfig(level=logging.INFO, format="%(message)s")
logger = logging.getLogger(__name__)

hashes = {
    "static/bayern.gpkg": hashlib.sha256(state_path.read_bytes()).hexdigest()
}
state_frame = geopandas.read_file(state_path, layer="bayern")
has_state_crs = (
    state_frame.crs is not None and state_frame.crs.to_epsg() == DISTANCE_CRS
)
has_state_geometry = (
    not state_frame.empty
    and not state_frame.geometry.is_empty.any()
    and state_frame.geometry.is_valid.all()
    and state_frame.geom_type.isin(("Polygon", "MultiPolygon")).all()
)
if not (has_state_crs and has_state_geometry):
    parser.exit(1, f"Invalid Bavarian state geometry or CRS: {state_path}\n")
domain = (
    geopandas.GeoSeries([box(WEST, SOUTH, EAST, NORTH)], crs=4326)
    .to_crs(DISTANCE_CRS)
    .iloc[0]
)
if (state_frame.geometry.intersection(domain).area <= 0).all():
    parser.exit(
        1, f"No Bavarian state area in the model domain: {state_path}\n"
    )

# For each candidate, retain only years with at least 30 paired days.
# Holdout concentrations and the EXP1 selection.csv are never consulted.
annual: dict[str, dict[int, tuple[int, float, float]]] = {
    station: {} for station in CANDIDATES
}
coordinates: dict[int, dict[str, tuple[float, float]]] = {}
for year in YEARS:
    spin_path = runs / str(year) / EXPERIMENT / "station_spin.csv"
    loc_path = runs / str(year) / "obs/station_metadata.csv"
    inputs = (
        (
            spin_path,
            {
                "year",
                "experiment",
                "id",
                "group",
                "n_days",
                "spin_obs",
                "spin_mdl",
            },
        ),
        (loc_path, {"id", "lat", "lon", "concentration_unit"}),
    )
    for path, columns in inputs:
        if not path.is_file():
            parser.exit(1, f"{year}: missing input {path}\n")
        payload = path.read_bytes()
        hashes[str(path.relative_to(runs))] = hashlib.sha256(
            payload
        ).hexdigest()
        table = csv.DictReader(io.StringIO(payload.decode("utf-8")))
        if table.fieldnames is None or not columns.issubset(table.fieldnames):
            parser.exit(1, f"{year}: missing columns in {path}\n")
        seen: set[str] = set()
        coordinates.setdefault(year, {})
        for row in table:
            station = row["id"]
            if None in row or any(value is None for value in row.values()):
                parser.exit(
                    1, f"{year} {path.name} {station}: malformed row\n"
                )
            label = f"{year} {station} ({path.name})"
            if station not in station_ids:
                parser.exit(1, f"{label}: unexpected station\n")
            if station in seen:
                parser.exit(1, f"{label}: duplicate station\n")
            seen.add(station)
            if path == spin_path:
                group = "holdout" if station in HOLDOUTS else "candidate"
                if (
                    row["year"] != str(year)
                    or row["experiment"] != EXPERIMENT
                    or row["group"] != group
                ):
                    parser.exit(
                        1, f"{label}: wrong year, experiment or group\n"
                    )
                if station in HOLDOUTS:
                    continue
                try:
                    n_days = int(row["n_days"])
                except (ValueError, TypeError):
                    parser.exit(1, f"{label}: invalid paired day count\n")
                if not 0 <= n_days <= SEASON_DAYS:
                    parser.exit(
                        1, f"{label}: invalid paired day count {n_days}\n"
                    )
                if n_days == 0:
                    if row["spin_obs"] or row["spin_mdl"]:
                        parser.exit(
                            1, f"{label}: SPIn with zero paired days\n"
                        )
                    continue
                try:
                    spin_obs = float(row["spin_obs"])
                    spin_mdl = float(row["spin_mdl"])
                except (ValueError, TypeError):
                    parser.exit(1, f"{label}: invalid paired SPIn\n")
                if not all(
                    math.isfinite(value) and value >= 0
                    for value in (spin_obs, spin_mdl)
                ):
                    parser.exit(1, f"{label}: non-finite or negative SPIn\n")
                if n_days >= MIN_DAYS:
                    annual[station][year] = (n_days, spin_obs, spin_mdl)
            elif station in CANDIDATES:
                try:
                    station_lat = float(row["lat"])
                    station_lon = float(row["lon"])
                except (ValueError, TypeError):
                    parser.exit(1, f"{label}: invalid coordinates\n")
                if (
                    not WEST <= station_lon < EAST
                    or not SOUTH <= station_lat < NORTH
                    or row["concentration_unit"] != "number/m3"
                ):
                    parser.exit(1, f"{label}: invalid coordinates or units\n")
                coordinates[year][station] = (station_lat, station_lon)
        missing = station_ids - seen
        if missing:
            parser.exit(
                1, f"{year} {path.name}: missing stations {sorted(missing)}\n"
            )

transformer = Transformer.from_crs(4326, DISTANCE_CRS, always_xy=True)
station_ratios = []
points = []
ratios = []
for station, records in annual.items():
    if not records:
        continue
    years = list(records)
    station_lat, station_lon = coordinates[years[0]][station]
    if any(
        coordinates[year][station] != (station_lat, station_lon)
        for year in years
    ):
        parser.exit(
            1, f"{station} {years}: inconsistent station coordinates\n"
        )
    n_days = sum(record[0] for record in records.values())
    try:
        spin_obs = math.fsum(record[1] for record in records.values())
        spin_mdl = math.fsum(record[2] for record in records.values())
    except OverflowError:
        parser.exit(1, f"{station} {years}: SPIn total overflow\n")
    if spin_obs == 0:
        parser.exit(1, f"{station} {years}: zero observation denominator\n")
    ratio = spin_mdl / spin_obs
    if not math.isfinite(ratio):
        parser.exit(1, f"{station} {years}: non-finite bias ratio\n")
    x, y = transformer.transform(station_lon, station_lat)
    x_km, y_km = x / 1000, y / 1000
    points.append((x_km, y_km))
    ratios.append(ratio)
    station_ratios.append(
        (
            station,
            ",".join(str(year) for year in years),
            n_days,
            spin_obs,
            spin_mdl,
            ratio,
            station_lat,
            station_lon,
            x_km,
            y_km,
        )
    )
if not ratios:
    parser.exit(1, "EXP2 2020/2021: no eligible candidate station years\n")

# Equation (9), Sofiev et al. (2024), DOI 10.1038/s41597-024-03686-2.
# Fit the full rectangular domain, including cells outside Bavaria.
xy = np.asarray(points, dtype=np.float64)
values = np.asarray(ratios, dtype=np.float64)
lon = 8.525 + 0.05 * np.arange(120, dtype=np.float64)
lat = 47.025 + 0.05 * np.arange(80, dtype=np.float64)
grid_lon, grid_lat = np.meshgrid(lon, lat)
grid_xy = (
    np.column_stack(transformer.transform(grid_lon.ravel(), grid_lat.ravel()))
    / 1000
)
try:
    interpolator = RBFInterpolator(
        xy, values, kernel=KERNEL, smoothing=SMOOTHING, degree=DEGREE
    )
    field = interpolator(grid_xy).reshape(grid_lon.shape)
except (ValueError, np.linalg.LinAlgError) as exc:
    parser.exit(1, f"EXP2 2020/2021: RBF station network failed: {exc}\n")
if not np.isfinite(field).all():
    parser.exit(1, "EXP2 2020/2021: RBF produced non-finite ratios\n")
nonpositive = int(np.count_nonzero(field <= 0))
if nonpositive:
    logger.warning(
        "%d nonpositive RBF grid values (min %.9g) retained for "
        "physical validity checks of the annual correction",
        nonpositive,
        np.min(field),
    )

# Publish both files together only after validating the complete fit.
stage = Path(tempfile.mkdtemp(prefix=".calibration-", dir=runs))
with (stage / "station_ratios.csv").open(
    "w", encoding="utf-8", newline=""
) as handle:
    writer = csv.writer(handle)
    writer.writerow(
        (
            "id",
            "years",
            "n_days",
            "spin_obs",
            "spin_mdl",
            "ratio",
            "lat",
            "lon",
            "x_km",
            "y_km",
        )
    )
    writer.writerows(station_ratios)

with Dataset(stage / "bias_ratio.nc", "w", format="NETCDF4") as nc:
    nc.source_experiment = EXPERIMENT
    nc.source_years = ",".join(str(year) for year in YEARS)
    nc.species = "POLLEN_BIRCH"
    nc.source_sha256_json = json.dumps(hashes, sort_keys=True)
    nc.kernel = KERNEL
    nc.smoothing = SMOOTHING
    nc.degree = DEGREE
    nc.distance_crs = f"EPSG:{DISTANCE_CRS}"
    nc.distance_units = "km"
    nc.grid_crs = "EPSG:4326"
    nc.scipy_version = scipy.__version__
    nc.minimum_paired_days_per_year = MIN_DAYS
    nc.station_count = len(ratios)
    nc.station_coordinate_rank = int(np.linalg.matrix_rank(xy - xy[0]))
    nc.nonpositive_grid_count = nonpositive
    nc.calibration_method = "sum paired model SPIn / sum paired observed SPIn"
    nc.createDimension("lat", len(lat))
    nc.createDimension("lon", len(lon))
    for name, axis, unit in (
        ("lon", lon, "degrees_east"),
        ("lat", lat, "degrees_north"),
    ):
        coordinate = nc.createVariable(name, "f8", (name,))
        coordinate.units = unit
        coordinate[:] = axis
    output = nc.createVariable("bias_ratio", "f8", ("lat", "lon"))
    output.long_name = "Multiannual EXP2 paired model/observation SPIn ratio"
    output.units = "1"
    output[:] = field

if out.exists():
    parser.exit(
        1, f"Calibration output already exists: {out}; staged at {stage}\n"
    )
stage.rename(out)
logger.info(
    "%s: %d candidate stations; raw bias ratios %.9g to %.9g",
    out,
    len(ratios),
    np.min(field),
    np.max(field),
)
