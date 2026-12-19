"""Calculate paired ePIN and complete Bavarian birch SPIn."""  # pylint: disable=invalid-name
# pylint: enable=invalid-name

import argparse
from collections import defaultdict
import csv
from datetime import date
from datetime import datetime
from datetime import time
from datetime import timedelta
from datetime import timezone
import filecmp
from itertools import pairwise
import math
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from zoneinfo import ZoneInfo

import geopandas
from netCDF4 import Dataset
from netCDF4 import num2date
import numpy as np
from pyproj import Transformer
import shapely

GRID_WIDTH = 120
GRID_HEIGHT = 80
STEP = 0.05
AREA_CRS = 3035
HOURS = 2928
DAYS = 113
SECONDS = 3600
VARIABLE = "cnc_POLLEN_BIRCH_m22"
UNIT = "number/m3"
INTEGRAL_UNIT = "number day/m3"
PRODUCTS = (
    "near_surface.nc",
    "daily_pairs.csv",
    "station_spin.csv",
    "spin.nc",
)
LAYERS = [25, 100, 350, 1050, 2550, 5050]
DEPTHS = [50, 100, 400, 1000, 2000, 3000]
holdouts = {"DEBAMB", "DEMIND"}
candidates = {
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
}
station_ids = sorted(holdouts | candidates)

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--case", required=True, type=Path)
parser.add_argument("--obs", required=True, type=Path)
args = parser.parse_args()
case = args.case
experiment = case.name
if case.parent.name not in {"2020", "2021"} or experiment not in {
    "EXP1",
    "EXP2",
    "EXP3",
}:
    message = f"Expected case path ending in YEAR/EXPERIMENT: {case}"
    raise SystemExit(message)
year = int(case.parent.name)
utc = timezone.utc
berlin = ZoneInfo("Europe/Berlin")
hour = timedelta(hours=1)
day = timedelta(days=1)
model_start = datetime(year, 3, 1, tzinfo=utc)
model_end = datetime(year, 7, 1, tzinfo=utc)
dates = [date(year, 3, 10) + index * day for index in range(DAYS)]
local_boundaries = [
    datetime.combine(local_day, time(), berlin).astimezone(utc)
    for local_day in [*dates, date(year, 7, 1)]
]
time_units = f"seconds since {model_start:%Y-%m-%d %H:%M:%S} UTC"
lon = 8.525 + STEP * np.arange(GRID_WIDTH)
lat = 47.025 + STEP * np.arange(GRID_HEIGHT)
axes = {"lon": (lon, "degrees_east"), "lat": (lat, "degrees_north")}

# Retain each native right-end hourly interval exactly once. The zero
# initialization frame does not represent an hour.
files = sorted((*case.glob("hourly/*.nc4"), *case.glob("hourly/*.nc")))
if not files:
    message = f"{case}: no hourly NetCDF outputs"
    raise SystemExit(message)
hourly = np.empty((HOURS, GRID_HEIGHT, GRID_WIDTH), dtype=np.float32)
elapsed = np.zeros(HOURS, dtype=bool)
initialization_seen = False
for path in files:
    with Dataset(path) as dataset:
        concentration = dataset.variables.get(VARIABLE)
        if concentration is None or (
            getattr(concentration, "substance_name", None) != "POLLEN_BIRCH"
        ):
            message = f"{path}: missing 22 μm birch concentration"
            raise SystemExit(message)
        if getattr(concentration, "units", None) != UNIT or (
            concentration.dimensions != ("time", "height", "lat", "lon")
        ):
            message = f"{path}: wrong birch concentration dimensions or units"
            raise SystemExit(message)

        for axis, expected in (("height", LAYERS), ("dz", DEPTHS)):
            coordinate = dataset.variables.get(axis)
            if axis == "dz" and coordinate is None:
                continue
            if (
                coordinate is None
                or getattr(coordinate, "units", None) != "m"
                or not np.array_equal(
                    coordinate[:].astype(float).filled(np.nan),
                    expected,
                )
            ):
                message = f"{path}: invalid {axis}; first layer must be 0-50 m"
                raise SystemExit(message)

        reverse = {}
        for axis, (centres, units) in axes.items():
            coordinate = dataset.variables.get(axis)
            if (
                coordinate is None
                or getattr(coordinate, "units", None) != units
            ):
                message = f"{path}: expected {axis} in {units}"
                raise SystemExit(message)
            values = coordinate[:].astype(float).filled(np.nan)
            if values.shape != centres.shape:
                message = f"{path}: invalid {axis} size"
                raise SystemExit(message)
            reverse[axis] = values[-1] < values[0]
            ordered = values[::-1] if reverse[axis] else values
            if not np.allclose(ordered, centres, rtol=0, atol=5e-6):
                message = f"{path}: invalid {axis} grid centres"
                raise SystemExit(message)

        clock = dataset.variables["time"]
        calendar = getattr(clock, "calendar", "standard")
        labels = np.asarray(
            num2date(
                clock[:],
                clock.units,
                calendar,
                only_use_cftime_datetimes=False,
                only_use_python_datetimes=True,
            )
        ).tolist()
        bounds_name = getattr(clock, "bounds", None)
        if bounds_name is None:
            if getattr(dataset, "title", "").lower() != "silam_output":
                message = f"{path}: missing SILAM title and time bounds"
                raise SystemExit(message)
            intervals = [(label - hour, label) for label in labels]
        else:
            bounds = dataset.variables[bounds_name]
            if bounds.shape != (len(labels), 2):
                message = f"{path}: invalid time bounds shape"
                raise SystemExit(message)
            intervals = np.asarray(
                num2date(
                    bounds[:],
                    getattr(bounds, "units", clock.units),
                    getattr(bounds, "calendar", calendar),
                    only_use_cftime_datetimes=False,
                    only_use_python_datetimes=True,
                )
            ).tolist()
        surface = concentration[:, 0].astype(float).filled(np.nan)
        if reverse["lat"]:
            surface = surface[:, ::-1, :]
        if reverse["lon"]:
            surface = surface[:, :, ::-1]
        for position, (raw_label, (raw_left, raw_right)) in enumerate(
            zip(labels, intervals, strict=True)
        ):
            label = raw_label.replace(tzinfo=utc)
            left = raw_left.replace(tzinfo=utc)
            right = raw_right.replace(tzinfo=utc)
            if label == right == model_start:
                if initialization_seen:
                    message = f"{path}: duplicate initialization at {label}"
                    raise SystemExit(message)
                initial = concentration[position].astype(float).filled(np.nan)
                if not np.all(initial == 0):
                    message = (
                        f"{path}: nonzero or invalid initial concentration"
                    )
                    raise SystemExit(message)
                initialization_seen = True
                continue
            offset, remainder = divmod(left - model_start, hour)
            if (
                remainder
                or right - left != hour
                or label != right
                or not 0 <= offset < HOURS
            ):
                message = f"{path}: invalid hourly interval {left} to {right}"
                raise SystemExit(message)
            if elapsed[offset]:
                message = f"{path}: duplicate hour ending {right}"
                raise SystemExit(message)
            field = surface[position]
            if not np.isfinite(field).all() or (field < 0).any():
                message = f"{path}: invalid concentration ending {right}"
                raise SystemExit(message)
            hourly[offset] = field
            elapsed[offset] = True

if not initialization_seen:
    message = f"{case}: missing initialization at {model_start}"
    raise SystemExit(message)
if not elapsed.all():
    missing = model_start + (int(np.flatnonzero(~elapsed)[0]) + 1) * hour
    message = f"{case}: missing hour ending {missing}"
    raise SystemExit(message)

# Complete map: one mean per natural local day, including the 23-hour
# daylight-saving transition day, independent of ePIN availability.
daily_mean = np.empty((DAYS, GRID_HEIGHT, GRID_WIDTH), dtype=np.float64)
for index, (start, end) in enumerate(pairwise(local_boundaries)):
    begin = (start - model_start) // hour
    stop = (end - model_start) // hour
    daily_mean[index] = hourly[begin:stop].mean(axis=0, dtype=np.float64)
grid_spin = daily_mean.sum(axis=0, dtype=np.float64)

metadata_path = args.obs.parent / "station_metadata.csv"
stations = {}
with metadata_path.open(encoding="utf-8", newline="") as stream:
    reader = csv.DictReader(stream)
    needed = {"id", "lat", "lon", "silam_ix", "silam_iy", "concentration_unit"}
    if not needed <= set(reader.fieldnames or []):
        message = f"{metadata_path}: missing station metadata columns"
        raise SystemExit(message)
    for record in reader:
        station = record["id"]
        if station in stations or station not in station_ids:
            message = (
                f"{metadata_path}: unexpected or duplicate station {station}"
            )
            raise SystemExit(message)
        latitude, longitude = float(record["lat"]), float(record["lon"])
        if not np.isfinite([latitude, longitude]).all():
            message = f"{metadata_path}: invalid {station} coordinates"
            raise SystemExit(message)
        # The native SILAM continuous index is single precision, starts
        # at one at the first centre, and is floored (not rounded).
        ix = math.floor(
            np.float32(1)
            + (np.float32(longitude) - np.float32(lon[0])) / np.float32(STEP)
        )
        iy = math.floor(
            np.float32(1)
            + (np.float32(latitude) - np.float32(lat[0])) / np.float32(STEP)
        )
        if not 1 <= ix < GRID_WIDTH or not 1 <= iy < GRID_HEIGHT:
            message = f"{metadata_path}: {station} outside station grid"
            raise SystemExit(message)
        if (
            ix != int(record["silam_ix"])
            or iy != int(record["silam_iy"])
            or record["concentration_unit"] != UNIT
        ):
            message = (
                f"{metadata_path}: incorrect {station} grid indices or units"
            )
            raise SystemExit(message)
        stations[station] = (latitude, longitude, ix, iy)
if set(stations) != set(station_ids):
    message = f"{metadata_path}: incomplete station metadata"
    raise SystemExit(message)

paired: dict[tuple[str, date], tuple[object, ...]] = {}
station_totals: dict[str, list[tuple[float, float]]] = defaultdict(list)
with args.obs.open(encoding="utf-8", newline="") as stream:
    reader = csv.DictReader(stream)
    needed = {
        "id",
        "year",
        "date",
        "start_utc",
        "end_utc",
        "obs",
        "group",
        "flag",
    }
    if not needed <= set(reader.fieldnames or []):
        message = f"{args.obs}: missing ePIN daily columns"
        raise SystemExit(message)
    for record in reader:
        station = record["id"]
        date_key = date.fromisoformat(record["date"])
        key = station, date_key
        group = "holdout" if station in holdouts else "candidate"
        if station not in stations or date_key not in dates or key in paired:
            message = f"{args.obs}: unexpected or duplicate station day {key}"
            raise SystemExit(message)
        if int(record["year"]) != year or record["group"] != group:
            message = f"{args.obs}: incorrect year/group for {key}"
            raise SystemExit(message)
        latitude, longitude, ix, iy = stations[station]
        observed = float(record["obs"]) if record["obs"].strip() else None
        if observed is not None and not math.isfinite(observed):
            message = f"{args.obs}: nonfinite observation for {key}"
            raise SystemExit(message)
        valid = observed is not None and observed >= 0
        if not valid:
            observed = None
        modeled = None
        start_text, end_text = record["start_utc"], record["end_utc"]
        if start_text and end_text:
            start = datetime.fromisoformat(start_text.replace("Z", "+00:00"))
            end = datetime.fromisoformat(end_text.replace("Z", "+00:00"))
            if (
                start.utcoffset() != timedelta(0)
                or end.utcoffset() != timedelta(0)
                or start.astimezone(berlin).date() != date_key
            ):
                message = f"{args.obs}: incorrect UTC interval for {key}"
                raise SystemExit(message)
            if not model_start <= start < end <= model_end:
                message = f"{args.obs}: interval outside coverage for {key}"
                raise SystemExit(message)

            # Weight each interval by its overlap with the actual ePIN
            # from/to. In particular, its DST record can last 24 hours
            # even when the corresponding natural day lasts 23 hours.
            if observed is not None:
                begin = (start - model_start) // hour
                end_seconds = (end - model_start).total_seconds()
                stop = math.ceil(end_seconds / SECONDS)
                indices = np.arange(begin, stop)
                weights = np.minimum(
                    (indices + 1) * SECONDS, end_seconds
                ) - np.maximum(
                    indices * SECONDS, (start - model_start).total_seconds()
                )
                duration = (end - start).total_seconds()
                if not math.isclose(float(weights.sum()), duration):
                    message = (
                        f"{args.obs}: incomplete hourly weights for {key}"
                    )
                    raise SystemExit(message)
                modeled = float(
                    np.dot(hourly[begin:stop, iy - 1, ix - 1], weights)
                    / duration
                )
                station_totals[station].append((observed, modeled))
        elif start_text or end_text or valid:
            message = f"{args.obs}: missing interval endpoint for {key}"
            raise SystemExit(message)
        paired[key] = (
            year,
            experiment,
            station,
            date_key,
            group,
            observed,
            modeled,
            valid,
            start_text,
            end_text,
            record["flag"],
            latitude,
            longitude,
            ix,
            iy,
            UNIT,
        )

expected_keys = {
    (station, local_day) for station in station_ids for local_day in dates
}
if paired.keys() != expected_keys:
    missing_keys = sorted(expected_keys - paired.keys())
    message = f"{args.obs}: missing station days: {missing_keys}"
    raise SystemExit(message)

# Derive exactly the same positive-area intersection mask as the source
# grid. It is separate from the unmasked rectangular transport result.
state_path = Path(os.environ["D"]) / "inputs/static/bayern.gpkg"
state_frame = geopandas.read_file(state_path)
if (
    state_frame.crs is None
    or state_frame.crs.to_epsg() != AREA_CRS
    or state_frame.empty
):
    message = f"{state_path}: expected Bavarian polygons in EPSG:{AREA_CRS}"
    raise SystemExit(message)
if (
    state_frame.geometry.is_empty.any()
    or not state_frame.geometry.is_valid.all()
    or not state_frame.geom_type.isin(("Polygon", "MultiPolygon")).all()
):
    message = f"{state_path}: invalid Bavarian geometry"
    raise SystemExit(message)
state = shapely.union_all(state_frame.geometry.to_numpy())
lon_edges = 8.5 + STEP * np.arange(GRID_WIDTH + 1)
lat_edges = 47.0 + STEP * np.arange(GRID_HEIGHT + 1)
west, south = np.meshgrid(lon_edges[:-1], lat_edges[:-1])
east, north = np.meshgrid(lon_edges[1:], lat_edges[1:])
projection = Transformer.from_crs(4326, AREA_CRS, always_xy=True)
grid = shapely.transform(
    shapely.segmentize(shapely.box(west, south, east, north), 0.0025),
    projection.transform,
    interleaved=False,
).ravel()
mask = (shapely.area(shapely.intersection(grid, state)) > 0).reshape(
    GRID_HEIGHT, GRID_WIDTH
)
if not mask.any():
    message = f"{state_path}: no Bavarian area within {case}"
    raise SystemExit(message)

# Build all products privately after verifying the input chain. Existing
# identical products can be reused and differing products are preserved.
with TemporaryDirectory(dir=case, prefix=".spin-") as temporary:
    staging = Path(temporary)
    with (staging / "daily_pairs.csv").open(
        "w", encoding="utf-8", newline=""
    ) as stream:
        writer = csv.writer(stream)
        writer.writerow(
            (
                "year",
                "experiment",
                "id",
                "date",
                "group",
                "obs",
                "mdl",
                "valid",
                "start_utc",
                "end_utc",
                "flag",
                "lat",
                "lon",
                "silam_ix",
                "silam_iy",
                "concentration_unit",
            )
        )
        writer.writerows(paired[key] for key in sorted(paired))
    with (staging / "station_spin.csv").open(
        "w", encoding="utf-8", newline=""
    ) as stream:
        writer = csv.writer(stream)
        writer.writerow(
            (
                "year",
                "experiment",
                "id",
                "group",
                "n_days",
                "spin_obs",
                "spin_mdl",
            )
        )
        for station in station_ids:
            pairs = station_totals[station]
            writer.writerow(
                (
                    year,
                    experiment,
                    station,
                    "holdout" if station in holdouts else "candidate",
                    len(pairs),
                    math.fsum(pair[0] for pair in pairs) if pairs else None,
                    math.fsum(pair[1] for pair in pairs) if pairs else None,
                )
            )
    for name in ("near_surface.nc", "spin.nc"):
        with Dataset(staging / name, "w", format="NETCDF4") as output:
            output.year = year
            output.experiment = experiment
            output.species = "POLLEN_BIRCH"
            output.evaluation_timezone = "Europe/Berlin"
            output.evaluation_start_utc = local_boundaries[0].isoformat()
            output.evaluation_end_utc = local_boundaries[-1].isoformat()
            output.n_days = DAYS
            for axis, (centres, units) in axes.items():
                output.createDimension(axis, len(centres))
                coordinate = output.createVariable(axis, "f8", (axis,))
                coordinate.units = units
                coordinate[:] = centres
            if name == "near_surface.nc":
                output.createDimension("time", HOURS)
                output.createDimension("local_day", DAYS)
                output.createDimension("bounds", 2)
                clock = output.createVariable("time", "i4", ("time",))
                clock.units = time_units
                clock.calendar = "standard"
                clock.bounds = "time_bounds"
                clock[:] = np.arange(1, HOURS + 1) * SECONDS
                time_bounds = output.createVariable(
                    "time_bounds",
                    "i4",
                    ("time", "bounds"),
                )
                time_bounds[:] = SECONDS * np.column_stack(
                    (
                        np.arange(HOURS),
                        np.arange(1, HOURS + 1),
                    )
                )
                day_clock = output.createVariable(
                    "local_day", "i4", ("local_day",)
                )
                day_clock.units = time_units
                day_clock.calendar = "standard"
                day_clock.bounds = "day_bounds"
                day_clock.long_name = "Europe/Berlin natural day start in UTC"
                day_seconds = np.array(
                    [
                        (boundary - model_start).total_seconds()
                        for boundary in local_boundaries
                    ],
                    dtype=np.int32,
                )
                day_clock[:] = day_seconds[:-1]
                day_bounds = output.createVariable(
                    "day_bounds",
                    "i4",
                    ("local_day", "bounds"),
                )
                day_bounds[:] = np.column_stack(
                    (day_seconds[:-1], day_seconds[1:])
                )
                near_surface = output.createVariable(
                    VARIABLE,
                    "f4",
                    ("time", "lat", "lon"),
                    compression="zlib",
                    chunksizes=(24, GRID_HEIGHT, GRID_WIDTH),
                )
                near_surface.units = UNIT
                near_surface.substance_name = "POLLEN_BIRCH"
                near_surface.cell_methods = "time: mean"
                near_surface.layer_bottom_m = 0
                near_surface.layer_top_m = 50
                near_surface.layer_center_m = 25
                near_surface[:] = hourly
                daily_concentration = output.createVariable(
                    "daily_mean",
                    "f4",
                    ("local_day", "lat", "lon"),
                    compression="zlib",
                )
                daily_concentration.units = UNIT
                daily_concentration.cell_methods = "local_day: mean"
                daily_concentration[:] = daily_mean
            else:
                spin = output.createVariable("spin", "f4", ("lat", "lon"))
                spin.units = INTEGRAL_UNIT
                spin.long_name = (
                    "Sum of complete local natural-day mean concentrations"
                )
                spin[:] = grid_spin
                bavaria = output.createVariable(
                    "bavaria_mask", "i1", ("lat", "lon")
                )
                bavaria.units = "1"
                bavaria.long_name = (
                    "Positive-area intersection with Bavarian state boundary"
                )
                bavaria.flag_values = np.array([0, 1], dtype=np.int8)
                bavaria.flag_meanings = "outside inside"
                bavaria[:] = mask.astype(np.int8)

    for name in PRODUCTS:
        destination = case / name
        if destination.is_symlink() or (
            destination.exists()
            and not filecmp.cmp(destination, staging / name, shallow=False)
        ):
            message = f"{case}: existing output differs: {destination}"
            raise SystemExit(message)
    for name in PRODUCTS:
        try:
            (case / name).hardlink_to(staging / name)
        except FileExistsError as exc:  # ruff: ignore[try-except-in-loop]
            if not filecmp.cmp(case / name, staging / name, shallow=False):
                message = f"{case}: concurrent output differs: {name}"
                raise SystemExit(message) from exc
