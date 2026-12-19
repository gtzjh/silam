"""Verify paired station and complete natural-day birch SPIn."""

# Declare station IDs and file lists independently for the fixture.
# pylint: disable=duplicate-code

import argparse
import csv
from datetime import date
from datetime import datetime
from datetime import time
from datetime import timedelta
from datetime import timezone
from itertools import pairwise
import logging
import os
from pathlib import Path
import subprocess  # ruff: ignore[suspicious-subprocess-import]
import sys
from tempfile import mkdtemp
from zoneinfo import ZoneInfo

import geopandas
from netCDF4 import Dataset
from netCDF4 import num2date
import numpy as np
from shapely.geometry import box

HOURS = 2928
DAYS = 113
SECONDS = 3600
DAY_HOURS = 24
WIDTH = 120
HEIGHT = 80
RTOL = 1e-5
ATOL = 0.001
VARIABLE = "cnc_POLLEN_BIRCH_m22"
PRODUCTS = (
    "near_surface.nc",
    "daily_pairs.csv",
    "station_spin.csv",
    "spin.nc",
)

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("acceptance", choices=("A14",))
parser.parse_args()
logging.basicConfig(
    level=logging.INFO, format="%(message)s", stream=sys.stdout
)
logger = logging.getLogger(__name__)

source = Path(os.environ["S"]).resolve()
run = Path(os.environ["R"])
implementation = source / "postprocessing/05_calculate_spin.py"
if Path.cwd().resolve() != source or not implementation.is_file():
    message = f"Run from S with the SPIn CLI present: {implementation}"
    raise AssertionError(message)
checks = run / "checks/A14"
checks.mkdir(parents=True, exist_ok=True)
fixture = Path(mkdtemp(prefix="a14_paired-", dir=checks))
logger.info("A14 evidence: %s", fixture)
synthetic_env = os.environ.copy()
synthetic_env["D"] = str(fixture)
command = [sys.executable, "-B", str(implementation)]
berlin = ZoneInfo("Europe/Berlin")
utc = timezone.utc
hour = timedelta(hours=1)
one_day = timedelta(days=1)
year = 2020
zero = datetime(year, 3, 1, tzinfo=utc)
dates = [date(year, 3, 10) + day * one_day for day in range(DAYS)]
starts = [
    datetime.combine(day, time(), berlin).astimezone(utc) for day in dates
]
starts.append(datetime(year, 7, 1, tzinfo=berlin).astimezone(utc))
indices = [(stamp - zero) // hour for stamp in starts]
longitude = 8.525 + 0.05 * np.arange(WIDTH)
latitude = 47.025 + 0.05 * np.arange(HEIGHT)
holdouts = {"DEBAMB", "DEMIND"}
stations = (
    "DEALTO",
    "DEBAMB",
    "DEBIED",
    "DEFEUC",
    "DEGARM",
    "DEHOF",
    "DEMARK",
    "DEMIND",
    "DEMUST",
    "DEOBER",
    "DEUFS",
    "DEVIEC",
)
STATION_ROW = 10
station_cells = {
    station: (STATION_ROW, 10 + 2 * index)
    for index, station in enumerate(stations)
}
paired_cell = station_cells["DEALTO"]
zero_cell = station_cells["DEBIED"]
dst_cell = station_cells["DEBAMB"]
plain_cell = (11, 10)
outside_cell = (0, 0)

# A narrow piece intersects the edge cell without covering its centre.
static = fixture / "inputs/static"
static.mkdir(parents=True)
state = geopandas.GeoDataFrame(
    geometry=[box(8.99, 47.5, 9.11, 47.565)],
    crs="EPSG:4326",
).to_crs(3035)
state.to_file(static / "bayern.gpkg", driver="GPKG")
cases = fixture / "runs"
obs_dir = cases / str(year) / "obs"
obs_dir.mkdir(parents=True)
obs_path = obs_dir / "daily.csv"
with (obs_dir / "station_metadata.csv").open(
    "w", encoding="utf-8", newline=""
) as stream:
    writer = csv.writer(stream)
    writer.writerow(
        (
            "id",
            "location",
            "lat",
            "lon",
            "loc_column_5",
            "population_coverage",
            "silam_ix",
            "silam_iy",
            "concentration_unit",
        )
    )
    for station, (iy, ix) in station_cells.items():
        writer.writerow(
            (
                station,
                station,
                latitude[iy] + 0.035,
                longitude[ix] + 0.035,
                "",
                "",
                ix + 1,
                iy + 1,
                "number/m3",
            )
        )
dst = dates.index(date(year, 3, 29))
with obs_path.open("w", encoding="utf-8", newline="") as stream:
    writer = csv.writer(stream)
    writer.writerow(
        ("id", "year", "date", "start_utc", "end_utc", "obs", "group", "flag")
    )
    for station in stations:
        for index, day in enumerate(dates):
            value = None
            if station == "DEALTO":
                value = {0: 12, 2: 24}.get(index)
            if station == "DEBIED" and index == 0:
                value = 0
            if station == "DEBAMB" and index in {dst, dst + 1}:
                value = 1
            flag = "valid" if value is not None else "missing"
            if index in {dst, dst + 1}:
                flag = f"{flag}|overlap"
            start = starts[index]
            writer.writerow(
                (
                    station,
                    year,
                    day,
                    start.isoformat().replace("+00:00", "Z"),
                    (start + one_day).isoformat().replace("+00:00", "Z"),
                    value,
                    "holdout" if station in holdouts else "candidate",
                    flag,
                )
            )

baseline = cases / str(year) / "EXP1"
native = baseline / "hourly"
native.mkdir(parents=True)
# Whole-season time grid. The upper layers have distinctive values.
series = np.zeros(HOURS + 1, dtype=np.float32)
for index, value in enumerate((10, 20, 30)):
    series[indices[index] + 1 : indices[index + 1] + 1] = value
special = np.zeros_like(series)
special[indices[dst] + 1 : indices[dst + 1] + 1] = np.arange(1, DAY_HOURS)
special[indices[dst + 1] + 1] = 100
# The March 29 UTC hour ending at 23Z belongs to the *next* local day.
# It does, however, belong to the original 24-hour ePIN record.
faults = {
    "missing_hour": (DAY_HOURS, "missing hour"),
    "duplicate_hour": (DAY_HOURS, "duplicate hour"),
    "duplicate_initialization": (0, "duplicate initialization"),
}
for fault in faults:
    (fixture / fault / str(year) / "EXP1/hourly").mkdir(parents=True)
for first in range(0, HOURS + 1, DAY_HOURS):
    epoch = zero + first * hour
    filename = f"EXP1_{epoch:%Y%m%d}.nc4"
    frames = np.arange(first, min(first + DAY_HOURS, HOURS + 1))
    targets = [(native / filename, frames)]
    for fault, (fault_day, _) in faults.items():
        target = fixture / fault / str(year) / "EXP1/hourly" / filename
        if first == fault_day:
            fault_frames = (
                frames[1:]
                if fault == "missing_hour"
                else np.r_[frames[0], frames]
            )
            targets.append((target, fault_frames))
    for target, frame_indices in targets:
        with Dataset(target, "w", format="NETCDF4") as nc:
            nc.title = "SILAM_OUTPUT"
            for axis, values, units in (
                ("lon", longitude, "degrees_east"),
                ("lat", latitude, "degrees_north"),
                ("height", [25, 100, 350, 1050, 2550, 5050], "m"),
            ):
                nc.createDimension(axis, len(values))
                coord = nc.createVariable(axis, "f4", (axis,))
                coord.units = units
                coord[:] = values
            nc.createDimension("time", len(frame_indices))
            clock = nc.createVariable("time", "i4", ("time",))
            clock.units = f"seconds since {zero:%Y-%m-%d %H:%M:%S} UTC"
            clock.calendar = "standard"
            clock[:] = frame_indices * SECONDS
            cnc = nc.createVariable(
                VARIABLE,
                "f4",
                ("time", "height", "lat", "lon"),
                compression="zlib",
                chunksizes=(len(frame_indices), 1, HEIGHT, WIDTH),
            )
            cnc.units = "number/m3"
            cnc.substance_name = "POLLEN_BIRCH"
            field = np.broadcast_to(
                series[frame_indices, None, None],
                (len(frame_indices), HEIGHT, WIDTH),
            ).copy()
            field[:, zero_cell[0], zero_cell[1]] = 0
            field[:, dst_cell[0], dst_cell[1]] = special[frame_indices]
            cnc[:, 0] = field
            cnc[:, 1:] = 999
            if first == 0:
                cnc[frame_indices == 0, 1:] = 0
    for fault, (fault_day, _) in faults.items():
        if first != fault_day:
            (
                fixture / fault / str(year) / "EXP1/hourly" / filename
            ).hardlink_to(native / filename)

for scenario in ("baseline", *faults):
    case = (
        baseline
        if scenario == "baseline"
        else fixture / scenario / str(year) / "EXP1"
    )
    result = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
        [*command, "--case", str(case), "--obs", str(obs_path)],
        env=synthetic_env,
        check=False,
        capture_output=True,
        text=True,
    )
    (fixture / f"{scenario}.stdout").write_text(
        result.stdout, encoding="utf-8"
    )
    (fixture / f"{scenario}.stderr").write_text(
        result.stderr, encoding="utf-8"
    )
    if scenario == "baseline":
        if result.returncode:
            message = f"a14_paired failed: {result.stderr}"
            raise AssertionError(message)
    elif (
        not result.returncode
        or faults[scenario][1] not in result.stderr
        or any((case / name).exists() for name in PRODUCTS)
    ):
        message = f"{scenario}: incorrect rejection: {result.stderr}"
        raise AssertionError(message)

with (baseline / "daily_pairs.csv").open(
    encoding="utf-8", newline=""
) as stream:
    pairs = {(row["id"], row["date"]): row for row in csv.DictReader(stream)}
with (baseline / "station_spin.csv").open(
    encoding="utf-8", newline=""
) as stream:
    totals = {row["id"]: row for row in csv.DictReader(stream)}
with Dataset(baseline / "spin.nc") as nc:
    grid_spin = nc["spin"][:]
    state_mask = nc["bavaria_mask"][:]
    observed = totals["DEALTO"]
    expected = (40.0, 36.0, 2, 60.0)
    actual = (
        float(observed["spin_mdl"]),
        float(observed["spin_obs"]),
        int(observed["n_days"]),
        float(grid_spin[paired_cell]),
    )
    if actual != expected:
        message = f"a14_paired: expected {expected}, got {actual}"
        raise AssertionError(message)
    if (
        not state_mask[plain_cell]
        or state_mask[outside_cell]
        or grid_spin[outside_cell] != expected[-1]
    ):
        message = "State edge or full rectangular SPIn is incorrect"
        raise AssertionError(message)
    expected_dst_grid = (
        sum(range(1, DAY_HOURS)) / (DAY_HOURS - 1) + 100 / DAY_HOURS
    )
    np.testing.assert_allclose(
        grid_spin[dst_cell], expected_dst_grid, rtol=RTOL, atol=ATOL
    )
zero_record = pairs["DEBIED", str(dates[0])]
dst_record = pairs["DEBAMB", str(dates[dst])]
if (
    zero_record["valid"] != "True"
    or zero_record["obs"] != "0.0"
    or zero_record["mdl"] != "0.0"
    or int(totals["DEBIED"]["n_days"]) != 1
):
    message = "Valid zero record mishandled"
    raise AssertionError(message)
if (
    pairs["DEALTO", str(dates[1])]["valid"] != "False"
    or int(totals["DEBAMB"]["n_days"]) != 2  # ruff: ignore[magic-value-comparison]
    or len(pairs) != DAYS * len(stations)
):
    message = "Missing day, zero, or overlapping ePIN record mishandled"
    raise AssertionError(message)
np.testing.assert_allclose(
    float(dst_record["mdl"]),
    (sum(range(1, DAY_HOURS)) + 100) / DAY_HOURS,
    rtol=RTOL,
    atol=ATOL,
)
with Dataset(baseline / "near_surface.nc") as nc:
    if nc[VARIABLE].shape != (HOURS, HEIGHT, WIDTH) or nc[
        "daily_mean"
    ].shape != (DAYS, HEIGHT, WIDTH):
        message = "Incorrect hourly or daily output shape"
        raise AssertionError(message)
    np.testing.assert_allclose(
        nc["daily_mean"][dst, dst_cell[0], dst_cell[1]],
        sum(range(1, DAY_HOURS)) / (DAY_HOURS - 1),
        rtol=RTOL,
        atol=ATOL,
    )
logger.info(
    "PASS a14_paired, cross-midnight/DST, zero, "
    "missing/duplicate hour and initialization"
)

# Independently sample one valid station and a nonstation Bavarian grid
# point from the full-season original files per real experiment.
blocked = []
for year in (2020, 2021):
    obs_path = run / str(year) / "obs/daily.csv"
    for experiment in ("EXP1", "EXP2", "EXP3"):
        case = run / str(year) / experiment
        absent = [name for name in PRODUCTS if not (case / name).is_file()]
        if absent or not obs_path.is_file():
            # Audit EXP3 after its own replay gate.
            if experiment != "EXP3" or case.exists():
                blocked.append(f"{year}/{experiment}: {absent}")
            continue
        with (obs_path.parent / "station_metadata.csv").open(
            encoding="utf-8", newline=""
        ) as stream:
            metadata = {row["id"]: row for row in csv.DictReader(stream)}
        with obs_path.open(encoding="utf-8", newline="") as stream:
            raw = list(csv.DictReader(stream))
        with (case / "daily_pairs.csv").open(
            encoding="utf-8", newline=""
        ) as stream:
            daily = list(csv.DictReader(stream))
        with (case / "station_spin.csv").open(
            encoding="utf-8", newline=""
        ) as stream:
            spin = {row["id"]: row for row in csv.DictReader(stream)}
        if len(daily) != DAYS * len(stations) or set(spin) != set(stations):
            message = f"{case}: incomplete station output"
            raise AssertionError(message)
        station = max(
            (int(item["n_days"]), sid) for sid, item in spin.items()
        )[1]
        occupied = {
            (int(record["silam_iy"]) - 1, int(record["silam_ix"]) - 1)
            for record in metadata.values()
        }
        row, col = (
            int(metadata[station]["silam_iy"]) - 1,
            int(metadata[station]["silam_ix"]) - 1,
        )
        with Dataset(case / "spin.nc") as nc:
            spatial = nc["spin"][:]
            mask = nc["bavaria_mask"][:].astype(bool)
        for cell in occupied:
            mask[cell] = False
        nonstation = np.unravel_index(
            np.argmax(np.where(mask, spatial, -np.inf)), spatial.shape
        )
        station_hourly = {}
        grid_hourly = {}
        for path in sorted((case / "hourly").glob("*.nc4")):
            with Dataset(path) as nc:
                clock = nc["time"]
                stamps = num2date(
                    clock[:],
                    clock.units,
                    getattr(clock, "calendar", "standard"),
                    only_use_cftime_datetimes=False,
                    only_use_python_datetimes=True,
                )
                field_nc = nc[VARIABLE]
                for label, station_value, grid_value in zip(
                    np.asarray(stamps).tolist(),
                    field_nc[:, 0, row, col],
                    field_nc[:, 0, nonstation[0], nonstation[1]],
                    strict=True,
                ):
                    stamp = label.replace(tzinfo=utc)
                    station_hourly[stamp] = float(station_value)
                    grid_hourly[stamp] = float(grid_value)
        start_year = datetime(year, 3, 1, tzinfo=utc)
        labels = [start_year + offset * hour for offset in range(1, HOURS + 1)]
        if set(station_hourly) != {start_year, *labels}:
            message = f"{case}: incomplete native hourly reference"
            raise AssertionError(message)
        days = [date(year, 3, 10) + day * one_day for day in range(DAYS + 1)]
        boundary = [
            datetime.combine(day, time(), berlin).astimezone(utc)
            for day in days
        ]
        independent_grid = []
        for start, end in pairwise(boundary):
            day_values = [
                grid_hourly[label] for label in labels if start < label <= end
            ]
            independent_grid.append(float(np.mean(day_values)))
        with Dataset(case / "near_surface.nc") as nc:
            np.testing.assert_allclose(
                nc["daily_mean"][:, nonstation[0], nonstation[1]],
                independent_grid,
                rtol=RTOL,
                atol=ATOL,
            )
        np.testing.assert_allclose(
            spatial[nonstation], sum(independent_grid), rtol=RTOL, atol=ATOL
        )
        daily_reference = {
            record["date"]: record for record in raw if record["id"] == station
        }
        model_values = []
        obs_values = []
        for record in daily:
            if record["id"] != station:
                continue
            raw_record = daily_reference[record["date"]]
            raw_value = raw_record["obs"]
            valid = bool(raw_value) and float(raw_value) >= 0
            if record["valid"] != str(valid):
                message = f"{case} {station} {record['date']}: invalid pairing"
                raise AssertionError(message)
            if valid:
                start = datetime.fromisoformat(
                    raw_record["start_utc"].replace("Z", "+00:00")
                )
                end = datetime.fromisoformat(
                    raw_record["end_utc"].replace("Z", "+00:00")
                )
                total = 0.0
                for label in labels:
                    overlap = min(label, end) - max(label - hour, start)
                    total += (
                        max(0.0, overlap.total_seconds())
                        * station_hourly[label]
                    )
                reference = total / (end - start).total_seconds()
                np.testing.assert_allclose(
                    float(record["mdl"]), reference, rtol=RTOL, atol=ATOL
                )
                model_values.append(reference)
                obs_values.append(float(raw_value))
        observed = spin[station]
        np.testing.assert_allclose(
            [
                float(observed["spin_mdl"]),
                float(observed["spin_obs"]),
                int(observed["n_days"]),
            ],
            [sum(model_values), sum(obs_values), len(obs_values)],
            rtol=RTOL,
            atol=ATOL,
        )
        logger.info(
            "PASS %s %s: %s n=%s model=%s obs=%s; nonstation %s SPIn=%s",
            year,
            experiment,
            station,
            len(obs_values),
            sum(model_values),
            sum(obs_values),
            nonstation,
            sum(independent_grid),
        )
if blocked:
    message = "BLOCKED A14 real products: " + "; ".join(blocked)
    raise SystemExit(message)
logger.info("PASS A14")
