"""Prepare Bavarian birch observations and screen them against EXP1."""  # pylint: disable=invalid-name
# pylint: enable=invalid-name

import argparse
from collections.abc import Sequence
import csv
from datetime import date
from datetime import datetime
from datetime import time
from datetime import timedelta
from datetime import timezone
import io
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile
from zoneinfo import ZoneInfo

from netCDF4 import Dataset
from netCDF4 import num2date
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--year", required=True, type=int, choices=(2020, 2021))
parser.add_argument("--raw", required=True, type=Path)
parser.add_argument("--out", required=True, type=Path)
parser.add_argument(
    "--reference", type=Path, help="EXP1 hourly .nc or .nc4 directory"
)
args = parser.parse_args()

year = args.year
utc = timezone.utc
berlin = ZoneInfo("Europe/Berlin")
one_day = timedelta(days=1)
one_hour = timedelta(hours=1)
first_date = date(year, 3, 10)
stop_date = date(year, 7, 1)
dst_date = {2020: date(2020, 3, 29), 2021: date(2021, 3, 28)}[year]
dates = [
    first_date + index * one_day
    for index in range((stop_date - first_date).days)
]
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
GRID_WIDTH = 120
GRID_HEIGHT = 80
LOC_METADATA_FIELDS = 2
PAIR_HOURS = 48
MIN_PAIRS = 2
MIN_DAYS = 30
MIN_POSITIVE_DAYS = 5
MIN_CORRELATION = 0.3
TIME_BOUNDS_COLUMNS = 2
Record = tuple[datetime, datetime, float | None]
DailyRow = tuple[str, int, date, str, str, float | None, str, str]
PairRow = tuple[str, int, datetime, datetime, float, str]
Table = tuple[tuple[str, ...], Sequence[Sequence[object]]]

# SILAM floors the one-based, single-precision grid index.
lon_start = np.float32(8.525)
lat_start = np.float32(47.025)
step = np.float32(0.05)
stations: dict[str, tuple[str, float, float, str, str, int, int]] = {}
loc_path = args.raw / "loc.csv"
with loc_path.open(encoding="utf-8-sig", newline="") as loc_file:
    location_rows = csv.reader(loc_file)
    header = next(location_rows, [])
    if header[:4] != ["code", "location", "latitude", "longtitude"]:
        message = f"{loc_path}: unexpected station column order"
        raise SystemExit(message)
    for station_row in location_rows:
        if not station_row or station_row[0] not in station_ids:
            continue
        station = station_row[0]
        try:
            location, lat, lon = (
                station_row[1],
                float(station_row[2]),
                float(station_row[3]),
            )
            lon_index = math.floor(
                np.float32(1) + (np.float32(lon) - lon_start) / step
            )
            lat_index = math.floor(
                np.float32(1) + (np.float32(lat) - lat_start) / step
            )
        except (IndexError, ValueError, OverflowError) as exc:
            message = f"{station}: invalid location record ({exc})"
            raise SystemExit(message) from exc
        source_metadata = station_row[4:6]
        if len(source_metadata) != LOC_METADATA_FIELDS or not (
            1 <= lon_index < GRID_WIDTH and 1 <= lat_index < GRID_HEIGHT
        ):
            message = f"{station}: incomplete metadata or outside station grid"
            raise SystemExit(message)
        source_column, coverage = source_metadata
        metadata = (
            location,
            lat,
            lon,
            source_column,
            coverage,
            lon_index,
            lat_index,
        )
        if station in stations and stations[station] != metadata:
            message = f"{station}: conflicting station metadata"
            raise SystemExit(message)
        stations[station] = metadata
missing_stations = sorted(set(station_ids) - stations.keys())
if missing_stations:
    message = f"Missing exact station IDs: {missing_stations}"
    raise SystemExit(message)

daily: list[DailyRow] = []
pairs: list[PairRow] = []
day_counts: dict[str, tuple[int, int]] = {}
with ZipFile(args.raw / "spider_data.zip") as archive:
    archive_members = archive.namelist()
    for station in station_ids:
        joined: dict[date, float | None] = {}
        combined_path = args.raw / "concat_data" / f"{station}.csv"
        with combined_path.open(
            encoding="utf-8-sig", newline=""
        ) as combined_file:
            merged_rows = csv.DictReader(combined_file)
            if not {"date", "Betula"} <= set(merged_rows.fieldnames or []):
                message = (
                    f"{station}: missing date or Betula in {combined_path}"
                )
                raise SystemExit(message)
            for merged_row in merged_rows:
                row_label = f"{station}: invalid merged row"
                try:
                    day = date.fromisoformat(merged_row["date"])
                except (TypeError, ValueError) as exc:
                    message = f"{row_label} {merged_rows.line_num}"
                    raise SystemExit(message) from exc
                if not first_date <= day < stop_date:
                    continue
                try:
                    text = merged_row["Betula"].strip()
                    value = float(text) if text else None
                except (AttributeError, TypeError, ValueError) as exc:
                    message = f"{row_label} {merged_rows.line_num}"
                    raise SystemExit(message) from exc
                if value is not None and not math.isfinite(value):
                    message = f"{station} {day}: non-finite merged value"
                    raise SystemExit(message)
                if day in joined and joined[day] != value:
                    message = f"{station} {day}: conflicting merged values"
                    raise SystemExit(message)
                joined[day] = value

        records: dict[date, Record] = {}
        member = f"spider_data/{station}_Betula.csv"
        if archive_members.count(member) != 1:
            message = f"{station}: expected one archive member named {member}"
            raise SystemExit(message)
        with archive.open(member) as data:
            original_rows = csv.DictReader(
                io.TextIOWrapper(data, encoding="utf-8-sig", newline="")
            )
            if not {"from", "to", "value"} <= set(
                original_rows.fieldnames or []
            ):
                message = f"{station}: missing from, to or value in {member}"
                raise SystemExit(message)
            for original_row in original_rows:
                row_label = f"{station}: invalid original row"
                try:
                    obs_start = datetime.fromtimestamp(
                        int(original_row["from"]), utc
                    )
                    local = obs_start.astimezone(berlin)
                    day = local.date()
                except (TypeError, ValueError, OverflowError, OSError) as exc:
                    message = f"{row_label} {original_rows.line_num}"
                    raise SystemExit(message) from exc
                if not first_date <= day < stop_date:
                    continue
                try:
                    obs_end = datetime.fromtimestamp(
                        int(original_row["to"]), utc
                    )
                    text = original_row["value"].strip()
                    value = float(text) if text else None
                except (
                    AttributeError,
                    TypeError,
                    ValueError,
                    OverflowError,
                    OSError,
                ) as exc:
                    message = f"{row_label} {original_rows.line_num}"
                    raise SystemExit(message) from exc
                if local.time() != time() or obs_end - obs_start != one_day:
                    message = (
                        f"{station} {day}: expected 24 hours "
                        "from local midnight"
                    )
                    raise SystemExit(message)
                if value is not None and not math.isfinite(value):
                    message = f"{station} {day}: non-finite original value"
                    raise SystemExit(message)
                record = (obs_start, obs_end, value)
                if day in records and records[day] != record:
                    message = f"{station} {day}: conflicting original records"
                    raise SystemExit(message)
                records[day] = record

        group = "holdout" if station in holdouts else "candidate"
        valid_records: dict[date, tuple[datetime, datetime, float]] = {}
        for day in dates:
            current = records.get(day)
            original = current[2] if current is not None else None
            merged = joined.get(day)
            value = (
                original if original is not None and original >= 0 else None
            )
            merged = merged if merged is not None and merged >= 0 else None
            if merged is None or value is None:
                disagree = merged is not value
            else:
                disagree = not math.isclose(
                    value, merged, rel_tol=1e-12, abs_tol=1e-12
                )
            if disagree:
                message = (
                    f"{station} {day}: original and merged "
                    "Betula values differ"
                )
                raise SystemExit(message)

            flags = []
            if value is None:
                flags.append("missing")
            start_text = end_text = ""
            if current is not None:
                day_start, day_end, _ = current
                if value is not None:
                    valid_records[day] = (day_start, day_end, value)
                start_text = day_start.isoformat().replace("+00:00", "Z")
                end_text = day_end.isoformat().replace("+00:00", "Z")
                previous = records.get(day - one_day)
                following = records.get(day + one_day)
                overlap_before = (
                    previous is not None and previous[1] > day_start
                )
                overlap_after = (
                    following is not None and day_end > following[0]
                )
                if day == dst_date or overlap_before or overlap_after:
                    flags.append("overlap")
            daily.append(
                (
                    station,
                    year,
                    day,
                    start_text,
                    end_text,
                    value,
                    group,
                    "|".join(flags) if flags else "valid",
                )
            )
        day_counts[station] = (
            len(valid_records),
            sum(obs > 0 for _, _, obs in valid_records.values()),
        )

        # Include the final unpaired day only in the daily table.
        for first, second in zip(dates[::2], dates[1::2], strict=False):
            if dst_date in {first, second}:
                continue
            if first not in valid_records or second not in valid_records:
                continue
            pair_start, midpoint, left_obs = valid_records[first]
            next_start, pair_end, right_obs = valid_records[second]
            if midpoint == next_start:
                pair_obs = left_obs / 2 + right_obs / 2
                pairs.append(
                    (station, year, pair_start, pair_end, pair_obs, group)
                )

selection = []
eligible_stations = set()
if args.reference is not None:
    files = sorted(
        (*args.reference.glob("*.nc"), *args.reference.glob("*.nc4"))
    )
    if not files:
        message = f"{year}: no EXP1 NetCDF files under {args.reference}"
        raise SystemExit(message)

    model_start = datetime(year, 3, 1, tzinfo=utc)
    model_stop = datetime(year, 7, 1, tzinfo=utc)
    hours = (model_stop - model_start) // one_hour
    elapsed = np.zeros(hours, dtype=bool)
    initialization_seen = False
    reference_values = {
        station: np.full(hours, np.nan) for station in candidates
    }
    expected_axes = {
        "lon": (8.525 + np.arange(GRID_WIDTH) * 0.05, "degrees_east"),
        "lat": (47.025 + np.arange(GRID_HEIGHT) * 0.05, "degrees_north"),
    }
    for path in files:
        with Dataset(path) as dataset:
            concentration = dataset.variables.get("cnc_POLLEN_BIRCH_m22")
            if concentration is None or (
                getattr(concentration, "substance_name", None)
                != "POLLEN_BIRCH"
            ):
                message = (
                    f"{year}: missing 22 μm birch concentration in {path}"
                )
                raise SystemExit(message)
            dimensions = ("time", "height", "lat", "lon")
            if concentration.dimensions != dimensions or (
                getattr(concentration, "units", None) != "number/m3"
            ):
                message = (
                    f"{year}: wrong birch dimension order or units in {path}"
                )
                raise SystemExit(message)
            height = dataset.variables.get("height")
            layer_centres = [25, 100, 350, 1050, 2550, 5050]
            if (
                height is None
                or getattr(height, "units", None) != "m"
                or (
                    not np.array_equal(
                        height[:].astype(float).filled(np.nan), layer_centres
                    )
                )
            ):
                message = f"{year}: unexpected layer midpoints in {path}"
                raise SystemExit(message)

            reversed_axis = {}
            for axis, (expected, units) in expected_axes.items():
                coordinate = dataset.variables.get(axis)
                if (
                    coordinate is None
                    or getattr(coordinate, "units", None) != units
                ):
                    message = f"{year}: expected {axis} in {units} in {path}"
                    raise SystemExit(message)
                values = coordinate[:].astype(float).filled(np.nan)
                if values.shape != expected.shape:
                    message = f"{year}: wrong {axis} coordinate size in {path}"
                    raise SystemExit(message)
                reverse = values[0] > values[-1]
                ordered = values[::-1] if reverse else values
                if not np.allclose(ordered, expected, rtol=0, atol=5e-6):
                    message = f"{year}: wrong {axis} grid centres in {path}"
                    raise SystemExit(message)
                reversed_axis[axis] = reverse

            clock = dataset.variables["time"]
            calendar = getattr(clock, "calendar", "standard")
            labels: list[datetime] = np.asanyarray(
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
                    message = (
                        f"{year}: no time bounds or SILAM title in {path}"
                    )
                    raise SystemExit(message)
                # SILAM labels AVERAGE output at the right endpoint.
                interval_bounds = [(end - one_hour, end) for end in labels]
            else:
                bounds = dataset.variables[bounds_name]
                if bounds.shape != (len(labels), TIME_BOUNDS_COLUMNS):
                    message = f"{year}: invalid time bounds shape in {path}"
                    raise SystemExit(message)
                decoded_bounds = num2date(
                    bounds[:],
                    getattr(bounds, "units", clock.units),
                    getattr(bounds, "calendar", calendar),
                    only_use_cftime_datetimes=False,
                    only_use_python_datetimes=True,
                )
                interval_bounds = [
                    (left, right)
                    for left, right in np.asanyarray(decoded_bounds).tolist()
                ]

            records_to_read = []
            hour_indices = []
            for position, (interval, label) in enumerate(
                zip(interval_bounds, labels, strict=True)
            ):
                interval_start = interval[0].replace(tzinfo=utc)
                interval_end = interval[1].replace(tzinfo=utc)
                utc_label = label.replace(tzinfo=utc)
                if utc_label == interval_end == model_start:
                    if initialization_seen:
                        message = (
                            f"{year}: duplicate EXP1 initialization "
                            f"at {utc_label}"
                        )
                        raise SystemExit(message)
                    initialization_seen = True
                    continue
                offset, remainder = divmod(
                    interval_start - model_start, one_hour
                )
                if (
                    remainder
                    or interval_end - interval_start != one_hour
                    or not interval_start <= utc_label <= interval_end
                    or not 0 <= offset < hours
                ):
                    message = (
                        f"{year}: invalid hourly interval "
                        f"{interval_start} to {interval_end} in {path}"
                    )
                    raise SystemExit(message)
                if elapsed[offset]:
                    message = (
                        f"{year}: duplicate EXP1 hour ending {interval_end}"
                    )
                    raise SystemExit(message)
                elapsed[offset] = True
                records_to_read.append(position)
                hour_indices.append(offset)

            if not records_to_read:
                continue
            for station in candidates:
                ix, iy = stations[station][-2:]
                x_index = GRID_WIDTH - ix if reversed_axis["lon"] else ix - 1
                y_index = GRID_HEIGHT - iy if reversed_axis["lat"] else iy - 1
                output = concentration[records_to_read, 0, y_index, x_index]
                reference_values[station][hour_indices] = output.astype(
                    float
                ).filled(np.nan)

    if not elapsed.all():
        offset = int(np.flatnonzero(~elapsed)[0])
        missing_end = model_start + (offset + 1) * one_hour
        message = f"{year}: missing EXP1 hour ending {missing_end}"
        raise SystemExit(message)

    modeled_obs: dict[str, list[tuple[float, float]]] = {
        station: [] for station in candidates
    }
    for station, _, pair_start, pair_end, observed, group in pairs:
        if group == "holdout":
            continue
        first_hour = (pair_start - model_start) // one_hour
        last_hour = (pair_end - model_start) // one_hour
        values = reference_values[station][first_hour:last_hour]
        if (
            len(values) != PAIR_HOURS
            or not np.isfinite(values).all()
            or (values < 0).any()
        ):
            message = (
                f"{station} {year}: invalid EXP1 concentration for "
                f"{pair_start} to {pair_end}"
            )
            raise SystemExit(message)
        modeled_obs[station].append((observed, float(values.mean())))

    for station in sorted(candidates):
        n_days, n_positive = day_counts[station]
        n_pairs = len(modeled_obs[station])
        r = None
        reason = "insufficient_pairs"
        if n_pairs >= MIN_PAIRS:
            observed_values, modeled_values = np.asarray(
                modeled_obs[station], dtype=float
            ).T
            # Shift first so a constant decimal stays exactly constant.
            x = observed_values - observed_values[0]
            y = modeled_values - modeled_values[0]
            x -= x.mean()
            y -= y.mean()
            sum_squares = float(np.dot(x, x) * np.dot(y, y))
            if sum_squares == 0:
                reason = "constant_series"
            else:
                r = float(np.dot(x, y)) / math.sqrt(sum_squares)
                reason = (
                    "eligible" if r > MIN_CORRELATION else "low_correlation"
                )
        if n_days < MIN_DAYS:
            reason = "insufficient_days"
        elif n_positive < MIN_POSITIVE_DAYS:
            reason = "insufficient_positive_days"
        eligible = reason == "eligible"
        if eligible:
            eligible_stations.add(station)
        selection.append(
            (station, year, n_days, n_positive, n_pairs, r, eligible, reason)
        )

out = args.out
out.parent.mkdir(parents=True, exist_ok=True)
with TemporaryDirectory(prefix=f".{out.name}-", dir=out.parent) as temporary:
    staging = Path(temporary) / out.name
    staging.mkdir(mode=0o700)
    tables: dict[str, Table] = {
        "daily.csv": (
            (
                "id",
                "year",
                "date",
                "start_utc",
                "end_utc",
                "obs",
                "group",
                "flag",
            ),
            daily,
        ),
        "pairs.csv": (
            ("id", "year", "start_utc", "end_utc", "obs", "group"),
            [
                (
                    station,
                    year,
                    pair_start.strftime("%Y-%m-%dT%H:%M:%SZ"),
                    pair_end.strftime("%Y-%m-%dT%H:%M:%SZ"),
                    pair_obs,
                    group,
                )
                for station, _, pair_start, pair_end, pair_obs, group in pairs
            ],
        ),
        "station_metadata.csv": (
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
            ),
            [
                (station, *stations[station], "number/m3")
                for station in station_ids
            ],
        ),
    }
    if args.reference is not None:
        tables["selection.csv"] = (
            (
                "id",
                "year",
                "n_days",
                "n_positive",
                "n_pairs",
                "r",
                "eligible",
                "reason",
            ),
            selection,
        )
    for name, (columns, rows) in tables.items():
        with (staging / name).open("w", encoding="utf-8", newline="") as table:
            writer = csv.writer(table)
            writer.writerow(columns)
            writer.writerows(rows)
    with (staging / "stations.prn").open("w", encoding="utf-8") as prn:
        for station in station_ids:
            lat, lon = stations[station][1:3]
            prn.write(
                f"station = {station} {lat:.10g} {lon:.10g} 0 {station}\n"
            )

    # The Fortran reader expects station blocks with end times in UTC.
    observation_sets = {"eval.ts": holdouts}
    if eligible_stations:
        observation_sets["assim.ts"] = eligible_stations
    for name, included in observation_sets.items():
        with (staging / name).open("w", encoding="utf-8") as series:
            for station, _year, _start, pair_end, pair_obs, _group in pairs:
                if station in included:
                    stamp = (
                        f"{pair_end.year} {pair_end.month} "
                        f"{pair_end.day} {pair_end.hour}"
                    )
                    series.write(
                        f"{station} POLLEN_BIRCH {stamp} {PAIR_HOURS} "
                        f"{pair_obs:.16g} 6\n"
                    )

    if not out.exists():
        staging.rename(out)
    else:
        if out.is_symlink() or not out.is_dir():
            message = f"{year}: invalid observation output directory {out}"
            raise SystemExit(message)
        ordered_files = [*tables, "stations.prn", *observation_sets]
        for name in ordered_files:
            target = out / name
            if target.is_symlink() or (
                target.exists()
                and target.read_bytes() != (staging / name).read_bytes()
            ):
                message = f"{year}: existing product differs: {target}"
                raise SystemExit(message)
        # Publish assimilation after all other inputs and the selection.
        for name in ordered_files:
            try:
                (out / name).hardlink_to(staging / name)
            except FileExistsError as exc:  # ruff: ignore[try-except-in-loop]
                # Check each atomic publication independently for races.
                if (out / name).read_bytes() != (staging / name).read_bytes():
                    message = (
                        f"{year}: concurrent output differs: {out / name}"
                    )
                    raise SystemExit(message) from exc

if args.reference is not None and not eligible_stations:
    message = (
        f"{year}: no eligible assimilation station; "
        f"see {out / 'selection.csv'}"
    )
    raise SystemExit(message)

sys.stdout.write(
    f"{year}: {len(stations)} stations, {len(daily)} station-days, "
    f"{len(pairs)} pairs in {out}\n"
)
