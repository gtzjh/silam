"""Prepare Bavarian ePIN birch observations and optionally screen against EXP1."""

import argparse
import csv
import io
import math
from datetime import date, datetime, time, timedelta, timezone
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
from zoneinfo import ZoneInfo

import numpy as np
from netCDF4 import Dataset, num2date

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--year", required=True, type=int, choices=(2020, 2021))
parser.add_argument("--raw", required=True, type=Path)
parser.add_argument("--out", required=True, type=Path)
parser.add_argument("--reference", type=Path, help="EXP1 hourly NetCDF directory")
args = parser.parse_args()

year = args.year
utc = timezone.utc
berlin = ZoneInfo("Europe/Berlin")
one_day = timedelta(days=1)
one_hour = timedelta(hours=1)
first_date = date(year, 3, 10)
stop_date = date(year, 7, 1)
dst_date = date(year, 3, 29 if year == 2020 else 28)
dates = [first_date + index * one_day for index in range((stop_date - first_date).days)]
holdouts = {"DEBAMB", "DEMIND"}
candidates = {
    "DEALTO", "DEBIED", "DEFEUC", "DEGARM", "DEHOF", "DEMARK",
    "DEMUST", "DEOBER", "DEUFS", "DEVIEC",
}
station_ids = sorted(holdouts | candidates)

# SILAM's Fortran REAL projection uses the first grid centre and takes
# floor of the one-based continuous index before selecting layer one.
lon_start = np.float32(8.525)
lat_start = np.float32(47.025)
step = np.float32(0.05)
stations = {}
with (args.raw / "loc.csv").open(encoding="utf-8-sig", newline="") as file:
    reader = csv.reader(file)
    header = next(reader, [])
    if header[:4] != ["code", "location", "latitude", "longtitude"]:
        raise SystemExit(f"{args.raw / 'loc.csv'}: unexpected station column order")
    for row in reader:
        if not row or row[0] not in station_ids:
            continue
        station = row[0]
        try:
            location, lat, lon = row[1], float(row[2]), float(row[3])
            source_metadata = tuple(row[4:6])
            lon_index = math.floor(np.float32(1) + (np.float32(lon) - lon_start) / step)
            lat_index = math.floor(np.float32(1) + (np.float32(lat) - lat_start) / step)
        except (IndexError, ValueError, OverflowError) as exc:
            raise SystemExit(f"{station}: invalid location record ({exc})") from exc
        if len(source_metadata) != 2 or not (1 <= lon_index < 120 and 1 <= lat_index < 80):
            raise SystemExit(f"{station}: incomplete metadata or outside SILAM station grid")
        metadata = (location, lat, lon, *source_metadata, lon_index, lat_index)
        if station in stations and stations[station] != metadata:
            raise SystemExit(f"{station}: conflicting station metadata")
        stations[station] = metadata
if stations.keys() != set(station_ids):
    raise SystemExit(f"Missing exact station IDs: {sorted(set(station_ids) - stations.keys())}")

daily = []
pairs = []
day_counts = {}
with ZipFile(args.raw / "spider_data.zip") as archive:
    archive_members = archive.namelist()
    for station in station_ids:
        joined = {}
        combined_path = args.raw / "concat_data" / f"{station}.csv"
        with combined_path.open(encoding="utf-8-sig", newline="") as file:
            reader = csv.DictReader(file)
            if not {"date", "Betula"} <= set(reader.fieldnames or []):
                raise SystemExit(f"{station}: missing date or Betula column in {combined_path}")
            for row in reader:
                try:
                    day = date.fromisoformat(row["date"])
                    if not first_date <= day < stop_date:
                        continue
                    text = row["Betula"].strip()
                    value = float(text) if text else None
                except (AttributeError, TypeError, ValueError) as exc:
                    raise SystemExit(f"{station}: invalid merged row {reader.line_num}") from exc
                if value is not None and not math.isfinite(value):
                    raise SystemExit(f"{station} {day}: non-finite merged concentration")
                if day in joined and joined[day] != value:
                    raise SystemExit(f"{station} {day}: conflicting merged concentrations")
                joined[day] = value

        records = {}
        member = f"spider_data/{station}_Betula.csv"
        if archive_members.count(member) != 1:
            raise SystemExit(f"{station}: expected one archive member named {member}")
        with archive.open(member) as data:
            reader = csv.DictReader(io.TextIOWrapper(data, encoding="utf-8-sig", newline=""))
            if not {"from", "to", "value"} <= set(reader.fieldnames or []):
                raise SystemExit(f"{station}: missing from, to or value column in {member}")
            for row in reader:
                try:
                    start = datetime.fromtimestamp(int(row["from"]), utc)
                    local = start.astimezone(berlin)
                    day = local.date()
                    if not first_date <= day < stop_date:
                        continue
                    end = datetime.fromtimestamp(int(row["to"]), utc)
                    text = row["value"].strip()
                    value = float(text) if text else None
                except (AttributeError, TypeError, ValueError, OverflowError, OSError) as exc:
                    raise SystemExit(f"{station}: invalid original row {reader.line_num}") from exc
                if local.time() != time() or end - start != one_day:
                    raise SystemExit(f"{station} {day}: expected a 24-hour record from local midnight")
                if value is not None and not math.isfinite(value):
                    raise SystemExit(f"{station} {day}: non-finite original concentration")
                record = (start, end, value)
                if day in records and records[day] != record:
                    raise SystemExit(f"{station} {day}: conflicting original records")
                records[day] = record

        group = "holdout" if station in holdouts else "candidate"
        valid_records = {}
        for day in dates:
            start, end, original = records.get(day, (None, None, None))
            merged = joined.get(day)
            value = original if original is not None and original >= 0 else None
            merged = merged if merged is not None and merged >= 0 else None
            if (merged is None) != (value is None) or (
                value is not None and not math.isclose(value, merged, rel_tol=1e-12, abs_tol=1e-12)
            ):
                raise SystemExit(f"{station} {day}: original and merged Betula concentrations disagree")

            flags = []
            if value is None:
                flags.append("missing")
            else:
                valid_records[day] = (start, end, value)
            if start is not None:
                previous = records.get(day - one_day)
                following = records.get(day + one_day)
                if day == dst_date or (previous and previous[1] > start) or (
                    following and end > following[0]
                ):
                    flags.append("overlap")
            daily.append((
                station, year, day,
                start.isoformat().replace("+00:00", "Z") if start is not None else "",
                end.isoformat().replace("+00:00", "Z") if end is not None else "",
                value, group, "|".join(flags) if flags else "valid",
            ))
        day_counts[station] = (
            len(valid_records), sum(value > 0 for _, _, value in valid_records.values())
        )

        for first, second in zip(dates[::2], dates[1::2]):
            if dst_date in (first, second) or first not in valid_records or second not in valid_records:
                continue
            start, midpoint, left = valid_records[first]
            following, end, right = valid_records[second]
            if midpoint == following:
                pairs.append((station, year, start, end, left / 2 + right / 2, group))

selection = []
eligible_stations = set()
if args.reference is not None:
    files = sorted(args.reference.glob("*.nc"))
    if not files:
        raise SystemExit(f"{year}: no EXP1 NetCDF files under {args.reference}")

    model_start = datetime(year, 3, 1, tzinfo=utc)
    model_stop = datetime(year, 7, 1, tzinfo=utc)
    hours = (model_stop - model_start) // one_hour
    elapsed = np.zeros(hours, dtype=bool)
    reference_values = {station: np.full(hours, np.nan) for station in candidates}
    expected_axes = {
        "lon": (8.525 + np.arange(120) * 0.05, "degrees_east"),
        "lat": (47.025 + np.arange(80) * 0.05, "degrees_north"),
    }
    for path in files:
        with Dataset(path) as file:
            concentration = file.variables.get("cnc_POLLEN_BIRCH_m22")
            if getattr(concentration, "substance_name", None) != "POLLEN_BIRCH":
                raise SystemExit(f"{year}: missing 22 μm birch concentration in {path}")
            if concentration.dimensions != ("time", "height", "lat", "lon") or (
                getattr(concentration, "units", None) != "number/m3"
            ):
                raise SystemExit(f"{year}: unexpected birch dimension order or units in {path}")
            height = file.variables.get("height")
            if getattr(height, "units", None) != "m" or not np.array_equal(
                height[:].astype(float).filled(np.nan), [25, 100, 350, 1050, 2550, 5050]
            ):
                raise SystemExit(f"{year}: unexpected layer midpoints in {path}")

            reversed_axis = {}
            for axis, (expected, units) in expected_axes.items():
                coordinate = file.variables.get(axis)
                if getattr(coordinate, "units", None) != units:
                    raise SystemExit(f"{year}: expected {axis} coordinate in {units} in {path}")
                values = coordinate[:].astype(float).filled(np.nan)
                if values.shape != expected.shape:
                    raise SystemExit(f"{year}: wrong {axis} coordinate size in {path}")
                reverse = values[0] > values[-1]
                ordered = values[::-1] if reverse else values
                if not np.allclose(ordered, expected, rtol=0, atol=5e-6):
                    raise SystemExit(f"{year}: wrong {axis} grid centres in {path}")
                reversed_axis[axis] = reverse

            clock = file.variables["time"]
            calendar = getattr(clock, "calendar", "standard")
            stamp = num2date(clock[:], clock.units, calendar, only_use_cftime_datetimes=False,
                             only_use_python_datetimes=True)
            bounds_name = getattr(clock, "bounds", None)
            if bounds_name is None:
                if getattr(file, "title", "").lower() != "silam_output":
                    raise SystemExit(f"{year}: no hourly time bounds or SILAM output title in {path}")
                # SILAM labels its AVERAGE outputs at the right endpoint.
                interval_bounds = [(end - one_hour, end) for end in stamp]
            else:
                bounds = file.variables[bounds_name]
                if bounds.shape != (len(stamp), 2):
                    raise SystemExit(f"{year}: invalid time bounds shape in {path}")
                interval_bounds = num2date(
                    bounds[:], getattr(bounds, "units", clock.units),
                    getattr(bounds, "calendar", calendar), only_use_cftime_datetimes=False,
                    only_use_python_datetimes=True,
                )

            records_to_read = []
            hour_indices = []
            for position, ((left, right), label) in enumerate(zip(interval_bounds, stamp, strict=True)):
                left = left.replace(tzinfo=utc)
                right = right.replace(tzinfo=utc)
                label = label.replace(tzinfo=utc)
                if label == model_start and right == model_start:
                    continue  # Initial snapshot has no complete model hour.
                offset, remainder = divmod(left - model_start, one_hour)
                if remainder or right - left != one_hour or not left <= label <= right or (
                    not 0 <= offset < hours
                ):
                    raise SystemExit(f"{year}: invalid hourly interval {left} to {right} in {path}")
                if elapsed[offset]:
                    raise SystemExit(f"{year}: duplicate EXP1 hour ending {right}")
                elapsed[offset] = True
                records_to_read.append(position)
                hour_indices.append(offset)

            if not records_to_read:
                continue
            for station in candidates:
                ix, iy = stations[station][-2:]
                x = 120 - ix if reversed_axis["lon"] else ix - 1
                y = 80 - iy if reversed_axis["lat"] else iy - 1
                output = concentration[records_to_read, 0, y, x].astype(float).filled(np.nan)
                reference_values[station][hour_indices] = output

    if not elapsed.all():
        offset = int(np.flatnonzero(~elapsed)[0])
        raise SystemExit(f"{year}: missing EXP1 hour ending {model_start + (offset + 1) * one_hour}")

    modeled_obs = {station: [] for station in candidates}
    for station, _, start, end, observed, group in pairs:
        if group == "holdout":
            continue
        left = (start - model_start) // one_hour
        right = (end - model_start) // one_hour
        values = reference_values[station][left:right]
        if len(values) != 48 or not np.isfinite(values).all() or (values < 0).any():
            raise SystemExit(f"{station} {year}: invalid EXP1 concentration for {start} to {end}")
        modeled_obs[station].append((observed, float(values.mean())))

    for station in sorted(candidates):
        n_days, n_positive = day_counts[station]
        n_pairs = len(modeled_obs[station])
        r = None
        reason = "insufficient_pairs"
        if n_pairs >= 2:
            observed, modeled = np.asarray(modeled_obs[station], dtype=float).T
            # Shift before centering so a constant decimal stays exactly constant.
            x = observed - observed[0]
            y = modeled - modeled[0]
            x -= x.mean()
            y -= y.mean()
            sum_squares = float(np.dot(x, x) * np.dot(y, y))
            if sum_squares == 0:
                reason = "constant_series"
            else:
                r = float(np.dot(x, y)) / math.sqrt(sum_squares)
                reason = "eligible" if r > 0.3 else "low_correlation"
        if n_days < 30:
            reason = "insufficient_days"
        elif n_positive < 5:
            reason = "insufficient_positive_days"
        eligible = reason == "eligible"
        if eligible:
            eligible_stations.add(station)
        selection.append((station, year, n_days, n_positive, n_pairs, r, eligible, reason))

out = args.out
out.parent.mkdir(parents=True, exist_ok=True)
with TemporaryDirectory(prefix=f".{out.name}-", dir=out.parent) as temporary:
    staging = Path(temporary) / out.name
    staging.mkdir(mode=0o700)
    tables = {
        "daily.csv": (("id", "year", "date", "start_utc", "end_utc", "obs", "group", "flag"), daily),
        "pairs.csv": (
            ("id", "year", "start_utc", "end_utc", "obs", "group"),
            [
                (station, year, start.strftime("%Y-%m-%dT%H:%M:%SZ"),
                 end.strftime("%Y-%m-%dT%H:%M:%SZ"), value, group)
                for station, _, start, end, value, group in pairs
            ],
        ),
        "station_metadata.csv": (
            ("id", "location", "lat", "lon", "loc_column_5", "population_coverage",
             "silam_ix", "silam_iy", "concentration_unit"),
            [(station, *stations[station], "number/m3") for station in station_ids],
        ),
    }
    if args.reference is not None:
        tables["selection.csv"] = (
            ("id", "year", "n_days", "n_positive", "n_pairs", "r", "eligible", "reason"),
            selection,
        )
    for name, (columns, rows) in tables.items():
        with (staging / name).open("w", encoding="utf-8", newline="") as file:
            writer = csv.writer(file)
            writer.writerow(columns)
            writer.writerows(rows)
    with (staging / "stations.prn").open("w", encoding="utf-8") as file:
        for station in station_ids:
            lat, lon = stations[station][1:3]
            file.write(f"station = {station} {lat:.10g} {lon:.10g} 0 {station}\n")

    # The Fortran reader expects contiguous station blocks and end times in UTC.
    observation_sets = {"eval.ts": holdouts}
    if eligible_stations:
        observation_sets["assim.ts"] = eligible_stations
    for name, included in observation_sets.items():
        with (staging / name).open("w", encoding="utf-8") as file:
            for station, _, _, end, value, _ in pairs:
                if station in included:
                    stamp = f"{end.year} {end.month} {end.day} {end.hour}"
                    file.write(f"{station} POLLEN_BIRCH {stamp} 48 {value:.16g} 6\n")

    if not out.exists():
        staging.rename(out)
    else:
        if out.is_symlink() or not out.is_dir():
            raise SystemExit(f"{year}: invalid observation output directory {out}")
        ordered_files = [*tables, "stations.prn", *observation_sets]
        for name in ordered_files:
            target = out / name
            if target.is_symlink() or (target.exists() and target.read_bytes() != (
                staging / name
            ).read_bytes()):
                raise SystemExit(f"{year}: existing product differs: {target}")
        # Publish the assimilation series last, once the selection and inputs exist.
        for name in ordered_files:
            try:
                (out / name).hardlink_to(staging / name)
            except FileExistsError:
                if (out / name).read_bytes() != (staging / name).read_bytes():
                    raise SystemExit(f"{year}: concurrent output differs: {out / name}")

if args.reference is not None and not eligible_stations:
    raise SystemExit(f"{year}: no eligible assimilation station; see {out / 'selection.csv'}")

print(f"{year}: {len(stations)} stations, {len(daily)} station-days, {len(pairs)} pairs in {out}")
