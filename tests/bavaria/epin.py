"""Check Bavarian ePIN observation windows and validation split."""

import argparse
import csv
from datetime import date
from datetime import datetime
from datetime import time
from datetime import timedelta
from datetime import timezone
import io
import math
import os
from pathlib import Path
import subprocess  # ruff: ignore[suspicious-subprocess-import]
import sys
from tempfile import mkdtemp
from zipfile import ZipFile
from zoneinfo import ZoneInfo

from netCDF4 import Dataset
import numpy as np

MODEL_FRAMES = 2929
HOURS_PER_DAY = 24
PAIR_LENGTH = timedelta(days=2)
LEGACY_TOLERANCE = 1e-10
ASSIM_FIELDS = 9

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("acceptance", choices=("A7", "A8"))
args = parser.parse_args()
source = Path(os.environ["S"]).resolve()
if Path.cwd().resolve() != source:
    message = f"Run from {source}"
    raise AssertionError(message)
implementation = source / "preprocessing/04_prepare_observations.py"
if not implementation.is_file():
    message = f"Missing CLI: {implementation.relative_to(source)}"
    raise AssertionError(message)

run = Path(os.environ["R"])
checks = run / "checks" / args.acceptance
checks.mkdir(parents=True, exist_ok=True)
SCENARIO = "a07_window" if args.acceptance == "A7" else "a08_holdout"
fixtures = Path(mkdtemp(prefix=f"{SCENARIO}-", dir=checks))
sys.stdout.write(f"{SCENARIO}: {fixtures}\n")
sys.stdout.flush()

holdouts = {"DEBAMB", "DEMIND"}
candidates = (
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
stations = sorted(holdouts.union(candidates))
year = 2020
berlin = ZoneInfo("Europe/Berlin")
one_day = timedelta(days=1)
one_hour = timedelta(hours=1)
season_start = date(year, 3, 10)
days = [season_start + position * one_day for position in range(113)]
starts = [
    datetime.combine(day, time(), berlin).astimezone(timezone.utc)
    for day in days
]
dst = date(year, 3, 29)

# SILAM floors continuous indices. The nearest centre would select
# a different longitude for each station.
longitude = 8.525 + 0.05 * np.arange(120)
latitude = 47.025 + 0.05 * np.arange(80)
station_cells = {station: (10, ix + 10) for ix, station in enumerate(stations)}
references: dict[str, Path] = {}
reference_errors: dict[str, tuple[str, str]] = {}
daily_values: dict[str, list[float | None]]
fixture_cases: tuple[str, ...]

if args.acceptance == "A7":
    daily_values = {
        station: [0.0, 10, None, 4, 2, 6] + [0.0] * 106 + [13.0]
        for station in stations
    }
    fixture_cases = ("windows",)
else:
    daily_values = {station: [0] * 113 for station in stations}
    for station in candidates:
        daily_values[station] = [1, 2, 3, 4, 5] + [0] * 25 + [None] * 83
    daily_values["DEALTO"][29] = None  # 29 valid days
    daily_values["DEBIED"][4] = 0  # four positive days
    daily_values["DEFEUC"] = [2, 2, 0, 0] + [1] * 26 + [None] * 83
    # Constant observed pairs.
    daily_values["DEMARK"] = [0.1] * 30 + [None] * 83
    daily_values["DEMUST"] = [1, 2, 3, 4, 5, 6] + [None] * 107
    daily_values["DEOBER"] = [1] * 113
    daily_values["DEUFS"] = [1.0, 2] + [None, 3.0] * 28 + [None] * 55
    daily_values["DEVIEC"] = [None] * 113
    for station in holdouts:
        daily_values[station][:] = [1, 2, 3, 4, 5] + [0] * 108

    start_model = datetime(year, 3, 1, tzinfo=timezone.utc)
    boundary = (season_start - start_model.date()).days * HOURS_PER_DAY
    boundary_label = (start_model + boundary * one_hour).isoformat(sep=" ")
    reference_errors = {
        "duplicate_hour": ("duplicate EXP1 hour ending", boundary_label),
        "missing_hour": ("missing EXP1 hour ending", boundary_label),
        "duplicate_initial": (
            "duplicate EXP1 initialization",
            start_model.isoformat(sep=" "),
        ),
    }
    fixture_cases = (
        "original",
        "legacy_nc",
        "changed_holdout",
        "station_conflict",
        "record_conflict",
        *reference_errors,
    )
    references = {
        case: fixtures / "hourly" / case
        for case in ("original", "legacy_nc", *reference_errors)
    }
    for reference in references.values():
        reference.mkdir(parents=True)

    station_series = {}
    for station in candidates:
        series = np.full(MODEL_FRAMES, 999.0)
        series[0] = 0
        pair_starts = [
            index
            for index in range(0, 112, 2)
            if dst not in days[index : index + 2]
            and None not in daily_values[station][index : index + 2]
        ]
        means = np.array(
            [
                sum(
                    value
                    for value in daily_values[station][index : index + 2]
                    if value is not None
                )
                / 2
                for index in pair_starts
            ]
        )
        predicted = means + 10
        if station == "DEFEUC":
            # Centered dot product 6, squared norms 2 and 200: r = 6/20.
            predicted[:] = 10
            predicted[:8] += [3, -3, 9, -9, 3, -3, 1, -1]
        if station == "DEGARM":
            target = 0.31
            centered = means - means.mean()
            centered /= np.linalg.norm(centered)
            orthogonal = np.arange(len(means), dtype=float)
            orthogonal -= orthogonal.mean()
            orthogonal -= np.dot(orthogonal, centered) * centered
            orthogonal /= np.linalg.norm(orthogonal)
            predicted = (
                10 + target * centered + np.sqrt(1 - target**2) * orthogonal
            )
        if station == "DEHOF":
            predicted[:] = 10
        for index, mean in zip(pair_starts, predicted, strict=True):
            hour = (starts[index] - start_model) // one_hour
            # Shift endpoints or sample any subinterval and r changes.
            series[hour + 1 : hour + 25] = mean - 0.25
            series[hour + 25 : hour + 49] = mean + 0.25
        station_series[station] = series

    # A9's native files put each midnight label in the new UTC day file.
    # Only the first file opens with an initialization snapshot.
    for first_hour in range(0, MODEL_FRAMES, HOURS_PER_DAY):
        epoch = start_model + first_hour * one_hour
        end_hour = min(first_hour + HOURS_PER_DAY, MODEL_FRAMES)
        path = references["original"] / f"EXP1_{epoch:%Y%m%d}.nc4"
        frames = np.arange(first_hour, end_hour)
        datasets = [(path, frames)]
        if first_hour == 0:
            datasets.append(
                (
                    references["legacy_nc"] / f"EXP1_{epoch:%Y%m%d}.nc",
                    np.arange(MODEL_FRAMES),
                )
            )
        faults = {
            "duplicate_hour": (
                boundary - HOURS_PER_DAY,
                np.arange(first_hour, end_hour + 1),
            ),
            "missing_hour": (boundary, frames[1:]),
            "duplicate_initial": (0, np.r_[0, frames]),
        }
        for case, (fault_hour, fault_frames) in faults.items():
            if first_hour == fault_hour:
                datasets.append((references[case] / path.name, fault_frames))

        for dataset, frames in datasets:
            native = dataset.suffix == ".nc4"
            with Dataset(dataset, "w", format="NETCDF4") as grid:
                grid.title = "SILAM_OUTPUT"
                for dimension, values, units in (
                    ("lat", latitude, "degrees_north"),
                    ("lon", longitude, "degrees_east"),
                    ("height", [25, 100, 350, 1050, 2550, 5050], "m"),
                ):
                    grid.createDimension(dimension, len(values))
                    axis = grid.createVariable(
                        dimension, "f4" if native else "f8", (dimension,)
                    )
                    axis.units = units
                    axis[:] = values
                grid.createDimension("time", None)
                clock = grid.createVariable("time", "i4", ("time",))
                clock.units = (
                    f"seconds since {start_model:%Y-%m-%d %H:%M:%S} UTC"
                )
                clock.calendar = "standard"
                clock[:] = 3600 * frames
                cnc = grid.createVariable(
                    "cnc_POLLEN_BIRCH_m22",
                    "f4" if native else "f8",
                    ("time", "height", "lat", "lon"),
                    compression="zlib",
                    chunksizes=(min(192, len(frames)), 1, 1, 1),
                )
                cnc.units = "number/m3"
                cnc.substance_name = "POLLEN_BIRCH"
                for station, series in station_series.items():
                    iy, ix = station_cells[station]
                    cnc[:, 0, iy, ix] = series[frames]
                    cnc[:, 1, iy, ix] = 999

        for case, (fault_hour, _) in faults.items():
            if first_hour != fault_hour:
                (references[case] / path.name).hardlink_to(path)

outputs = {}
for case in fixture_cases:
    raw = fixtures / case / "raw"
    concat = raw / "concat_data"
    concat.mkdir(parents=True)
    with (raw / "loc.csv").open("w", encoding="utf-8-sig", newline="") as loc:
        writer = csv.writer(loc)
        writer.writerow(
            (
                "code",
                "location",
                "latitude",
                "longtitude",
                "latitude",
                "population_coverage",
            )
        )
        for station, (iy, ix) in station_cells.items():
            writer.writerow(
                (
                    station,
                    station,
                    latitude[iy] + 0.01,
                    longitude[ix] + 0.035,
                    777,
                    0.03,
                )
            )
        writer.writerow(("DEBIED (Hirst)", "Hirst", 48.99, 11.99, 777, 0.03))
        if case == "station_conflict":
            writer.writerow(("DEALTO", "conflict", 48.99, 11.99, 777, 0.03))
    with ZipFile(raw / "spider_data.zip", "w") as archive:
        for station in stations:
            original = io.StringIO()
            writer = csv.writer(original)
            writer.writerow(("from", "to", "value"))
            with (concat / f"{station}.csv").open(
                "w", encoding="utf-8", newline=""
            ) as combined:
                merged = csv.writer(combined)
                merged.writerow(("date", "Betula", "Alnus"))
                for day, start, raw_value in zip(
                    days, starts, daily_values[station], strict=True
                ):
                    value = raw_value
                    if (
                        case == "changed_holdout"
                        and station in holdouts
                        and value is not None
                    ):
                        value = 1000 + 100 * value
                    merged.writerow((day.isoformat(), value, 123))
                    if value is None:
                        continue
                    start_seconds = int(start.timestamp())
                    end_seconds = start_seconds + 86400
                    writer.writerow((start_seconds, end_seconds, value))
                    if (
                        case == "record_conflict"
                        and station == "DEALTO"
                        and day == days[0]
                    ):
                        writer.writerow(
                            (start_seconds, end_seconds, value + 1)
                        )
            archive.writestr(
                f"spider_data/{station}_Betula.csv", original.getvalue()
            )

    out = fixtures / case / "obs"
    command = [
        sys.executable,
        "-B",
        str(implementation),
        "--year",
        str(year),
        "--raw",
        str(raw),
        "--out",
        str(out),
    ]
    if args.acceptance == "A8":
        command += [
            "--reference",
            str(references.get(case, references["original"])),
        ]
    # Invoke the repository CLI with arguments created by this test.
    result = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
        command, capture_output=True, text=True, check=False
    )
    (out.parent / "cli.log").write_text(
        result.stdout + result.stderr, encoding="utf-8"
    )
    if case in {"station_conflict", "record_conflict"}:
        if result.returncode == 0 or "DEALTO" not in result.stderr:
            raise AssertionError(case, result)
        if (out / "assim.ts").exists():
            message = f"{case} published assimilation input"
            raise AssertionError(message)
        continue
    if case in reference_errors:
        if result.returncode == 0 or any(
            fragment not in result.stderr
            for fragment in reference_errors[case]
        ):
            raise AssertionError(case, result)
        if out.exists():
            message = f"{case} published observation products"
            raise AssertionError(message)
        continue
    if result.returncode != 0:
        raise AssertionError(case, result.stderr)
    outputs[case] = out

    with (out / "daily.csv").open(encoding="utf-8", newline="") as file:
        daily = list(csv.DictReader(file))
    with (out / "pairs.csv").open(encoding="utf-8", newline="") as file:
        pairs = list(csv.DictReader(file))
    daily_ids = {row["id"] for row in daily}
    if daily_ids != set(stations):
        raise AssertionError(case, daily_ids)
    for group, members in (("holdout", holdouts), ("candidate", candidates)):
        labels = {row["group"] for row in daily if row["id"] in members}
        if labels != {group}:
            raise AssertionError(case, group, labels)
    for row in pairs:
        start = datetime.fromisoformat(row["start_utc"])
        end = datetime.fromisoformat(row["end_utc"])
        if end - start != PAIR_LENGTH:
            raise AssertionError(case, "Pair length", row)
        start_local = start.astimezone(berlin).date()
        end_local = end.astimezone(berlin).date()
        if start_local <= dst < end_local:
            raise AssertionError(case, "DST pair was emitted", row)
    if not any(
        row["id"] == "DEBAMB"
        and row["date"] == dst.isoformat()
        and row["obs"]
        and "overlap" in row["flag"]
        for row in daily
    ):
        raise AssertionError(case, "Daily DST record or flag missing")
    eval_lines = [
        line.split()
        for line in (out / "eval.ts").read_text(encoding="utf-8").splitlines()
    ]
    if {line[0] for line in eval_lines} != holdouts:
        raise AssertionError(case, "Evaluation station IDs")
    for line in eval_lines:
        if line[1] != "POLLEN_BIRCH" or line[6] != "48" or line[8] != "6":
            raise AssertionError(case, "Evaluation series format", line)
    eval_keys = [(line[0], *map(int, line[2:6])) for line in eval_lines]
    if eval_keys != sorted(set(eval_keys)):
        raise AssertionError(case, "Invalid station or time ordering")

    if args.acceptance == "A7":
        pair_means = [
            float(row["obs"])
            for row in pairs
            if row["id"] == "DEALTO"
            and datetime.fromisoformat(row["start_utc"])
            .astimezone(berlin)
            .date()
            < days[6]
        ]
        if pair_means != [5, 4]:
            raise AssertionError(case, "First pair means", pair_means)
        if not any(
            row["id"] == "DEALTO"
            and row["date"] == days[0].isoformat()
            and row["obs"]
            and not float(row["obs"])
            for row in daily
        ):
            raise AssertionError(case, "Missing valid zero observation")
        if not any(
            row["date"] == f"{year}-06-30" and row["obs"] for row in daily
        ):
            raise AssertionError(case, "Missing unpaired June 30 observation")
        if (out / "assim.ts").exists() or (out / "selection.csv").exists():
            raise AssertionError(case, "Screening products without reference")
    else:
        with (out / "selection.csv").open(
            encoding="utf-8", newline=""
        ) as file:
            selection = {row["id"]: row for row in csv.DictReader(file)}
        if set(selection) != set(candidates):
            raise AssertionError(case, "Candidate IDs", selection.keys())
        eligible = {
            station
            for station, row in selection.items()
            if row["eligible"].lower() in {"1", "true"}
        }
        if eligible != {"DEGARM"}:
            raise AssertionError(case, "Eligible stations", eligible)
        expected_counts = (
            ("DEALTO", "n_days", 29),
            ("DEBIED", "n_positive", 4),
            ("DEGARM", "n_days", 30),
            ("DEGARM", "n_positive", 5),
            ("DEUFS", "n_pairs", 1),
        )
        for station, column, count in expected_counts:
            if int(selection[station][column]) != count:
                raise AssertionError(case, column, count, selection[station])
        tolerance = LEGACY_TOLERANCE if case == "legacy_nc" else 1e-6
        for station, expected_r, atol in (
            ("DEFEUC", 0.30, LEGACY_TOLERANCE),
            ("DEGARM", 0.31, tolerance),
        ):
            actual_r = float(selection[station]["r"])
            if not math.isclose(actual_r, expected_r, rel_tol=0, abs_tol=atol):
                raise AssertionError(case, station, expected_r, actual_r)
        for station in ("DEHOF", "DEMARK", "DEUFS"):
            if selection[station]["r"] or not selection[station]["reason"]:
                raise AssertionError(case, "Undefined r", selection[station])
        assim_lines = [
            line.split()
            for line in (out / "assim.ts")
            .read_text(encoding="utf-8")
            .splitlines()
        ]
        if {line[0] for line in assim_lines} != eligible:
            raise AssertionError(case, "Assimilation station IDs")
        selected_pairs = [row for row in pairs if row["id"] in eligible]
        if not (
            len(assim_lines)
            == int(selection["DEGARM"]["n_pairs"])
            == len(selected_pairs)
        ):
            raise AssertionError(
                case, "Assimilation count", selection["DEGARM"]
            )
        for line, pair in zip(assim_lines, selected_pairs, strict=True):
            if len(line) != ASSIM_FIELDS or line[:2] != [
                pair["id"],
                "POLLEN_BIRCH",
            ]:
                raise AssertionError(case, "Assimilation series format", line)
            if (
                line[6] != "48"
                or line[8] != "6"
                or not math.isclose(
                    float(line[7]),
                    float(pair["obs"]),
                    rel_tol=0,
                    abs_tol=LEGACY_TOLERANCE,
                )
            ):
                raise AssertionError(case, "Assimilation values", line, pair)
            end_year, month, end_day, hour = map(int, line[2:6])
            end = datetime(end_year, month, end_day, hour, tzinfo=timezone.utc)
            if end != datetime.fromisoformat(pair["end_utc"]):
                raise AssertionError(
                    case, "Assimilation timestamp", line, pair
                )

if args.acceptance == "A8":
    for name in ("assim.ts", "eval.ts"):
        if (outputs["original"] / name).read_bytes() != (
            outputs["legacy_nc"] / name
        ).read_bytes():
            message = f"Native and legacy reference files disagreed on {name}"
            raise AssertionError(message)
    for name in ("assim.ts", "selection.csv"):
        if (outputs["original"] / name).read_bytes() != (
            outputs["changed_holdout"] / name
        ).read_bytes():
            message = f"Holdout change affected {name}"
            raise AssertionError(message)
    if (outputs["original"] / "eval.ts").read_bytes() == (
        outputs["changed_holdout"] / "eval.ts"
    ).read_bytes():
        message = "Holdout change did not affect eval.ts"
        raise AssertionError(message)
else:
    pair_counts = ((2020, 525, 105, 29), (2021, 532, 106, 28))
    for year, candidate_count, holdout_count, dst_date in pair_counts:
        out = run / str(year) / "obs"
        for name in ("stations.prn", "daily.csv", "pairs.csv", "eval.ts"):
            if not (out / name).is_file():
                message = f"BLOCKED: missing {out / name}"
                raise AssertionError(message)
        with (out / "pairs.csv").open(encoding="utf-8", newline="") as file:
            pairs = list(csv.DictReader(file))
        with (out / "daily.csv").open(encoding="utf-8", newline="") as file:
            daily = list(csv.DictReader(file))
        station_lines = [
            line.split()
            for line in (out / "stations.prn")
            .read_text(encoding="utf-8")
            .splitlines()
        ]
        if sorted(line[2] for line in station_lines) != stations:
            raise AssertionError(year, "Station list does not match fixed IDs")
        for line in station_lines:
            if line[:2] != ["station", "="] or line[5:] != ["0", line[2]]:
                raise AssertionError(year, "Station list format", line)
        for group, count in (
            ("candidate", candidate_count),
            ("holdout", holdout_count),
        ):
            actual_count = sum(row["group"] == group for row in pairs)
            if actual_count != count:
                raise AssertionError(year, group, actual_count, count)
        if not any(row["obs"] and not float(row["obs"]) for row in daily):
            raise AssertionError(year, "Missing valid zero observation")
        first_start = min(
            datetime.fromisoformat(row["start_utc"]) for row in pairs
        )
        last_stop = max(
            datetime.fromisoformat(row["end_utc"]) for row in pairs
        )
        if (first_start, last_stop) != (
            datetime(year, 3, 9, 23, tzinfo=timezone.utc),
            datetime(year, 6, 29, 22, tzinfo=timezone.utc),
        ):
            raise AssertionError(
                year, "Pair time coverage", first_start, last_stop
            )
        keys = [
            (row["id"], datetime.fromisoformat(row["end_utc"]))
            for row in pairs
        ]
        if keys != sorted(set(keys)):
            raise AssertionError(year, "Invalid station or time ordering")
        by_station_day = {(row["id"], row["date"]): row for row in daily}
        if len(by_station_day) != len(daily):
            raise AssertionError(year, "Duplicate daily keys")
        dst_day = date(year, 3, dst_date)
        last_end: dict[str, datetime] = {}
        for row in pairs:
            station = row["id"]
            group = "holdout" if station in holdouts else "candidate"
            if (
                station not in stations
                or int(row["year"]) != year
                or row["group"] != group
            ):
                raise AssertionError(
                    year, "Station, year or group mismatch", row
                )
            start = datetime.fromisoformat(row["start_utc"])
            end = datetime.fromisoformat(row["end_utc"])
            start_day = start.astimezone(berlin).date()
            half = start_day + one_day
            day_offset = (start_day - date(year, 3, 10)).days
            if day_offset not in range(0, 112, 2) or dst_day in {
                start_day,
                half,
            }:
                raise AssertionError(year, "Invalid calendar pair", row)
            first = by_station_day[station, start_day.isoformat()]
            second = by_station_day[station, half.isoformat()]
            if (
                datetime.fromisoformat(first["start_utc"]) != start
                or first["end_utc"] != second["start_utc"]
                or datetime.fromisoformat(second["end_utc"]) != end
                or end - start != PAIR_LENGTH
            ):
                raise AssertionError(year, "Noncontiguous pair", row)
            expected_mean = (float(first["obs"]) + float(second["obs"])) / 2
            if not math.isclose(
                float(row["obs"]),
                expected_mean,
                rel_tol=0,
                abs_tol=LEGACY_TOLERANCE,
            ):
                raise AssertionError(year, "Pair mean", expected_mean, row)
            if last_end.get(station, start) > start:
                raise AssertionError(year, "Overlapping pairs", row)
            last_end[station] = end
        sys.stdout.write(
            f"{year}: {candidate_count} candidate pairs, "
            f"{holdout_count} holdout pairs\n"
        )

sys.stdout.write(f"PASS {args.acceptance}\n")
