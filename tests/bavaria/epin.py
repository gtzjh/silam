"""Check Bavarian ePIN observation windows and the fixed validation split."""

import argparse
import csv
import io
import os
import subprocess
import sys
from datetime import date, datetime, time, timedelta, timezone
from pathlib import Path
from tempfile import mkdtemp
from zipfile import ZipFile
from zoneinfo import ZoneInfo

import numpy as np
from netCDF4 import Dataset

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("acceptance", choices=("A7", "A8"))
args = parser.parse_args()
source = Path(os.environ["S"]).resolve()
assert Path.cwd().resolve() == source, f"Run from {source}"
implementation = source / "preprocessing/04_prepare_observations.py"
assert implementation.is_file(), f"Missing CLI: {implementation.relative_to(source)}"

run = Path(os.environ["R"])
checks = run / "checks" / args.acceptance
checks.mkdir(parents=True, exist_ok=True)
scenario = "a07_window" if args.acceptance == "A7" else "a08_holdout"
fixtures = Path(mkdtemp(prefix=f"{scenario}-", dir=checks))
print(f"{scenario}: {fixtures}", flush=True)

holdouts = {"DEBAMB", "DEMIND"}
candidates = (
    "DEALTO", "DEBIED", "DEFEUC", "DEGARM", "DEHOF",
    "DEMARK", "DEMUST", "DEOBER", "DEUFS", "DEVIEC",
)
stations = sorted(holdouts.union(candidates))
year = 2020
berlin = ZoneInfo("Europe/Berlin")
one_day = timedelta(days=1)
one_hour = timedelta(hours=1)
season_start = date(year, 3, 10)
days = [season_start + position * one_day for position in range(113)]
starts = [
    datetime.combine(day, time(), berlin).astimezone(timezone.utc) for day in days
]
dst = date(year, 3, 29)

# Give every station a distinct cell. Sampling the nearest centre would
# select a different longitude from SILAM's floor of its continuous index.
longitude = 8.525 + 0.05 * np.arange(120)
latitude = 47.025 + 0.05 * np.arange(80)
station_cells = {station: (10, ix + 10) for ix, station in enumerate(stations)}

if args.acceptance == "A7":
    daily_values = {
        station: [0, 10, None, 4, 2, 6]
        + [0] * 106 + [13] for station in stations
    }
    fixture_cases = ("windows",)
else:
    daily_values = {station: [0] * 113 for station in stations}
    for station in candidates:
        daily_values[station] = [1, 2, 3, 4, 5] + [0] * 25 + [None] * 83
    daily_values["DEALTO"][29] = None  # 29 valid days
    daily_values["DEBIED"][4] = 0  # four positive days
    daily_values["DEFEUC"] = [2, 2, 0, 0] + [1] * 26 + [None] * 83
    daily_values["DEMARK"] = [0.1] * 30 + [None] * 83  # constant observed pairs
    daily_values["DEMUST"] = [1, 2, 3, 4, 5, 6] + [None] * 107
    daily_values["DEOBER"] = [1] * 113
    daily_values["DEUFS"] = [1, 2] + [None, 3] * 28 + [None] * 55
    daily_values["DEVIEC"] = [None] * 113
    for station in holdouts:
        daily_values[station] = [1, 2, 3, 4, 5] + [0] * 108
    fixture_cases = ("original", "changed_holdout", "station_conflict", "record_conflict")

    reference = fixtures / "hourly"
    reference.mkdir()
    start_model = datetime(year, 3, 1, tzinfo=timezone.utc)
    with Dataset(reference / "EXP1_20200301.nc", "w") as grid:
        grid.title = "SILAM_output"
        for dimension, values, units in (
            ("time", 3600 * np.arange(2929), f"seconds since {year}-03-01 00:00:00"),
            ("lat", latitude, "degrees_north"),
            ("lon", longitude, "degrees_east"),
            ("height", [25, 100, 350, 1050, 2550, 5050], "m"),
        ):
            grid.createDimension(dimension, len(values))
            axis = grid.createVariable(dimension, "f8", (dimension,))
            axis.units = units
            axis[:] = values
        cnc = grid.createVariable(
            "cnc_POLLEN_BIRCH_m22", "f8", ("time", "height", "lat", "lon"),
            compression="zlib", chunksizes=(192, 1, 1, 1),
        )
        cnc.units = "number/m3"
        cnc.substance_name = "POLLEN_BIRCH"
        for station in candidates:
            iy, ix = station_cells[station]
            shape = np.full(2929, 999.0)
            pair_starts = [
                index for index in range(0, 112, 2)
                if dst not in days[index:index + 2]
                and None not in daily_values[station][index:index + 2]
            ]
            means = np.array([
                sum(daily_values[station][index:index + 2]) / 2
                for index in pair_starts
            ])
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
                predicted = 10 + target * centered + np.sqrt(1 - target**2) * orthogonal
            if station == "DEHOF":
                predicted[:] = 10
            for index, mean in zip(pair_starts, predicted, strict=True):
                hour = (starts[index] - start_model) // one_hour
                # Shift endpoints or sample any subinterval and r changes.
                shape[hour + 1:hour + 25] = mean - 0.25
                shape[hour + 25:hour + 49] = mean + 0.25
            cnc[:, 0, iy, ix] = shape
            cnc[:, 1, iy, ix] = 999

outputs = {}
for case in fixture_cases:
    raw = fixtures / case / "raw"
    concat = raw / "concat_data"
    concat.mkdir(parents=True)
    with (raw / "loc.csv").open("w", encoding="utf-8-sig", newline="") as loc:
        writer = csv.writer(loc)
        writer.writerow(("code", "location", "latitude", "longtitude", "latitude",
                         "population_coverage"))
        for station, (iy, ix) in station_cells.items():
            writer.writerow((station, station, latitude[iy] + 0.01,
                             longitude[ix] + 0.035, 777, 0.03))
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
                for day, start, value in zip(days, starts, daily_values[station], strict=True):
                    if case == "changed_holdout" and station in holdouts:
                        value = 1000 + 100 * value
                    merged.writerow((day.isoformat(), value, 123))
                    if value is None:
                        continue
                    start_seconds = int(start.timestamp())
                    end_seconds = start_seconds + 86400
                    writer.writerow((start_seconds, end_seconds, value))
                    if case == "record_conflict" and station == "DEALTO" and day == days[0]:
                        writer.writerow((start_seconds, end_seconds, value + 1))
            archive.writestr(f"spider_data/{station}_Betula.csv", original.getvalue())

    out = fixtures / case / "obs"
    command = [
        sys.executable, "-B", str(implementation), "--year", str(year),
        "--raw", str(raw), "--out", str(out),
    ]
    if args.acceptance == "A8":
        command += ["--reference", str(reference)]
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    (out.parent / "cli.log").write_text(
        result.stdout + result.stderr, encoding="utf-8"
    )
    if case in ("station_conflict", "record_conflict"):
        assert result.returncode != 0 and "DEALTO" in result.stderr, result
        assert not (out / "assim.ts").exists(), "Conflict published assimilation input"
        continue
    assert result.returncode == 0, result.stderr
    outputs[case] = out

    with (out / "daily.csv").open(encoding="utf-8", newline="") as file:
        daily = list(csv.DictReader(file))
    with (out / "pairs.csv").open(encoding="utf-8", newline="") as file:
        pairs = list(csv.DictReader(file))
    assert {row["id"] for row in daily} == set(stations)
    assert {row["group"] for row in daily if row["id"] in holdouts} == {"holdout"}
    assert {row["group"] for row in daily if row["id"] in candidates} == {"candidate"}
    assert all(
        datetime.fromisoformat(row["end_utc"]) - datetime.fromisoformat(row["start_utc"])
        == timedelta(hours=48) for row in pairs
    )
    assert all(
        not (datetime.fromisoformat(row["start_utc"]).astimezone(berlin).date()
             <= dst
             < datetime.fromisoformat(row["end_utc"]).astimezone(berlin).date())
        for row in pairs
    ), "DST pair was emitted"
    assert any(
        row["id"] == "DEBAMB" and row["date"] == dst.isoformat()
        and row["obs"] and "overlap" in row["flag"] for row in daily
    ), "Daily DST record or overlap flag is missing"
    eval_lines = [
        line.split() for line in (out / "eval.ts").read_text(encoding="utf-8").splitlines()
    ]
    assert {line[0] for line in eval_lines} == holdouts
    assert all(line[1] == "POLLEN_BIRCH" and line[6] == "48" and float(line[8]) == 6
               for line in eval_lines)
    keys = [(line[0], *(int(part) for part in line[2:6])) for line in eval_lines]
    assert keys == sorted(set(keys)), "Invalid station or time ordering"

    if args.acceptance == "A7":
        pair_means = [
            float(row["obs"]) for row in pairs if row["id"] == "DEALTO"
            and datetime.fromisoformat(row["start_utc"]).astimezone(berlin).date() < days[6]
        ]
        assert pair_means == [5, 4], pair_means
        assert any(row["id"] == "DEALTO" and row["date"] == days[0].isoformat()
                   and float(row["obs"]) == 0 for row in daily)
        assert any(row["date"] == f"{year}-06-30" and row["obs"] for row in daily)
        assert not (out / "assim.ts").exists()
        assert not (out / "selection.csv").exists()
    else:
        with (out / "selection.csv").open(encoding="utf-8", newline="") as file:
            selection = {row["id"]: row for row in csv.DictReader(file)}
        assert set(selection) == set(candidates), selection.keys()
        eligible = {station for station, row in selection.items()
                    if row["eligible"].lower() in {"1", "true"}}
        assert eligible == {"DEGARM"}, eligible
        assert int(selection["DEALTO"]["n_days"]) == 29
        assert int(selection["DEBIED"]["n_positive"]) == 4
        assert int(selection["DEGARM"]["n_days"]) == 30
        assert int(selection["DEGARM"]["n_positive"]) == 5
        assert abs(float(selection["DEFEUC"]["r"]) - 0.30) < 1e-10
        assert abs(float(selection["DEGARM"]["r"]) - 0.31) < 1e-10
        assert not selection["DEHOF"]["r"] and selection["DEHOF"]["reason"]
        assert not selection["DEMARK"]["r"] and selection["DEMARK"]["reason"]
        assert selection["DEUFS"]["n_pairs"] == "1" and not selection["DEUFS"]["r"]
        assim_lines = [
            line.split()
            for line in (out / "assim.ts").read_text(encoding="utf-8").splitlines()
        ]
        assert {line[0] for line in assim_lines} == eligible
        selected_pairs = [row for row in pairs if row["id"] in eligible]
        assert len(assim_lines) == int(selection["DEGARM"]["n_pairs"]) == len(selected_pairs)
        for line, pair in zip(assim_lines, selected_pairs, strict=True):
            assert len(line) == 9 and line[0] == pair["id"] and line[1] == "POLLEN_BIRCH"
            assert line[6] == "48" and float(line[7]) == float(pair["obs"])
            assert float(line[8]) == 6
            end = datetime(*map(int, line[2:6]), tzinfo=timezone.utc)
            assert end == datetime.fromisoformat(pair["end_utc"])

if args.acceptance == "A8":
    for name in ("assim.ts", "selection.csv"):
        assert (outputs["original"] / name).read_bytes() == (
            outputs["changed_holdout"] / name
        ).read_bytes(), f"Holdout change affected {name}"
    assert (outputs["original"] / "eval.ts").read_bytes() != (
        outputs["changed_holdout"] / "eval.ts"
    ).read_bytes()
else:
    for year, candidate_count, holdout_count in ((2020, 525, 105), (2021, 532, 106)):
        out = run / str(year) / "obs"
        for name in ("stations.prn", "daily.csv", "pairs.csv", "eval.ts"):
            assert (out / name).is_file(), f"BLOCKED: missing {out / name}"
        with (out / "pairs.csv").open(encoding="utf-8", newline="") as file:
            pairs = list(csv.DictReader(file))
        with (out / "daily.csv").open(encoding="utf-8", newline="") as file:
            daily = list(csv.DictReader(file))
        station_lines = [
            line.split() for line in (out / "stations.prn").read_text(
                encoding="utf-8"
            ).splitlines()
        ]
        assert sorted(line[2] for line in station_lines) == stations
        assert all(line[:2] == ["station", "="] and line[5:] == ["0", line[2]]
                   for line in station_lines)
        assert sum(row["group"] == "candidate" for row in pairs) == candidate_count
        assert sum(row["group"] == "holdout" for row in pairs) == holdout_count
        assert any(row["obs"] and float(row["obs"]) == 0 for row in daily)
        assert min(datetime.fromisoformat(row["start_utc"]) for row in pairs) == (
            datetime(year, 3, 9, 23, tzinfo=timezone.utc)
        )
        assert max(datetime.fromisoformat(row["end_utc"]) for row in pairs) == (
            datetime(year, 6, 29, 22, tzinfo=timezone.utc)
        )
        keys = [(row["id"], datetime.fromisoformat(row["end_utc"])) for row in pairs]
        assert keys == sorted(set(keys)), f"{year}: invalid station or time ordering"
        by_station_day = {(row["id"], row["date"]): row for row in daily}
        assert len(by_station_day) == len(daily), f"{year}: duplicate daily keys"
        dst_day = date(year, 3, 29 if year == 2020 else 28)
        last_end = {}
        for row in pairs:
            station = row["id"]
            assert station in stations and int(row["year"]) == year
            assert row["group"] == ("holdout" if station in holdouts else "candidate")
            start = datetime.fromisoformat(row["start_utc"])
            end = datetime.fromisoformat(row["end_utc"])
            start_day = start.astimezone(berlin).date()
            half = start_day + one_day
            day_offset = (start_day - date(year, 3, 10)).days
            assert 0 <= day_offset < 112 and day_offset % 2 == 0, row
            assert dst_day not in (start_day, half), row
            first = by_station_day[(station, start_day.isoformat())]
            second = by_station_day[(station, half.isoformat())]
            assert datetime.fromisoformat(first["start_utc"]) == start, row
            assert first["end_utc"] == second["start_utc"], row
            assert datetime.fromisoformat(second["end_utc"]) == end, row
            assert end - start == timedelta(hours=48), row
            assert abs(float(row["obs"]) - (float(first["obs"]) + float(second["obs"])) / 2) <= 1e-10, row
            assert last_end.get(station, start) <= start, row
            last_end[station] = end
        print(f"{year}: {candidate_count} candidate pairs, {holdout_count} holdout pairs")

print(f"PASS {args.acceptance}")
