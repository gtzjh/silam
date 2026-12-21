"""A17: check six-case evaluation and the independent station split."""

# Fixed station IDs are independently checked by the test and CLI.
# pylint: disable=duplicate-code

import argparse
import csv
from datetime import date
from datetime import datetime
from datetime import timedelta
from datetime import timezone
import hashlib
import json
from operator import itemgetter
import os
from pathlib import Path
import subprocess  # ruff: ignore[suspicious-subprocess-import]
import sys
from tempfile import mkdtemp

from netCDF4 import Dataset
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("acceptance", choices=("A17",))
parser.parse_args()
source = Path(os.environ.get("S", Path.cwd())).resolve()
if source != Path.cwd().resolve():
    message = f"Run from {source}"
    raise AssertionError(message)
implementation = source / "evaluation/08_evaluate.py"
if not (implementation.is_file()):
    message = f"Missing CLI: {implementation}"
    raise AssertionError(message)
runs = Path(os.environ["R"]).resolve()
checks = runs / "checks/A17"
checks.mkdir(parents=True, exist_ok=True)
evidence = Path(mkdtemp(prefix="a17_groups-", dir=checks))
fixture = evidence / "runs"
fixture.mkdir()
years = (2020, 2021)
experiments = ("EXP1", "EXP2", "EXP3")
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
stations = sorted(holdouts | candidates)
lon = 8.525 + np.arange(120) * 0.05
lat = 47.025 + np.arange(80) * 0.05
area = (
    2
    * 6378000**2
    * np.sin(np.deg2rad(0.05) / 2)
    * np.deg2rad(0.05)
    * np.cos(np.deg2rad(lat))
)
HOURS = 2928
DAYS = 113
TOL = 1e-6
EXPECTED_METRICS = 12
EXPECTED_CASES = 6
PAIRED_DAYS = 2
FIRST_OBS = 8
RUNTIME_BANNER = "Serial version\n"
REPLAY_MARKER = "4DVAR: Will do final forecast\n"
# SILAM logs source lines from its compile-time Git diff before startup.
COMPILE_DIFF = (
    "Output of svn diff at source\n"
    "diff --git a/source/da_driver.silam.mod.f90 "
    "b/source/da_driver.silam.mod.f90\n"
    "+        call msg('assimilate returned with error, "
    "fallback to background'// &\n"
    "+        call da_msg('Will do final forecast')\n"
    "+        call da_msg('L-BFGS-B had an error')\n"
    "diff --git a/source/dispersion_supplementary.silam.mod.f90 "
    "b/source/dispersion_supplementary.silam.mod.f90\n"
    '+        call msg("In run_dispersion, before loop forward")\n'
    '+        call msg("In run_dispersion, after loop forward")\n'
)
state = np.zeros((80, 120))
state[0, 0] = 0.5
birch = state * 0.1
calibration = fixture / "calibration"
calibration.mkdir()
ratios = [
    [station, "2020,2021", 60, 60, 120, 2] for station in sorted(candidates)
]
ratio_columns = ("id", "years", "n_days", "spin_obs", "spin_mdl", "ratio")
ratio_path = calibration / "station_ratios.csv"
with ratio_path.open("w", encoding="utf-8", newline="") as stream:
    writer = csv.writer(stream)
    writer.writerow(ratio_columns)
    writer.writerows(ratios)
with Dataset(calibration / "bias_ratio.nc", "w") as nc:
    nc.createDimension("lat", 80)
    nc.createDimension("lon", 120)
    nc.createVariable("lat", "f8", ("lat",))[:] = lat
    nc.createVariable("lon", "f8", ("lon",))[:] = lon
    nc.createVariable("bias_ratio", "f4", ("lat", "lon"))[:] = 2
    nc.source_experiment = "EXP2"
    nc.source_years = "2020,2021"
    nc.species = "POLLEN_BIRCH"
    nc.kernel = "linear"
    nc.smoothing = 10
    nc.degree = 0
    nc.distance_crs = "EPSG:3035"
    nc.distance_units = "km"

for year in years:
    annual = fixture / str(year)
    obs_dir = annual / "obs"
    obs_dir.mkdir(parents=True)
    dates = [date(year, 3, 10) + timedelta(days=i) for i in range(DAYS)]
    start = datetime(year, 3, 1, tzinfo=timezone.utc)
    stop = start + timedelta(hours=HOURS)
    daily: list[tuple[str, int, str, str, str, int | None, str, str]] = []
    metadata = []
    selection = []
    assim = []
    evaluation = []
    for station in stations:
        group = "holdout" if station in holdouts else "candidate"
        metadata.append([station, lat[10], lon[10], 11, 11, "number/m3"])
        values = {
            "DEBAMB": [8, 22] + [None] * 111,
            "DEMIND": [0, 0] + [None] * 111
            if year == years[0]
            else [3, 3] + [None] * 111,
        }.get(station, [1] * 30 + [None] * 83)
        for day, obs_value in zip(dates, values, strict=True):
            # Keep all dates, including missing observations.
            lower = datetime.combine(day, datetime.min.time(), timezone.utc)
            lower -= timedelta(hours=1)
            upper = lower + timedelta(days=1)
            flag = "missing" if obs_value is None else "valid"
            daily.append(
                (
                    station,
                    year,
                    day.isoformat(),
                    lower.isoformat(),
                    upper.isoformat(),
                    obs_value,
                    group,
                    flag,
                )
            )
        record = f"{station} POLLEN_BIRCH {year} 3 11 23 48 1 6\n"
        if station in holdouts:
            evaluation.append(record)
        else:
            selection.append([station, year, 30, 30, 15, 1, True, "selected"])
            assim.append(record)
    for name, columns, rows in (
        (
            "daily.csv",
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
        (
            "station_metadata.csv",
            ("id", "lat", "lon", "silam_ix", "silam_iy", "concentration_unit"),
            metadata,
        ),
        (
            "selection.csv",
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
        ),
    ):
        with (obs_dir / name).open(
            "w", encoding="utf-8", newline=""
        ) as stream:
            writer = csv.writer(stream)
            writer.writerow(columns)
            writer.writerows(rows)
    (obs_dir / "assim.ts").write_text("".join(assim), encoding="utf-8")
    (obs_dir / "eval.ts").write_text("".join(evaluation), encoding="utf-8")
    mask_path = annual / "mask.nc"
    with Dataset(mask_path, "w") as nc:
        nc.year = year
        nc.species = "POLLEN_BIRCH"
        nc.state_sha256 = "a" * 64
        nc.unknown_nodata_fraction_of_state = 0.001
        nc.unknown_nodata_area_m2 = 1.0
        nc.uncovered_state_area_m2 = 0.0
        for name, coordinates in (("time", [0]), ("lat", lat), ("lon", lon)):
            nc.createDimension(name, len(coordinates))
            nc.createVariable(name, "f8", (name,))[:] = coordinates
        for name, data in (
            ("state_fraction", state),
            ("birch_fraction", birch),
        ):
            field = nc.createVariable(name, "f4", ("time", "lat", "lon"))
            field.units = "1"
            field[0] = data
    for name in ("annual_scale.nc", "final_corr.nc"):
        with Dataset(annual / name, "w") as nc:
            nc.year = year
            nc.createDimension("time", 1)
            nc.createDimension("lat", 80)
            nc.createDimension("lon", 120)
            if name == "annual_scale.nc":
                nc.createVariable(
                    "annual_scale_effective", "f4", ("time", "lat", "lon")
                )[:] = 2
    split = datetime(year, 3, 9, 23, tzinfo=timezone.utc)
    pulse_index = (split - start) // timedelta(hours=1) + 1
    for factor, experiment in zip((1, 2, 1), experiments, strict=True):
        case = annual / experiment
        hourly = case / "hourly"
        hourly.mkdir(parents=True)
        daily_pairs = []
        spins = {station: [0.0, 0.0, 0] for station in stations}
        for station, _, day_text, lo, hi, obs_value, group, flag in daily:
            valid = obs_value is not None
            mdl = None
            if obs_value is not None:
                mdl = 2 * obs_value
                if station == "DEBAMB":
                    mdl = 10 if obs_value == FIRST_OBS else 20
                spins[station][0] += obs_value
                spins[station][1] += mdl
                spins[station][2] += 1
            daily_pairs.append(
                [
                    year,
                    experiment,
                    station,
                    day_text,
                    group,
                    obs_value,
                    mdl,
                    valid,
                    lo,
                    hi,
                    flag,
                    lat[10],
                    lon[10],
                    11,
                    11,
                    "number/m3",
                ]
            )
        with (case / "daily_pairs.csv").open(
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
            writer.writerows(daily_pairs)
        with (case / "station_spin.csv").open(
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
            for station, (total_obs, total_mdl, count) in spins.items():
                group = "holdout" if station in holdouts else "candidate"
                writer.writerow(
                    (
                        year,
                        experiment,
                        station,
                        group,
                        count,
                        total_obs,
                        total_mdl,
                    )
                )
        for name in ("near_surface.nc", "spin.nc"):
            with Dataset(case / name, "w") as nc:
                nc.createDimension("lat", 80)
                nc.createDimension("lon", 120)
                nc.createVariable("lat", "f8", ("lat",))[:] = lat
                nc.createVariable("lon", "f8", ("lon",))[:] = lon
                nc.createVariable("bavaria_mask", "i1", ("lat", "lon"))[:] = (
                    state > 0
                )
        # One full season on the production grid with one active hour.
        # Dry deposition reaches a cell outside Bavaria.
        field_file = hourly / "synthetic.nc4"
        with Dataset(field_file, "w") as nc:
            nc.createDimension("time", HOURS + 1)
            nc.createDimension("lat", len(lat))
            nc.createDimension("lon", len(lon))
            nc.createDimension("height", 6)
            nc.createVariable("lat", "f8", ("lat",))[:] = lat
            nc.createVariable("lon", "f8", ("lon",))[:] = lon
            nc.createVariable("height", "f8", ("height",))[:] = [
                25,
                100,
                350,
                1050,
                2550,
                5050,
            ]
            time = nc.createVariable("time", "f8", ("time",))
            time.units = f"hours since {year}-03-01 00:00:00 UTC"
            time.calendar = "standard"
            time[:] = np.arange(HOURS + 1)
            cnc = nc.createVariable(
                "cnc_POLLEN_BIRCH_m22",
                "f4",
                ("time", "height", "lat", "lon"),
                zlib=True,
                chunksizes=(24, 1, 80, 120),
            )
            cnc.units = "number/m3"
            cnc[0] = 0
            for prefix, units in (
                ("emf", "number/m2s"),
                ("dd", "number/m2/s"),
                ("wd", "number/m2/s"),
            ):
                field = nc.createVariable(
                    f"{prefix}_POLLEN_BIRCH_m22",
                    "f4",
                    ("time", "lat", "lon"),
                    zlib=True,
                    chunksizes=(24, 80, 120),
                )
                field.units = units
                for first in range(0, HOURS + 1, 24):
                    field[first : first + 24] = 0
                if prefix == "emf":
                    field[pulse_index, 0, 0] = factor
                if prefix == "dd":
                    field[pulse_index, 0, 1] = factor / 4
        injected = factor * area[0] * 3600
        dry = injected / 4
        outgoing = injected / 8
        garbage = injected / 16
        inventory = injected - dry - outgoing - garbage
        # Four positive source steps. SILAM omits zero steps.
        source_rows = []
        for step in range(4):
            stamp = split + timedelta(seconds=450 + 900 * step)
            source_rows.append(
                f"POLLEN_BIRCH__src {stamp:%Y-%m-%d %H:%M:%S}.0 "
                f"{injected / (8 if experiment == 'EXP2' else 4):.16g}"
            )
        before = (
            "In run_dispersion, before loop forward\n"
            "========== TOTAL MASS REPORT ============\n"
            f"Cloud time: {start:%Y-%m-%d %H:%M:%S}.0, time step: 0\n"
            "InAir DryDep WetDep Outgoing Incoming Garbage Total\n"
            "POLLEN_BIRCH 0 0 0 0 0 0 0\n"
            "---------- END OF TOTAL MASS REPORT ----------\n"
        )
        after = (
            "In run_dispersion, after loop forward\n"
            "========== TOTAL MASS REPORT ============\n"
            f"Cloud time: {stop:%Y-%m-%d %H:%M:%S}.0, "
            "time step: 11712\n"
            "InAir DryDep WetDep Outgoing Incoming Garbage Total\n"
            f"POLLEN_BIRCH {inventory:.16g} {dry:.16g} 0 "
            f"{outgoing:.16g} 0 {garbage:.16g} {injected:.16g}\n"
            "---------- END OF TOTAL MASS REPORT ----------\n"
            "========== OUTGOING MASS REPORT ============\n"
            "x<xMin x>xMax y<yMin y>yMax z<zMin z>zMax\n"
            f"POLLEN_BIRCH 0 {outgoing:.16g} 0 0 0 0\n"
            "---------- END OF OUTGOING MASS REPORT ----------\n"
            "========== INCOMING MASS REPORT ============\n"
            "x<xMin x>xMax y<yMin y>yMax z<zMin z>zMax\n"
            "POLLEN_BIRCH 0 0 0 0 0 0\n"
            "---------- END OF INCOMING MASS REPORT ----------\n"
        )
        native = case / "native.log"
        native_text = before + "\n".join(source_rows) + "\n" + after
        if experiment == "EXP2":
            split_stamp = split.strftime("%Y-%m-%d %H:%M:%S")
            preheat_end = after.replace(
                stop.strftime("%Y-%m-%d %H:%M:%S"), split_stamp
            )
            preheat_end = preheat_end.replace(
                f"POLLEN_BIRCH {inventory:.16g} {dry:.16g} 0 "
                f"{outgoing:.16g} 0 {garbage:.16g} {injected:.16g}",
                "POLLEN_BIRCH 0 0 0 0 0 0 0",
            ).replace(
                f"POLLEN_BIRCH 0 {outgoing:.16g} 0 0 0 0",
                "POLLEN_BIRCH 0 0 0 0 0 0",
            )
            final_begin = before.replace(
                start.strftime("%Y-%m-%d %H:%M:%S"), split_stamp
            )
            # The physical source logger includes every step, even zero.
            preheat_scaled: list[str] = []
            replay_scaled: list[str] = []
            for step in range(HOURS * 4):
                stamp = start + timedelta(seconds=450 + 900 * step)
                amount = (
                    injected / 4
                    if split < stamp < split + timedelta(hours=1)
                    else 0
                )
                scaled_row = (
                    f"POLLEN_BIRCH__scaled_src "
                    f"{stamp:%Y-%m-%d %H:%M:%S}.0 {amount:.16g}\n"
                )
                (preheat_scaled if stamp < split else replay_scaled).append(
                    scaled_row
                )
            # Include a distinct intervening optimization trajectory.
            native_text = (
                before
                + "".join(preheat_scaled)
                + preheat_end
                + "Spin-up complete, Now:\n"
                + final_begin
                + source_rows[0]
                + "\n"
                + after
                + REPLAY_MARKER
                + final_begin
                + "\n".join(source_rows)
                + "\n"
                + "".join(replay_scaled)
                + after
            )
        header = (
            COMPILE_DIFF if experiment == "EXP2" else ""
        ) + RUNTIME_BANNER
        native.write_text(header + native_text, encoding="utf-8")
        (case / "run.log").write_text(
            header + "Log file: native.log\n", encoding="utf-8"
        )
        (case / "resources.log").write_text(
            "Exit status: 0\n", encoding="utf-8"
        )
        source_text = f"supplementary_file = NETCDF:birch_mask {mask_path}\n"
        if experiment == "EXP3":
            source_text += (
                f"supplementary_file = NETCDF:birch_corr "
                f"{annual / 'final_corr.nc'}\n"
            )
        (case / "source.ini").write_text(source_text, encoding="utf-8")
        control = "synthetic\n"
        if experiment == "EXP2":
            control += f"obs_data_assim = cnc number {obs_dir / 'assim.ts'}\n"
            control += f"obs_data_eval = cnc number {obs_dir / 'eval.ts'}\n"
        (case / "case.ctrl").write_text(control, encoding="utf-8")
        (case / "output_config_pollen.ini").write_text(
            "synthetic\n", encoding="utf-8"
        )
        input_sha256 = {}
        for path in (
            mask_path,
            obs_dir / "assim.ts",
            obs_dir / "eval.ts",
            obs_dir / "daily.csv",
            obs_dir / "station_metadata.csv",
        ):
            with path.open("rb") as stream:
                input_sha256[str(path)] = hashlib.file_digest(
                    stream, "sha256"
                ).hexdigest()
        with native.open("rb") as stream:
            native_digest = hashlib.file_digest(stream, "sha256").hexdigest()
        budget_receipt = case / "g4-g5.json"
        budget_receipt.write_text(
            json.dumps(
                {
                    "status": "PASS",
                    "complete_hours": HOURS,
                    "native_log_sha256": native_digest,
                    "native_injected": injected,
                    "raw_native_injected": injected / 2
                    if experiment == "EXP2"
                    else injected,
                    "raw_native_unscaled": injected / 2
                    if experiment == "EXP2"
                    else injected,
                    "trajectory_raw_sentinel_total": 0,
                    "native_residual": 0,
                    "grid_residual": 0,
                }
            )
            + "\n",
            encoding="utf-8",
        )
        (case / "manifest.json").write_text(
            json.dumps(
                {
                    "year": year,
                    "experiment": experiment,
                    "status": "PASS",
                    "model_exit": 0,
                    "validator_exit": 0,
                    "input_sha256": input_sha256,
                    "code_sha": "b" * 40,
                    "binary_sha256": "c" * 64,
                    "native_log": str(native),
                }
            )
            + "\n",
            encoding="utf-8",
        )
        # Seal the original simulation evidence.
        sealed = [
            case / name
            for name in (
                "case.ctrl",
                "source.ini",
                "run.log",
                "native.log",
                "resources.log",
                "manifest.json",
                "g4-g5.json",
                "output_config_pollen.ini",
            )
        ] + [field_file]
        with (case / "SHA256SUMS").open("w", encoding="utf-8") as stream:
            for path in sealed:
                with path.open("rb") as raw:
                    digest = hashlib.file_digest(raw, "sha256").hexdigest()
                stream.write(f"{digest}  {path.relative_to(case)}\n")

# The bias field names the EXP2 station products used for fitting.
ratio_sources = {"static/bayern.gpkg": "a" * 64}
for year in years:
    for relative in (
        f"{year}/EXP2/station_spin.csv",
        f"{year}/obs/station_metadata.csv",
    ):
        with (fixture / relative).open("rb") as stream:
            ratio_sources[relative] = hashlib.file_digest(
                stream, "sha256"
            ).hexdigest()
ratio_file = calibration / "bias_ratio.nc"
with Dataset(ratio_file, "a") as nc:
    nc.source_sha256_json = json.dumps(ratio_sources)
with ratio_file.open("rb") as stream:
    ratio_digest = hashlib.file_digest(stream, "sha256").hexdigest()
for year in years:
    annual = fixture / str(year)
    with (annual / "mask.nc").open("rb") as stream:
        mask_digest = hashlib.file_digest(stream, "sha256").hexdigest()
    with (annual / "EXP2/native.log").open("rb") as stream:
        analysis_digest = hashlib.file_digest(stream, "sha256").hexdigest()
    for filename in ("annual_scale.nc", "final_corr.nc"):
        with Dataset(annual / filename, "a") as nc:
            nc.species = "POLLEN_BIRCH"
            nc.bias_ratio_sha256 = ratio_digest
            nc.mask_sha256 = mask_digest
            nc.analysis_log_sha256 = analysis_digest
    # Seal the actual final correction hash used in synthetic EXP3.
    case = annual / "EXP3"
    case_manifest = case / "manifest.json"
    old_manifest = case_manifest.read_text(encoding="utf-8")
    case_data = json.loads(old_manifest)
    correction_path = annual / "final_corr.nc"
    with correction_path.open("rb") as stream:
        case_data["input_sha256"][str(correction_path)] = hashlib.file_digest(
            stream, "sha256"
        ).hexdigest()
    new_manifest = json.dumps(case_data) + "\n"
    case_manifest.write_text(new_manifest, encoding="utf-8")
    seal = case / "SHA256SUMS"
    sealed_text = seal.read_text(encoding="utf-8")
    seal.write_text(
        sealed_text.replace(
            hashlib.sha256(old_manifest.encode()).hexdigest(),
            hashlib.sha256(new_manifest.encode()).hexdigest(),
        ),
        encoding="utf-8",
    )

# Reject incomplete, contaminated or failed runtime evidence.
bad_case = fixture / "2021/EXP3"
runtime_faults = {
    "duplicate_banner": RUNTIME_BANNER,
    "duplicate_replay": REPLAY_MARKER,
    "fallback": "assimilate returned with error, fallback to background\n",
    "optimizer_error": "4DVAR: L-BFGS-B had an error\n",
    "trajectory_error": "Requested step is beyond the trajectory\n",
    "exact_failure": (
        "Exact V5 assimilation failed; stopping without background fallback\n"
    ),
}
native_log_actions = (
    "missing_balance",
    "missing_scaled_step",
    "missing_raw_injection",
    "legacy_raw_bias",
    "missing_banner",
    "missing_replay",
    *runtime_faults,
)
actions = (
    "complete",
    "missing_group",
    "leakage",
    *native_log_actions,
)
for action in actions:
    out = evidence / action
    if action == "missing_group":
        withheld = bad_case.with_name("withheld")
        bad_case.rename(withheld)
    elif action == "leakage":
        edited = fixture / "2020/obs/assim.ts"
        original = edited.read_text(encoding="utf-8")
        edited.write_text(
            original + "DEBAMB POLLEN_BIRCH 2020 3 11 23 48 1 6\n",
            encoding="utf-8",
        )
    elif action in native_log_actions:
        edited_case = (
            bad_case if action == "missing_balance" else fixture / "2020/EXP2"
        )
        edited = edited_case / "native.log"
        original = edited.read_text(encoding="utf-8")
        if action == "missing_balance":
            modified = original.split("========== INCOMING MASS REPORT")[0]
        elif action == "missing_scaled_step":
            missing_row = next(
                line
                for line in original.splitlines(keepends=True)
                if "__scaled_src" in line
            )
            modified = original.replace(missing_row, "", 1)
        elif action == "missing_raw_injection":
            pre_replay, marker, replay = original.partition(REPLAY_MARKER)
            missing_row = next(
                line
                for line in replay.splitlines(keepends=True)
                if "__src" in line
            )
            modified = pre_replay + marker + replay.replace(missing_row, "", 1)
        elif action == "missing_banner":
            modified = original.replace(RUNTIME_BANNER, "", 1)
        elif action == "missing_replay":
            modified = original.replace(REPLAY_MARKER, "", 1)
        elif action in runtime_faults:
            modified = original + runtime_faults[action]
        else:
            modified = original
        edited.write_text(modified, encoding="utf-8")
        # Reseal the log and receipt to reach the budget parser.
        seal = edited_case / "SHA256SUMS"
        saved_seal = seal.read_text(encoding="utf-8")
        old_digest = hashlib.sha256(original.encode()).hexdigest()
        with edited.open("rb") as stream:
            new_digest = hashlib.file_digest(stream, "sha256").hexdigest()
        receipt_path = edited_case / "g4-g5.json"
        original_receipt = receipt_path.read_text(encoding="utf-8")
        changed_receipt = original_receipt.replace(old_digest, new_digest)
        if action == "legacy_raw_bias":
            legacy_receipt = json.loads(changed_receipt)
            legacy_receipt["raw_native_injected"] += 42
            legacy_receipt["trajectory_raw_sentinel_total"] = 42
            changed_receipt = json.dumps(legacy_receipt) + "\n"
        receipt_path.write_text(changed_receipt, encoding="utf-8")
        seal.write_text(
            saved_seal.replace(old_digest, new_digest).replace(
                hashlib.sha256(original_receipt.encode()).hexdigest(),
                hashlib.sha256(changed_receipt.encode()).hexdigest(),
            ),
            encoding="utf-8",
        )
    call = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
        [
            sys.executable,
            "-B",
            str(implementation),
            "--runs",
            str(fixture),
            "--out",
            str(out),
        ],
        check=False,
        text=True,
        capture_output=True,
    )
    (evidence / f"{action}.log").write_text(
        call.stdout + call.stderr, encoding="utf-8"
    )
    if action == "missing_group":
        withheld.rename(bad_case)
    elif action == "leakage":
        edited.write_text(original, encoding="utf-8")
    elif action in native_log_actions:
        edited.write_text(original, encoding="utf-8")
        seal.write_text(saved_seal, encoding="utf-8")
        receipt_path.write_text(original_receipt, encoding="utf-8")
    if action == "complete":
        if not (call.returncode == 0):
            message = call.stdout + call.stderr
            raise AssertionError(message)
    else:
        if not (call.returncode != 0):
            message = f"Accepted {action}"
            raise AssertionError(message)
        expected_error = {
            "missing_group": "missing hourly output",
            "leakage": "station isolation violation",
            "missing_balance": "missing INCOMING boundary budget",
            "missing_scaled_step": (
                "incomplete post-scale native injection logs"
            ),
            "missing_raw_injection": "raw source receipt mismatch",
            "legacy_raw_bias": "legacy biased raw source receipt",
            "missing_banner": "missing unique native runtime banner",
            "duplicate_banner": "missing unique native runtime banner",
            "missing_replay": "missing unique final replay marker",
            "duplicate_replay": "missing unique final replay marker",
            "fallback": "native assimilation failure",
            "optimizer_error": "native assimilation failure",
            "trajectory_error": "native assimilation failure",
            "exact_failure": "native assimilation failure",
        }[action]
        if not (expected_error in call.stderr):
            message = call.stderr
            raise AssertionError(message)
        if out.exists():
            message = f"Published incomplete evaluation for {action}"
            raise AssertionError(message)

expected_keys = {
    (str(year), experiment, station)
    for year in years
    for experiment in experiments
    for station in holdouts
}
artifacts = {
    "metrics.csv",
    "emission_maps.nc",
    "balance.csv",
    "manifest.json",
    "summary.md",
}
for out in (evidence / "complete", runs / "evaluation"):
    if not (all((out / name).is_file() for name in artifacts)):
        message = f"BLOCKED A17: missing evaluation products in {out}"
        raise AssertionError(message)
    with (out / "metrics.csv").open(encoding="utf-8", newline="") as stream:
        metrics = list(csv.DictReader(stream))
    keys = [(row["year"], row["experiment"], row["id"]) for row in metrics]
    if not (len(keys) == len(set(keys)) == EXPECTED_METRICS):
        message = "Expected twelve unique station/year/experiment records"
        raise AssertionError(message)
    if not (set(keys) == expected_keys):
        message = "Incorrect set of held-out station records"
        raise AssertionError(message)
    with (out / "balance.csv").open(encoding="utf-8", newline="") as stream:
        balance_rows = list(csv.DictReader(stream))
    if not (
        len(balance_rows)
        == len({(row["year"], row["experiment"]) for row in balance_rows})
        == EXPECTED_CASES
    ):
        message = "Expected six unique seasonal budgets"
        raise AssertionError(message)
    for row in balance_rows:
        if (
            row["trajectory_raw_sentinel_total"] != "0"
            or row["raw_native_injected"] != row["raw_native_unscaled"]
        ):
            message = "Raw source contains a discarded trajectory offset"
            raise AssertionError(message)
        if not (abs(float(row["residual"])) <= float(row["tolerance"])):
            message = "Mass balance residual exceeds tolerance"
            raise AssertionError(message)
    with Dataset(out / "emission_maps.nc") as nc:
        values = nc.variables["emission"][:]
        if not (values.shape == (2, 3, 80, 120)):
            message = "A17 assertion failed: values.shape == (2, 3, 80, 120)"
            raise AssertionError(message)
        if not (nc.variables["emission"].units == "number/m2"):
            message = "Incorrect seasonal emission units"
            raise AssertionError(message)
        if not (
            np.allclose(
                nc.variables["emission_change"][:],
                values - values[:, :1],
                rtol=0,
                atol=TOL,
            )
        ):
            message = "Incorrect absolute emission change"
            raise AssertionError(message)
        if out == evidence / "complete":
            if not (
                np.allclose(
                    values[:, :, 0, 0], [3600, 7200, 3600], rtol=0, atol=TOL
                )
            ):
                message = "Seasonal flux integral mismatch"
                raise AssertionError(message)
            if not (nc.variables["bavaria_mask"][:].sum() == 1):
                message = "Independent display mask mismatch"
                raise AssertionError(message)
    manifest = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
    if not (len(manifest["cases"]) == EXPECTED_CASES):
        message = (
            "A17 assertion failed: len(manifest['cases']) == EXPECTED_CASES"
        )
        raise AssertionError(message)
    for name in artifacts - {"manifest.json"}:
        with (out / name).open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if not (manifest["outputs"][name] == digest):
            message = (
                "A17 assertion failed: manifest['outputs'][name] == digest"
            )
            raise AssertionError(message)
    if out == evidence / "complete":
        for row in metrics:
            if row["id"] == "DEBAMB":
                for column, expected in (
                    ("bias", 0),
                    ("rmse", 2),
                    ("r", 1),
                    ("spin_obs", 30),
                    ("spin_mdl", 30),
                ):
                    if not (abs(float(row[column]) - expected) <= TOL):
                        message = "Synthetic metric mismatch"
                        raise AssertionError(message)
                if not (row["obs_start"] == f"{row['year']}-03-10"):
                    message = "Incorrect observed season start"
                    raise AssertionError(message)
                if not (row["mdl_end"] == f"{row['year']}-03-11"):
                    message = "Incorrect modeled season end"
                    raise AssertionError(message)
            else:
                if row["r"] != "NA":
                    message = "Constant sequence correlation should be NA"
                    raise AssertionError(message)
                if row["year"] == str(years[0]) and (
                    row["obs_start"] != "NA" or row["mdl_end"] != "NA"
                ):
                    message = "Zero total season should be NA"
                    raise AssertionError(message)
                if (
                    row["year"] == str(years[1])
                    and row["obs_end"] != "2021-03-11"
                ):
                    message = "Nonzero constant sequence has defined season"
                    raise AssertionError(message)
        if not (
            all(
                int(row["n_days"]) == PAIRED_DAYS
                and int(row["missing_days"]) == DAYS - PAIRED_DAYS
                for row in metrics
            )
        ):
            message = "Incorrect valid or missing day count"
            raise AssertionError(message)
    actual_runs = fixture if out == evidence / "complete" else runs
    for row in metrics:
        case = actual_runs / row["year"] / row["experiment"]
        with (case / "daily_pairs.csv").open(
            encoding="utf-8", newline=""
        ) as stream:
            records = sorted(
                (
                    pair
                    for pair in csv.DictReader(stream)
                    if pair["id"] == row["id"]
                    and pair["valid"].lower() == "true"
                ),
                key=itemgetter("date"),
            )
        if int(row["n_days"]) != len(records) or int(
            row["missing_days"]
        ) != DAYS - len(records):
            message = f"{case} {row['id']}: inconsistent paired-day count"
            raise AssertionError(message)
        if not records:
            if any(
                row[key] != "NA"
                for key in ("bias", "rmse", "r", "spin_obs", "spin_mdl")
            ):
                message = f"{case} {row['id']}: undefined empty-season metrics"
                raise AssertionError(message)
            continue
        obs_values = np.array([float(pair["obs"]) for pair in records])
        mdl_values = np.array([float(pair["mdl"]) for pair in records])
        for key, expected in (
            ("bias", np.mean(mdl_values - obs_values)),
            ("rmse", np.sqrt(np.mean((mdl_values - obs_values) ** 2))),
            ("spin_obs", obs_values.sum()),
            ("spin_mdl", mdl_values.sum()),
        ):
            if not np.isclose(float(row[key]), expected, rtol=0, atol=TOL):
                message = (
                    f"{case} {row['id']}: independently "
                    f"recomputed {key} differs"
                )
                raise AssertionError(message)
        if len(records) > 1 and np.ptp(obs_values) and np.ptp(mdl_values):
            expected_r = np.corrcoef(obs_values, mdl_values)[0, 1]
            if not np.isclose(float(row["r"]), expected_r, rtol=0, atol=TOL):
                message = f"{case} {row['id']}: incorrect correlation"
                raise AssertionError(message)
        elif row["r"] != "NA":
            message = f"{case} {row['id']}: undefined correlation"
            raise AssertionError(message)
        for prefix, series in (("obs", obs_values), ("mdl", mdl_values)):
            total = series.sum()
            for suffix, threshold in (("start", 0.05), ("end", 0.95)):
                expected_date = "NA"
                if total > 0:
                    cumulative = 0.0
                    for pair, amount in zip(records, series, strict=True):
                        cumulative += amount
                        if cumulative >= threshold * total:
                            expected_date = pair["date"]
                            break
                if row[f"{prefix}_{suffix}"] != expected_date:
                    message = f"{case} {row['id']}: incorrect seasonal date"
                    raise AssertionError(message)
    with Dataset(out / "emission_maps.nc") as nc:
        areas = nc.variables["cell_area"][:]
        for row in balance_rows:
            yi = years.index(int(row["year"]))
            ei = experiments.index(row["experiment"])
            total = float(np.sum(nc.variables["emission"][yi, ei] * areas))
            if not np.isclose(
                total, float(row["emission"]), rtol=TOL, atol=TOL
            ):
                message = (
                    "Emission map integral does not match full-domain budget"
                )
                raise AssertionError(message)
            sinks = sum(
                float(row[key])
                for key in (
                    "delta_in_air",
                    "delta_dry_dep",
                    "delta_wet_dep",
                    "outgoing",
                    "garbage",
                )
            )
            residual = total + float(row["incoming"]) - sinks
            if abs(residual) > float(row["tolerance"]):
                message = (
                    "Independently recomputed mass budget exceeds tolerance"
                )
                raise AssertionError(message)
    if out == evidence / "complete":
        sys.stdout.write(f"A17 synthetic PASS: {evidence}\n")
        sys.stdout.flush()
sys.stdout.write(f"A17 PASS: {evidence}\n")
