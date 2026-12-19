"""Evaluate six Bavarian birch experiments."""  # pylint: disable=invalid-name
# pylint: enable=invalid-name

# The report uses standard Chinese punctuation.
# ruff: file-ignore[ambiguous-unicode-character-string]

import argparse
import csv
from datetime import date
from datetime import datetime
from datetime import timedelta
from datetime import timezone
import hashlib
import json
import math
from pathlib import Path
import re
import sys
from tempfile import mkdtemp
from zoneinfo import ZoneInfo

from netCDF4 import Dataset
from netCDF4 import num2date
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--runs", required=True, type=Path)
parser.add_argument("--out", required=True, type=Path)
args = parser.parse_args()
runs = args.runs.resolve()
out = args.out.resolve()
if out.exists() or out.is_symlink():
    parser.exit(1, f"Evaluation output already exists: {out}\n")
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
stations = holdouts | candidates
NX, NY = 120, 80
HOURS, DAYS = 2928, 113
OBS_COLUMNS = 9
BERLIN = ZoneInfo("Europe/Berlin")
MIN_CALIBRATION_DAYS = 30
DA_SEGMENTS = 2
TRAJECTORY_RAW_SENTINEL = 42.0
HOUR = timedelta(hours=1)
STEP = timedelta(minutes=15)
DAY = timedelta(days=1)
SHAPE = (NY, NX)
COORD_TOL = 2e-5
VALUE_TOL = 1e-6
SPECIES = "POLLEN_BIRCH"
LON = 8.525 + 0.05 * np.arange(NX)
LAT = 47.025 + 0.05 * np.arange(NY)
LEVELS = np.array([25, 100, 350, 1050, 2550, 5050])
AREA = np.broadcast_to(
    (
        2
        * 6378000**2
        * np.sin(np.deg2rad(0.05) / 2)
        * np.deg2rad(0.05)
        * np.cos(np.deg2rad(LAT))
    )[:, None],
    SHAPE,
)
CASE_FILES = (
    "case.ctrl",
    "source.ini",
    "output_config_pollen.ini",
    "run.log",
    "resources.log",
    "manifest.json",
    "SHA256SUMS",
    "g4-g5.json",
    "daily_pairs.csv",
    "station_spin.csv",
    "near_surface.nc",
    "spin.nc",
)
OBS_FILES = (
    "daily.csv",
    "station_metadata.csv",
    "selection.csv",
    "assim.ts",
    "eval.ts",
)
needed = [
    runs / "calibration" / name
    for name in ("station_ratios.csv", "bias_ratio.nc")
]
for year in years:
    annual = runs / str(year)
    needed.extend(annual / "obs" / name for name in OBS_FILES)
    needed.extend(
        annual / name for name in ("annual_scale.nc", "final_corr.nc")
    )
    for experiment in experiments:
        case = annual / experiment
        needed.extend(case / name for name in CASE_FILES)
        if not any((case / "hourly").glob("*.nc4")) and not any(
            (case / "hourly").glob("*.nc")
        ):
            parser.exit(
                1, f"BLOCKED {year} {experiment}: missing hourly output\n"
            )
for path in needed:
    if not path.is_file():
        parser.exit(1, f"BLOCKED missing required evidence: {path}\n")

metrics: list[dict[str, object]] = []
budgets: list[dict[str, object]] = []
emission_maps = np.empty(
    (len(years), len(experiments), *SHAPE), dtype=np.float64
)
input_hashes: dict[str, str] = {}
case_records: list[dict[str, object]] = []
spin_totals: dict[tuple[int, str, str], tuple[int, float, float]] = {}
source_coverage: dict[int, dict[str, object]] = {}
state_fraction: np.ndarray | None = None
state_hash = ""
MASS_NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?"
STAMP_REGEX = r"(\d{4}-\d{2}-\d{2} \d{2}:\d{2}):(\d+\.\d+)"
source_pattern = re.compile(
    rf"{SPECIES}\S*__src {STAMP_REGEX}\s+({MASS_NUMBER})"
)
scaled_source_pattern = re.compile(
    rf"{SPECIES}\S*__scaled_src {STAMP_REGEX}\s+({MASS_NUMBER})"
)
mass_pattern = re.compile(
    rf"=+ TOTAL MASS REPORT =+\s+Cloud time: {STAMP_REGEX}[^\n]*\n"
    rf"[^\n]*InAir[^\n]*\n\s*{SPECIES}\S* +([^\n]+)"
)
forward_pattern = re.compile(
    r"In run_dispersion, before loop forward(?P<before>.*?)"
    r"In run_dispersion, after loop forward(?P<after>.*?)"
    r"(?=In run_dispersion, before loop (?:forward|backward)|\Z)",
    re.DOTALL,
)
faces_pattern = {
    kind: re.compile(
        rf"=+ {kind} MASS REPORT =+\s+(.*?)\s+-+ END OF {kind} MASS REPORT",
        re.DOTALL,
    )
    for kind in ("INCOMING", "OUTGOING")
}
faces_row = re.compile(rf"^\s*{SPECIES}\S* +([^\n]+)$", re.MULTILINE)

for yi, year in enumerate(years):
    annual = runs / str(year)
    obs_dir = annual / "obs"
    start = datetime(year, 3, 1, tzinfo=timezone.utc)
    stop = datetime(year, 7, 1, tzinfo=timezone.utc)
    replay_start = datetime(year, 3, 9, 23, tzinfo=timezone.utc)
    prior_hourly = np.zeros(HOURS, dtype=np.float64)
    scaled_prior_hourly = np.zeros(HOURS, dtype=np.float64)
    with Dataset(annual / "annual_scale.nc") as nc:
        effective_scale = np.ma.filled(
            nc.variables["annual_scale_effective"][0], np.nan
        ).astype(np.float64)
        if (
            effective_scale.shape != SHAPE
            or not np.isfinite(effective_scale).all()
            or (effective_scale < 0).any()
        ):
            parser.exit(1, f"{year}: invalid annual emission scale\n")
    first = date(year, 3, 10)
    days = [(first + index * DAY).isoformat() for index in range(DAYS)]
    expected_days = {(station, day) for station in stations for day in days}
    with (obs_dir / "daily.csv").open(encoding="utf-8", newline="") as stream:
        observations = list(csv.DictReader(stream))
    originals = {(row["id"], row["date"]): row for row in observations}
    if set(originals) != expected_days or len(originals) != len(observations):
        parser.exit(
            1, f"{year}: incomplete or duplicate original station-days\n"
        )
    for (station, day), row in originals.items():
        group = "holdout" if station in holdouts else "candidate"
        if row["year"] != str(year) or row["group"] != group:
            parser.exit(
                1, f"{year} {station} {day}: original group or year mismatch\n"
            )
    with (obs_dir / "station_metadata.csv").open(
        encoding="utf-8", newline=""
    ) as stream:
        metadata_rows = list(csv.DictReader(stream))
    metadata = {row["id"]: row for row in metadata_rows}
    if metadata.keys() != stations or len(metadata_rows) != len(stations):
        parser.exit(1, f"{year}: invalid station metadata coverage\n")
    for station, row in metadata.items():
        ix, iy = int(row["silam_ix"]), int(row["silam_iy"])
        if (
            not 1 <= ix <= NX
            or not 1 <= iy <= NY
            or row["concentration_unit"] != "number/m3"
        ):
            parser.exit(
                1, f"{year} {station}: invalid station grid or units\n"
            )
    for name in ("daily.csv", "station_metadata.csv"):
        with (obs_dir / name).open("rb") as stream:
            input_hashes[str((obs_dir / name).relative_to(runs))] = (
                hashlib.file_digest(stream, "sha256").hexdigest()
            )
    with (obs_dir / "selection.csv").open(
        encoding="utf-8", newline=""
    ) as stream:
        selection = list(csv.DictReader(stream))
    selected = {
        row["id"] for row in selection if row["eligible"].lower() == "true"
    }
    if (
        {row["id"] for row in selection} != candidates
        or len(selection) != len(candidates)
        or not selected
        or any(
            row["year"] != str(year)
            or row["eligible"].lower() not in {"true", "false"}
            for row in selection
        )
    ):
        parser.exit(1, f"{year}: invalid or leaking assimilation selection\n")
    for name, ids in (("assim.ts", selected), ("eval.ts", holdouts)):
        rows = [
            line.split()
            for line in (obs_dir / name)
            .read_text(encoding="utf-8")
            .splitlines()
            if line.strip()
        ]
        if {row[0] for row in rows} != ids or any(
            len(row) != OBS_COLUMNS or row[1:3] != [SPECIES, str(year)]
            for row in rows
        ):
            parser.exit(1, f"{year}: station isolation violation in {name}\n")

    for ei, experiment in enumerate(experiments):
        case = annual / experiment
        label = f"{year}/{experiment}"
        run_manifest = json.loads(
            (case / "manifest.json").read_text(encoding="utf-8")
        )
        native_receipt = json.loads(
            (case / "g4-g5.json").read_text(encoding="utf-8")
        )
        required_run = {
            "status": "PASS",
            "model_exit": 0,
            "validator_exit": 0,
            "year": year,
            "experiment": experiment,
        }
        if (
            any(
                run_manifest.get(key) != val
                for key, val in required_run.items()
            )
            or native_receipt.get("status") != "PASS"
            or native_receipt.get("complete_hours") != HOURS
        ):
            parser.exit(
                1,
                f"BLOCKED {label}: missing successful G4/G5 and G7 evidence\n",
            )
        if not re.fullmatch(
            r"[0-9a-f]{40}", run_manifest.get("code_sha", "")
        ) or not re.fullmatch(
            r"[0-9a-f]{64}", run_manifest.get("binary_sha256", "")
        ):
            parser.exit(1, f"{label}: invalid model version or binary hash\n")
        native = (case / run_manifest["native_log"]).resolve()
        if not native.is_relative_to(case) or not native.is_file():
            parser.exit(1, f"{label}: missing or misplaced native log\n")
        hourly_files = sorted(
            [*(case / "hourly").glob("*.nc4"), *(case / "hourly").glob("*.nc")]
        )
        sealed_paths = {}
        for line in (
            (case / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
        ):
            match = re.fullmatch(r"([0-9a-f]{64}) [ *](.+)", line)
            if match is None:
                parser.exit(1, f"{label}: malformed G7 checksum row\n")
            path = (case / match[2]).resolve()
            if (
                not path.is_relative_to(case)
                or path in sealed_paths
                or not path.is_file()
            ):
                parser.exit(1, f"{label}: invalid G7 path {path}\n")
            with path.open("rb") as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
            if digest != match[1]:
                parser.exit(1, f"{label}: checksum mismatch for {path}\n")
            sealed_paths[path] = digest
            input_hashes[str(path.relative_to(runs))] = digest
        required_sealed = {
            case / name
            for name in (*CASE_FILES[:5], "manifest.json", "g4-g5.json")
        } | {native, *hourly_files}
        if not required_sealed <= sealed_paths.keys():
            parser.exit(
                1,
                f"{label}: unsealed original model outputs "
                f"{required_sealed - sealed_paths.keys()}\n",
            )
        if native_receipt.get("native_log_sha256") != sealed_paths[native]:
            parser.exit(
                1, f"{label}: budget receipt native log hash mismatch\n"
            )
        for name in ("daily.csv", "station_metadata.csv"):
            path = obs_dir / name
            digest = input_hashes[str(path.relative_to(runs))]
            if run_manifest.get("input_sha256", {}).get(str(path)) != digest:
                parser.exit(
                    1, f"{label}: frozen observation input changed ({name})\n"
                )
        control = (case / "case.ctrl").read_text(encoding="utf-8")
        if experiment == "EXP2":
            for key, filename in (("assim", "assim.ts"), ("eval", "eval.ts")):
                obs_matches = re.findall(
                    rf"(?m)^\s*obs_data_{key}\s*=\s*cnc number\s+([^\n]+)",
                    control,
                )
                if (
                    len(obs_matches) != 1
                    or Path(obs_matches[0].strip()).resolve()
                    != (obs_dir / filename).resolve()
                ):
                    parser.exit(
                        1, f"{label}: unexpected {key} observation input\n"
                    )
                input_path = obs_dir / filename
                with input_path.open("rb") as stream:
                    digest = hashlib.file_digest(stream, "sha256").hexdigest()
                if (
                    run_manifest.get("input_sha256", {}).get(str(input_path))
                    != digest
                ):
                    parser.exit(1, f"{label}: unverified frozen {filename}\n")
        source = (case / "source.ini").read_text(encoding="utf-8")
        masks = re.findall(
            r"(?m)^\s*supplementary_file\s*=\s*NETCDF:birch_mask\s+([^\n]+)",
            source,
        )
        if len(masks) != 1:
            parser.exit(1, f"{label}: expected one annual source mask\n")
        mask_path = Path(masks[0].strip()).resolve()
        if not mask_path.is_file():
            parser.exit(1, f"{label}: missing source mask {mask_path}\n")
        with mask_path.open("rb") as stream:
            mask_digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if (
            run_manifest.get("input_sha256", {}).get(str(mask_path))
            != mask_digest
        ):
            parser.exit(1, f"{label}: source mask differs from G7 input\n")
        input_hashes[str(mask_path)] = mask_digest
        if experiment == "EXP3":
            # Verify the final correction used by SILAM against G7.
            correction_path = annual / "final_corr.nc"
            correction_inputs = re.findall(
                r"(?m)^\s*supplementary_file\s*=\s*NETCDF:birch_corr\s+([^\n]+)",
                source,
            )
            with correction_path.open("rb") as stream:
                correction_hash = hashlib.file_digest(
                    stream, "sha256"
                ).hexdigest()
            if (
                len(correction_inputs) != 1
                or Path(correction_inputs[0].strip()).resolve()
                != correction_path
                or run_manifest.get("input_sha256", {}).get(
                    str(correction_path)
                )
                != correction_hash
            ):
                parser.exit(1, f"{label}: unverified final correction input\n")
        with Dataset(mask_path) as nc:
            if nc.year != year or nc.species != SPECIES:
                parser.exit(
                    1, f"{label}: source mask year or species mismatch\n"
                )
            for name, target in (("lat", LAT), ("lon", LON)):
                values = nc.variables[name][:]
                if values.shape != target.shape or not np.allclose(
                    values, target, atol=COORD_TOL, rtol=0
                ):
                    parser.exit(
                        1, f"{label}: source mask grid {name} mismatch\n"
                    )
            state = np.ma.filled(
                nc.variables["state_fraction"][0], np.nan
            ).astype(np.float64)
            birch = np.ma.filled(
                nc.variables["birch_fraction"][0], np.nan
            ).astype(np.float64)
            if (
                state.shape != SHAPE
                or birch.shape != SHAPE
                or any(
                    not np.isfinite(values).all()
                    or (values < 0).any()
                    or (values > 1).any()
                    for values in (state, birch)
                )
                or np.any(birch > state)
            ):
                parser.exit(
                    1, f"{label}: invalid annual source or state fraction\n"
                )
            if state_fraction is None:
                state_fraction = state
                state_hash = str(nc.state_sha256)
            if (
                not np.array_equal(state, state_fraction)
                or nc.state_sha256 != state_hash
            ):
                parser.exit(
                    1, f"{label}: state mask inconsistent across runs\n"
                )
            coverage = {
                "mask": str(mask_path),
                "sha256": mask_digest,
                "unknown_nodata_area_m2": float(nc.unknown_nodata_area_m2),
                "unknown_nodata_fraction_of_state": float(
                    nc.unknown_nodata_fraction_of_state
                ),
                "uncovered_state_area_m2": float(nc.uncovered_state_area_m2),
            }
            if source_coverage.setdefault(year, coverage) != coverage:
                parser.exit(
                    1,
                    f"{label}: annual source mask changed "
                    "across experiments\n",
                )

        with (case / "daily_pairs.csv").open(
            encoding="utf-8", newline=""
        ) as stream:
            pairs = list(csv.DictReader(stream))
        paired = {(row["id"], row["date"]): row for row in pairs}
        if set(paired) != expected_days or len(paired) != len(pairs):
            parser.exit(1, f"{label}: missing or duplicate station-days\n")
        by_station: dict[str, list[tuple[str, float, float]]] = {
            station: [] for station in stations
        }
        for (station, day), row in paired.items():
            original = originals[station, day]
            valid = bool(original["obs"].strip())
            if (
                row["year"] != str(year)
                or row["experiment"] != experiment
                or any(
                    row[name] != original[name]
                    for name in ("group", "start_utc", "end_utc", "flag")
                )
                or row["valid"].lower() != str(valid).lower()
            ):
                parser.exit(
                    1,
                    f"{label} {station} {day}: observation pairing "
                    "or group mismatch\n",
                )
            if not valid:
                if row["obs"].strip() or row["mdl"].strip():
                    parser.exit(
                        1,
                        f"{label} {station} {day}: non-paired "
                        "value on missing day\n",
                    )
                continue
            station_record = metadata[station]
            if any(
                row[name] != station_record[name]
                for name in ("silam_ix", "silam_iy", "concentration_unit")
            ) or not np.allclose(
                [float(row["lat"]), float(row["lon"])],
                [float(station_record["lat"]), float(station_record["lon"])],
                rtol=0,
                atol=VALUE_TOL,
            ):
                parser.exit(
                    1, f"{label} {station}: paired station location mismatch\n"
                )
            lower = datetime.fromisoformat(
                row["start_utc"].replace("Z", "+00:00")
            )
            upper = datetime.fromisoformat(
                row["end_utc"].replace("Z", "+00:00")
            )
            if (
                lower.utcoffset() != timedelta(0)
                or upper.utcoffset() != timedelta(0)
                or not start <= lower < upper <= stop
                or lower.astimezone(BERLIN).date().isoformat() != day
            ):
                parser.exit(1, f"{label} {station} {day}: invalid UTC pair\n")
            values = float(row["obs"]), float(row["mdl"])
            if (
                not np.isfinite(values).all()
                or min(values) < 0
                or not math.isclose(
                    values[0], float(original["obs"]), rel_tol=0, abs_tol=0
                )
            ):
                parser.exit(
                    1, f"{label} {station} {day}: invalid daily pair\n"
                )
            by_station[station].append((day, *values))
        with (case / "station_spin.csv").open(
            encoding="utf-8", newline=""
        ) as stream:
            spins = list(csv.DictReader(stream))
        spin_by_id = {row["id"]: row for row in spins}
        if len(spins) != len(stations) or spin_by_id.keys() != stations:
            parser.exit(1, f"{label}: incomplete or duplicate station SPIn\n")
        for station in sorted(stations):
            records = sorted(by_station[station])
            n = len(records)
            values = np.array(
                [(obs, mdl) for _, obs, mdl in records], dtype=np.float64
            ).reshape(-1, 2)
            obs, mdl = values.T
            totals = values.sum(axis=0)
            spin_totals[year, experiment, station] = (
                n,
                float(totals[0]),
                float(totals[1]),
            )
            spin = spin_by_id[station]
            group = "holdout" if station in holdouts else "candidate"
            expected_spin = {
                "year": str(year),
                "experiment": experiment,
                "group": group,
                "n_days": str(n),
            }
            totals_match = (
                np.allclose(
                    [float(spin["spin_obs"]), float(spin["spin_mdl"])],
                    totals,
                    rtol=VALUE_TOL,
                    atol=VALUE_TOL,
                )
                if n
                else not (spin["spin_obs"] or spin["spin_mdl"])
            )
            if (
                any(spin[key] != val for key, val in expected_spin.items())
                or not totals_match
            ):
                parser.exit(
                    1, f"{label} {station}: SPIn does not match daily pairs\n"
                )
            if station not in holdouts:
                continue
            r: float | str = "NA"
            if n > 1 and np.ptp(obs) > 0 and np.ptp(mdl) > 0:
                r = float(np.corrcoef(obs, mdl)[0, 1])
            season_dates: list[str] = []
            for series, total in zip((obs, mdl), totals, strict=True):
                if total > 0:
                    positions = np.searchsorted(
                        np.cumsum(series), [0.05 * total, 0.95 * total]
                    )
                    season_dates.extend(
                        records[index][0] for index in positions
                    )
                else:
                    season_dates.extend(("NA", "NA"))
            metrics.append(
                {
                    "year": year,
                    "experiment": experiment,
                    "id": station,
                    "n_days": n,
                    "missing_days": DAYS - n,
                    "bias": float((mdl - obs).mean()) if n else "NA",
                    "rmse": float(np.sqrt(np.mean((mdl - obs) ** 2)))
                    if n
                    else "NA",
                    "r": r,
                    "spin_obs": float(totals[0]) if n else "NA",
                    "spin_mdl": float(totals[1]) if n else "NA",
                    "obs_start": season_dates[0],
                    "obs_end": season_dates[1],
                    "mdl_start": season_dates[2],
                    "mdl_end": season_dates[3],
                }
            )
        with Dataset(case / "spin.nc") as nc:
            displayed_mask = nc.variables["bavaria_mask"][:]
            if not np.array_equal(displayed_mask, state > 0):
                parser.exit(
                    1,
                    f"{label}: SPIn map state mask differs "
                    "from source geometry\n",
                )

        # Hourly means use right endpoints; one initial snapshot.
        seen = set()
        initialization = 0
        flux_maps = np.zeros((3, *SHAPE), dtype=np.float64)
        grid_hourly = np.zeros(HOURS, dtype=np.float64)
        for path in hourly_files:
            with Dataset(path) as nc:
                variables = []
                for prefix, units, dims in (
                    ("emf", "number/m2s", ("time", "lat", "lon")),
                    ("dd", "number/m2/s", ("time", "lat", "lon")),
                    ("wd", "number/m2/s", ("time", "lat", "lon")),
                    ("cnc", "number/m3", ("time", "height", "lat", "lon")),
                ):
                    name = f"{prefix}_{SPECIES}_m22"
                    var = nc.variables[name]
                    if var.dimensions != dims or var.units != units:
                        parser.exit(
                            1,
                            f"{label} {path.name}: invalid {name} "
                            "grid or units\n",
                        )
                    variables.append(var)
                for name, expected in (
                    ("lat", LAT),
                    ("lon", LON),
                    ("height", LEVELS),
                ):
                    values = nc.variables[name][:]
                    if values.shape != expected.shape or not np.allclose(
                        values, expected, atol=COORD_TOL, rtol=0
                    ):
                        parser.exit(
                            1,
                            f"{label} {path.name}: {name} "
                            "coordinates differ\n",
                        )
                time = nc.variables["time"]
                stamps = num2date(
                    time[:],
                    time.units,
                    time.calendar,
                    only_use_cftime_datetimes=False,
                )
                for index, raw_stamp in enumerate(np.atleast_1d(stamps)):
                    stamp = raw_stamp.replace(tzinfo=timezone.utc)
                    offset = stamp - start
                    if (
                        offset % HOUR
                        or not start <= stamp <= stop
                        or stamp in seen
                    ):
                        parser.exit(
                            1,
                            f"{label} {path.name}: invalid or duplicate "
                            f"hour {stamp}\n",
                        )
                    seen.add(stamp)
                    if stamp == start:
                        initialization += 1
                        if np.ma.is_masked(variables[3][index]) or np.any(
                            variables[3][index] != 0
                        ):
                            parser.exit(
                                1,
                                f"{label}: nonzero or missing "
                                "initial concentration\n",
                            )
                        continue
                    fluxes = np.array(
                        [
                            np.ma.filled(var[index], np.nan)
                            for var in variables[:3]
                        ],
                        dtype=np.float64,
                    )
                    if (
                        not np.isfinite(fluxes).all()
                        or (fluxes < 0).any()
                        or np.any(fluxes[0][birch == 0] != 0)
                    ):
                        parser.exit(
                            1,
                            f"{label} {stamp}: missing/negative flux "
                            "or emission outside source\n",
                        )
                    flux_maps += fluxes * 3600
                    hour_index = offset // HOUR - 1
                    grid_hourly[hour_index] = np.sum(fluxes[0] * AREA) * 3600
                    if experiment == "EXP1":
                        prior_hourly[hour_index] = grid_hourly[hour_index]
                        scaled_prior_hourly[hour_index] = (
                            np.sum(fluxes[0] * AREA * effective_scale) * 3600
                            if stamp > replay_start
                            else prior_hourly[hour_index]
                        )
        if len(seen) != HOURS + 1 or initialization != 1:
            parser.exit(
                1,
                f"{label}: expected {HOURS} complete hours, "
                f"found {len(seen) - initialization}\n",
            )
        totals = np.sum(flux_maps * AREA, axis=(1, 2))
        emission_maps[yi, ei] = flux_maps[0]

        # Budget only the spin-up and selected replay of a 4D-VAR log.
        log = native.read_text(encoding="utf-8", errors="replace")
        segments = list(forward_pattern.finditer(log))
        if experiment == "EXP2":
            anchor = log.find("Will do final forecast")
            if anchor < 0 or log.count("Will do final forecast") != 1:
                parser.exit(
                    1, f"{label}: missing unique final replay marker\n"
                )
            segments = [
                match
                for match in segments
                if match.start() >= anchor or match is segments[0]
            ]
            if len(segments) != DA_SEGMENTS:
                parser.exit(
                    1, f"{label}: expected a spin-up and one final replay\n"
                )
        elif len(segments) != 1:
            parser.exit(1, f"{label}: expected a single forward trajectory\n")
        cursor = start
        cumulative = np.zeros(7)
        last_mass = np.zeros(7)
        face_totals = {kind: np.zeros(6) for kind in faces_pattern}
        last_faces = {kind: np.zeros(6) for kind in faces_pattern}
        native_hourly = np.zeros(HOURS, dtype=np.float64)
        raw_hourly = np.zeros(HOURS, dtype=np.float64)
        native_steps: set[datetime] = set()
        raw_steps: set[datetime] = set()
        raw_sentinel_total = 0.0
        raw_sentinel_hourly = np.zeros(HOURS, dtype=np.float64)
        trajectory = []
        for segment in segments:
            before, after = segment["before"], segment["after"]
            endpoints: list[datetime] = []
            masses = []
            for section in (before, after):
                match = mass_pattern.search(section)
                if match is None:
                    parser.exit(
                        1, f"{label}: missing segment endpoint mass report\n"
                    )
                endpoints.append(
                    datetime.fromisoformat(match[1]).replace(
                        tzinfo=timezone.utc
                    )
                    + timedelta(seconds=float(match[2]))
                )
                mass = np.fromstring(match[3], sep=" ")
                if (
                    mass.shape != (7,)
                    or not np.isfinite(mass).all()
                    or (mass < 0).any()
                ):
                    parser.exit(
                        1, f"{label}: missing/invalid mass budget term\n"
                    )
                masses.append(mass)
            lower, upper = endpoints[0], endpoints[1]
            initial, final = masses[0], masses[1]
            if (
                lower != cursor
                or not lower < upper <= stop
                or (upper - lower) % STEP
            ):
                parser.exit(
                    1,
                    f"{label}: disjoint or invalid trajectory "
                    f"segment {endpoints}\n",
                )
            if not math.isclose(
                initial[0], last_mass[0], rel_tol=VALUE_TOL, abs_tol=VALUE_TOL
            ) or (lower == start and initial.any()):
                parser.exit(
                    1,
                    f"{label}: unexpected initial pollen or "
                    "replay inventory discontinuity\n",
                )
            if (
                experiment == "EXP2"
                and lower == start
                and upper != replay_start
            ):
                parser.exit(
                    1, f"{label}: unexpected spin-up endpoint {upper}\n"
                )
            net = final - initial
            segment_injected = 0.0
            raw_injected_segment = 0.0
            pattern = (
                scaled_source_pattern
                if experiment == "EXP2"
                else source_pattern
            )
            streams = [
                (pattern, native_hourly, native_steps),
                (source_pattern, raw_hourly, raw_steps),
            ]
            for diagnostic, hourly_values, step_times in streams:
                segment_count = 0
                segment_total = 0.0
                for day_minute, seconds, grains in diagnostic.findall(before):
                    stamp = datetime.fromisoformat(day_minute).replace(
                        tzinfo=timezone.utc
                    ) + timedelta(seconds=float(seconds))
                    amount = float(grains)
                    valid_stamp = (
                        lower < stamp < upper
                        and not (stamp - lower - STEP / 2) % STEP
                        and stamp not in step_times
                    )
                    if (
                        not valid_stamp
                        or not math.isfinite(amount)
                        or amount < 0
                    ):
                        parser.exit(
                            1,
                            f"{label}: invalid or duplicate source "
                            f"step {stamp}\n",
                        )
                    step_times.add(stamp)
                    hour_index = (stamp - start) // HOUR
                    hourly_values[hour_index] += amount
                    if (
                        experiment == "EXP2"
                        and lower == replay_start
                        and hourly_values is raw_hourly
                    ):
                        if amount < TRAJECTORY_RAW_SENTINEL:
                            parser.exit(
                                1,
                                f"{label}: missing trajectory sentinel "
                                f"at {stamp}\n",
                            )
                        raw_sentinel_total += TRAJECTORY_RAW_SENTINEL
                        raw_sentinel_hourly[hour_index] += (
                            TRAJECTORY_RAW_SENTINEL
                        )
                    segment_total += amount
                    segment_count += 1
                if (
                    diagnostic is scaled_source_pattern
                    and segment_count != (upper - lower) // STEP
                ):
                    parser.exit(
                        1,
                        f"{label}: incomplete post-scale native "
                        "injection logs\n",
                    )
                if (
                    experiment == "EXP2"
                    and lower == replay_start
                    and hourly_values is raw_hourly
                    and segment_count != (upper - lower) // STEP
                ):
                    parser.exit(
                        1, f"{label}: incomplete raw replay source steps\n"
                    )
                if hourly_values is native_hourly:
                    segment_injected = segment_total
                else:
                    raw_injected_segment = segment_total
            segment_tol = max(1.0, 0.01 * segment_injected)
            for kind, column in (("INCOMING", 4), ("OUTGOING", 3)):
                match = faces_pattern[kind].search(after)
                if match is None:
                    parser.exit(
                        1, f"{label}: missing {kind} boundary budget\n"
                    )
                if "x>xMax" not in match[1] or "z>zMax" not in match[1]:
                    parser.exit(1, f"{label}: malformed {kind} face labels\n")
                rows = faces_row.findall(match[1])
                faces = (
                    np.fromstring(rows[0], sep=" ")
                    if len(rows) == 1
                    else np.array([])
                )
                if (
                    faces.shape != (6,)
                    or not np.isfinite(faces).all()
                    or (faces < 0).any()
                    or abs(faces.sum() - final[column]) > segment_tol
                ):
                    parser.exit(
                        1,
                        f"{label}: incomplete {kind} boundary mass balance\n",
                    )
                initial_faces = (
                    np.zeros(6) if initial[column] == 0 else last_faces[kind]
                )
                if abs(initial_faces.sum() - initial[column]) > segment_tol:
                    parser.exit(
                        1,
                        f"{label}: cannot trace initial {kind} "
                        "face inventory\n",
                    )
                face_totals[kind] += faces - initial_faces
                last_faces[kind] = faces
            segment_residual = (
                segment_injected + net[4] - net[[0, 1, 2, 3, 5]].sum()
            )
            if (
                abs(segment_residual) > segment_tol
                or net[4] != 0
                or (net[1:6] < 0).any()
            ):
                parser.exit(
                    1,
                    f"{label}: segment mass balance mismatch "
                    f"{segment_residual}\n",
                )
            cumulative += net
            trajectory.append(
                {
                    "start_utc": lower.isoformat(),
                    "end_utc": upper.isoformat(),
                    "initial": initial.tolist(),
                    "final": final.tolist(),
                    "injected": segment_injected,
                    "raw_injected": raw_injected_segment,
                    "source_diagnostic": "__scaled_src"
                    if experiment == "EXP2"
                    else "__src",
                    "residual": float(segment_residual),
                }
            )
            cursor, last_mass = upper, final
        if cursor != stop:
            parser.exit(
                1,
                f"{label}: native forward trajectory "
                "does not cover full season\n",
            )
        injected = float(native_hourly.sum())
        tolerance = max(1.0, 0.01 * injected)
        raw_native = float(raw_hourly.sum())
        raw_unscaled = raw_native - raw_sentinel_total
        raw_hour_difference: float | str = "NA"
        scaled_hour_difference: float | str = "NA"
        if experiment == "EXP2":
            if birch[0, 0] != 0:
                parser.exit(
                    1, f"{label}: trajectory sentinel source cell is active\n"
                )
            raw_tolerance = max(1.0, 0.01 * float(prior_hourly.sum()))
            if native_receipt.get(
                "trajectory_raw_sentinel_total"
            ) != raw_sentinel_total or any(
                not np.isclose(
                    native_receipt[key], expected, atol=raw_tolerance, rtol=0
                )
                for key, expected in (
                    ("raw_native_injected", raw_native),
                    ("raw_native_unscaled", raw_unscaled),
                )
            ):
                parser.exit(1, f"{label}: raw source receipt mismatch\n")
            raw_hour_difference = float(
                np.max(np.abs(raw_hourly - raw_sentinel_hourly - prior_hourly))
            )
            scaled_hour_difference = float(
                np.max(np.abs(native_hourly - scaled_prior_hourly))
            )
            if (
                max(
                    raw_hour_difference, abs(raw_unscaled - prior_hourly.sum())
                )
                > raw_tolerance
            ):
                parser.exit(1, f"{label}: raw source log differs from EXP1\n")
            if (
                max(
                    scaled_hour_difference,
                    abs(injected - scaled_prior_hourly.sum()),
                )
                > tolerance
            ):
                parser.exit(
                    1,
                    f"{label}: physical injection differs from scaled EXP1\n",
                )
        flux_differences = totals - np.array(
            [injected, cumulative[1], cumulative[2]]
        )
        sinks = cumulative[[0, 1, 2, 3, 5]].sum()
        native_residual = injected + cumulative[4] - sinks
        grid_residual = totals[0] + cumulative[4] - sinks
        max_hourly_delta = float(np.max(np.abs(grid_hourly - native_hourly)))
        if (
            max(
                abs(native_residual),
                abs(grid_residual),
                max_hourly_delta,
                np.max(np.abs(flux_differences)),
            )
            > tolerance
        ):
            parser.exit(
                1,
                f"{label}: grid/native G5 discrepancy. "
                f"Native {native_residual}, "
                f"grid {grid_residual}, flux {flux_differences}, "
                f"hour {max_hourly_delta}, limit {tolerance}\n",
            )
        if any(
            not np.isclose(
                native_receipt[name], expected, atol=tolerance, rtol=0
            )
            for name, expected in (
                ("native_injected", injected),
                ("grid_residual", grid_residual),
                ("native_residual", native_residual),
            )
        ):
            parser.exit(1, f"{label}: recomputed G5 disagrees with receipt\n")
        budget: dict[str, object] = {
            "year": year,
            "experiment": experiment,
            "complete_hours": HOURS,
            "emission": float(totals[0]),
            "native_injected": injected,
            "raw_native_injected": raw_native,
            "raw_native_unscaled": raw_unscaled,
            "trajectory_raw_sentinel_total": raw_sentinel_total,
            "max_raw_hourly_delta_from_exp1": raw_hour_difference,
            "max_scaled_hourly_delta_from_exp1": scaled_hour_difference,
            "dry_deposition": float(totals[1]),
            "wet_deposition": float(totals[2]),
            "delta_in_air": float(cumulative[0]),
            "delta_dry_dep": float(cumulative[1]),
            "delta_wet_dep": float(cumulative[2]),
            "outgoing": float(cumulative[3]),
            "incoming": float(cumulative[4]),
            "net_outgoing": float(cumulative[3] - cumulative[4]),
            "garbage": float(cumulative[5]),
            "residual": float(grid_residual),
            "native_residual": float(native_residual),
            "tolerance": tolerance,
            "emission_minus_native": float(flux_differences[0]),
            "dry_minus_native": float(flux_differences[1]),
            "wet_minus_native": float(flux_differences[2]),
            "max_hourly_emission_delta": max_hourly_delta,
        }
        for kind, array in face_totals.items():
            for face, amount in zip(
                ("west", "east", "south", "north", "bottom", "top"),
                array,
                strict=True,
            ):
                budget[f"{kind.lower()}_{face}"] = float(amount)
        budgets.append(budget)
        case_records.append(
            {
                "year": year,
                "experiment": experiment,
                "manifest": str((case / "manifest.json").relative_to(runs)),
                "native_log": str(native.relative_to(runs)),
                "native_log_sha256": sealed_paths[native],
                "code_sha": run_manifest["code_sha"],
                "binary_sha256": run_manifest["binary_sha256"],
                "trajectory": trajectory,
                "hourly_files": len(hourly_files),
            }
        )
        sys.stdout.write(
            f"{label}: paired SPIn and whole-domain budget verified\n"
        )

# Recompute calibration membership and pooled station ratios.
expected_ratios = {}
for station in sorted(candidates):
    included = [
        year
        for year in years
        if spin_totals[year, "EXP2", station][0] >= MIN_CALIBRATION_DAYS
    ]
    if included:
        total = np.sum(
            [spin_totals[year, "EXP2", station] for year in included], axis=0
        )
        if total[1] <= 0:
            parser.exit(1, f"{station}: calibration denominator is zero\n")
        expected_ratios[station] = (
            ",".join(map(str, included)),
            *total,
            total[2] / total[1],
        )
ratio_path = runs / "calibration/station_ratios.csv"
with ratio_path.open(encoding="utf-8", newline="") as stream:
    ratios = list(csv.DictReader(stream))
if {row["id"] for row in ratios} != expected_ratios.keys() or len(
    ratios
) != len(expected_ratios):
    parser.exit(
        1, "Calibration membership mismatch or validation station leakage\n"
    )
for row in ratios:
    expected_years, *expected_values = expected_ratios[row["id"]]
    values = [
        float(row[name])
        for name in ("n_days", "spin_obs", "spin_mdl", "ratio")
    ]
    if row["years"] != expected_years or not np.allclose(
        values,
        np.array(expected_values, dtype=float),
        rtol=VALUE_TOL,
        atol=VALUE_TOL,
    ):
        parser.exit(
            1, f"{row['id']}: calibration ratio differs from EXP2 pairs\n"
        )
with Dataset(runs / "calibration/bias_ratio.nc") as nc:
    if nc.source_experiment != "EXP2" or nc.source_years != "2020,2021":
        parser.exit(
            1, "Calibration field has an unexpected source experiment/year\n"
        )

    method = {
        "species": SPECIES,
        "kernel": "linear",
        "smoothing": 10,
        "degree": 0,
        "distance_crs": "EPSG:3035",
        "distance_units": "km",
    }
    if any(nc.getncattr(key) != value for key, value in method.items()):
        parser.exit(
            1, "Calibration interpolation parameters differ from plan\n"
        )
    ratio_sources = json.loads(nc.source_sha256_json)
    expected_sources = {"static/bayern.gpkg": state_hash}
    for year in years:
        for relative in (
            f"{year}/EXP2/station_spin.csv",
            f"{year}/obs/station_metadata.csv",
        ):
            with (runs / relative).open("rb") as stream:
                expected_sources[relative] = hashlib.file_digest(
                    stream, "sha256"
                ).hexdigest()
    if ratio_sources != expected_sources:
        parser.exit(
            1, "Calibration field does not trace to current EXP2 inputs\n"
        )
with (runs / "calibration/bias_ratio.nc").open("rb") as stream:
    ratio_digest = hashlib.file_digest(stream, "sha256").hexdigest()
for year in years:
    analysis_log_digest = next(
        record["native_log_sha256"]
        for record in case_records
        if record["year"] == year and record["experiment"] == "EXP2"
    )
    for filename in ("annual_scale.nc", "final_corr.nc"):
        with Dataset(runs / str(year) / filename) as nc:
            expected_correction = {
                "year": year,
                "species": SPECIES,
                "bias_ratio_sha256": ratio_digest,
                "mask_sha256": source_coverage[year]["sha256"],
                "analysis_log_sha256": analysis_log_digest,
            }
            if any(
                nc.getncattr(key) != value
                for key, value in expected_correction.items()
            ):
                parser.exit(1, f"{year}: invalid provenance for {filename}\n")

# Record consumed files, original manifests and check seals.
for path in needed:
    name = str(path.relative_to(runs))
    if name not in input_hashes:
        with path.open("rb") as stream:
            input_hashes[name] = hashlib.file_digest(
                stream, "sha256"
            ).hexdigest()
acceptance_records: dict[str, list[dict[str, str]]] = {}
for number in range(1, 18):
    directory = runs / "checks" / f"A{number}"
    check_paths = sorted(directory.rglob("SHA256SUMS"))
    if check_paths:
        acceptance_records[f"A{number}"] = []
        for path in check_paths:
            with path.open("rb") as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
            acceptance_records[f"A{number}"].append(
                {"path": str(path.relative_to(runs)), "sha256": digest}
            )

if state_fraction is None:
    parser.exit(1, "Missing independent geographical mask\n")
out.parent.mkdir(parents=True, exist_ok=True)
staging = Path(mkdtemp(prefix=f".{out.name}-", dir=out.parent))
for filename, table in (("metrics.csv", metrics), ("balance.csv", budgets)):
    with (staging / filename).open(
        "w", encoding="utf-8", newline=""
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=list(table[0]))
        writer.writeheader()
        writer.writerows(table)
with Dataset(staging / "emission_maps.nc", "w", format="NETCDF4") as nc:
    nc.title = "Seasonal pollen emission and absolute change from EXP1"
    nc.species = SPECIES
    nc.integration = (
        "March 1 00:00 UTC to July 1 00:00 UTC, 2928 complete hourly means"
    )
    nc.state_boundary_sha256 = state_hash
    nc.Conventions = "CF-1.10"
    for name, values, units in (
        ("year", years, "1"),
        ("experiment", experiments, "1"),
        ("lat", LAT, "degrees_north"),
        ("lon", LON, "degrees_east"),
    ):
        nc.createDimension(name, len(values))
        var = nc.createVariable(
            name, str if name == "experiment" else "f8", (name,)
        )
        var.units = units
        var[:] = np.array(
            values, dtype=object if name == "experiment" else float
        )
    for name, array, description in (
        (
            "emission",
            emission_maps,
            "Integral of hourly emission flux over the whole season",
        ),
        (
            "emission_change",
            emission_maps - emission_maps[:, :1],
            "Absolute change from the same year's EXP1",
        ),
    ):
        var = nc.createVariable(
            name, "f8", ("year", "experiment", "lat", "lon"), zlib=True
        )
        var.units = "number/m2"
        var.long_name = description
        var[:] = array
    for name, mask_array, units, description in (
        (
            "state_fraction",
            state_fraction,
            "1",
            "Bavarian state fraction of cell area",
        ),
        (
            "bavaria_mask",
            state_fraction > 0,
            "1",
            "State-intersecting display cells",
        ),
        ("cell_area", AREA, "m2", "SILAM whole rectangular cell area"),
    ):
        var = nc.createVariable(
            name, "i1" if name == "bavaria_mask" else "f8", ("lat", "lon")
        )
        var.units = units
        var.long_name = description
        var[:] = mask_array
summary = [
    "# 巴伐利亚桦树花粉三阶段独立评价",
    "",
    (
        "2020 和 2021 年各 EXP1、EXP2、EXP3 共六个算例，"
        "固定留出 DEBAMB、DEMIND。"
    ),
    (
        "主评价窗为柏林本地时间 3 月 10 日至 7 月 1 日，"
        "共 113 日，按原始观测时间边界配对。"
    ),
    (
        "有效零值保留，缺测天排除，三个实验用同一批日期。"
        "Bias 为模型减观测，RMSE 单位为粒/m³，"
        "SPIn 单位为粒·天/m³。"
    ),
    (
        "花粉季起止为配对日累计首次达到该系列总量的 "
        "5% 和 95% 的日期。零总量和未定义相关系数标为 NA。"
    ),
    "",
    (
        "| 年 | 实验 | 站点 | 有效日 | 缺日 | Bias | RMSE | r | "
        "观测 SPIn | 模型 SPIn | 观测季节 | 模型季节 |"
    ),
    (
        "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | "
        "---: | ---: | --- | --- |"
    ),
]
for row in metrics:
    values = [
        f"{value:.6g}" if isinstance(value, float) else str(value)
        for value in row.values()
    ]
    summary.append(
        "| "
        + " | ".join(
            [
                *values[:10],
                f"{values[10]} – {values[11]}",
                f"{values[12]} – {values[13]}",
            ]
        )
        + " |"
    )
summary.extend(
    [
        "",
        "### 对 EXP1 的评价变化",
        "",
        (
            "下表为 RMSE、绝对 Bias 和 SPIn 绝对误差相对于 EXP1 的变化。"
            "负值表示误差减少，正值表示误差增加。"
        ),
        "",
        "| 年 | 站点 | 实验 | ΔRMSE | Δ绝对 Bias | ΔSPIn 绝对误差 |",
        "| --- | --- | --- | ---: | ---: | ---: |",
    ]
)
for row in metrics:
    if row["experiment"] == "EXP1":
        continue
    base_row = next(
        item
        for item in metrics
        if item["experiment"] == "EXP1"
        and item["year"] == row["year"]
        and item["id"] == row["id"]
    )
    changes = ["NA"] * 3
    if row["n_days"]:
        rmse_delta = float(str(row["rmse"])) - float(str(base_row["rmse"]))
        bias_delta = abs(float(str(row["bias"]))) - abs(
            float(str(base_row["bias"]))
        )
        spin_error = abs(
            float(str(row["spin_mdl"])) - float(str(row["spin_obs"]))
        )
        base_spin_error = abs(
            float(str(base_row["spin_mdl"])) - float(str(base_row["spin_obs"]))
        )
        changes = [
            f"{value:.6g}"
            for value in (rmse_delta, bias_delta, spin_error - base_spin_error)
        ]
    summary.append(
        f"| {row['year']} | {row['id']} | {row['experiment']} | "
        + " | ".join(changes)
        + " |"
    )
summary.extend(
    [
        "",
        "## 排放与矩形区域数量收支",
        "",
        (
            "完整模拟期 3 月 1 日 00 UTC 至 7 月 1 日 00 UTC "
            "的 2928 个小时通量乘 3600 秒，排放图单位为粒/m²。"
        ),
        (
            "州界相交格掩膜独立保存。全矩形格面积用于收支，"
            "边界净流出包含六面出入流。各组通过 1% 累计原生注入量"
            "（最低 1 粒）的 G5 容差。"
        ),
        "",
        (
            "| 年 | 实验 | 注入量（粒） | 对 EXP1 的变化（粒） | "
            "净流出（粒） | 数值丢弃（粒） | 残差（粒） |"
        ),
        "| --- | --- | ---: | ---: | ---: | ---: | ---: |",
    ]
)
for row in budgets:
    base = next(
        item["emission"]
        for item in budgets
        if item["year"] == row["year"] and item["experiment"] == "EXP1"
    )
    delta = float(str(row["emission"])) - float(str(base))
    summary.append(
        f"| {row['year']} | {row['experiment']} | "
        f"{row['emission']:.6g} | {delta:.6g} | "
        f"{row['net_outgoing']:.6g} | {row['garbage']:.6g} | "
        f"{row['residual']:.6g} |"
    )
summary.extend(
    [
        "",
        "## 评价范围与限制",
        "",
        (
            "只计巴伐利亚州内源，矩形域外花粉输入为零。"
            "该场景忽略域外源对实际浓度的贡献。"
        ),
        (
            "年度线性控制、负值截零、L 曲线选择及两年共同的线性核 "
            "RBF 校正按实际模型与本实验约定执行。"
        ),
        (
            "两年校正只使用候选站的 EXP2 配对 SPIn。"
            "结论限于这两年、两站和本区域源设置。"
        ),
        (
            "缺测日可能影响季节起止及 SPIn 代表性。"
            "年度分类源图未确认的 NoData 面积如下。"
        ),
        "",
    ]
)
for year, coverage in source_coverage.items():
    fraction = float(str(coverage["unknown_nodata_fraction_of_state"]))
    summary.append(
        f"- {year} 年省略未知 NoData "
        f"{coverage['unknown_nodata_area_m2']:.6g} m²"
        f"（州面积 {100 * fraction:.6g}%），影像未覆盖州内面积 "
        f"{coverage['uncovered_state_area_m2']:.6g} m²。"
    )
summary.extend(
    [
        "",
        (
            "逐时通量、坐标、源图、配对和模型收支由本次评价核验。"
            "每组原有版本、二进制、日志、封存文件哈希与各验收记录索引"
            "见 manifest.json。项目完整复现状态由 A1–A17 独立验收记录确定。"
        ),
    ]
)
(staging / "summary.md").write_text(
    "\n".join(summary) + "\n", encoding="utf-8"
)
outputs = {}
for path in sorted(staging.iterdir()):
    with path.open("rb") as stream:
        outputs[path.name] = hashlib.file_digest(stream, "sha256").hexdigest()
with Path(__file__).open("rb") as stream:
    script_sha256 = hashlib.file_digest(stream, "sha256").hexdigest()
manifest = {
    "status": "PASS",
    "created_utc": datetime.now(timezone.utc).isoformat(),
    "command": sys.argv,
    "script_sha256": script_sha256,
    "cases": case_records,
    "source_coverage": source_coverage,
    "inputs": input_hashes,
    "outputs": outputs,
    "acceptance_record_indexes": acceptance_records,
    "integration_hours": HOURS,
    "evaluation_days": DAYS,
    "holdouts": sorted(holdouts),
    "calibration_stations": sorted(expected_ratios),
    "area_method": "6378000 m zonal chord x meridional arc",
    "balance_units": "number",
    "exp2_raw_sentinel": (
        "42 grains per final replay step, "
        "excluded only from pre-scale comparison"
    ),
    "exp2_physical_diagnostic": "__scaled_src",
    "concentration_units": "number/m3",
    "spin_units": "number day/m3",
    "recorded_missing_value": "NA",
}
(staging / "manifest.json").write_text(
    json.dumps(manifest, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
    encoding="utf-8",
)
if out.exists() or out.is_symlink():
    parser.exit(1, f"Concurrent evaluation output exists: {out}\n")
staging.rename(out)
sys.stdout.write(f"Evaluation complete: {out}\n")
