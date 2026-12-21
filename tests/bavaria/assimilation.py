"""Check Bavarian birch observation weights and annual analyses."""

import argparse
from datetime import datetime
from datetime import timedelta
from datetime import timezone
import hashlib
from itertools import permutations
import json
import os
from pathlib import Path
import re
import shlex
import shutil
from string import Template
import subprocess  # ruff: ignore[suspicious-subprocess-import]
import sys
import tempfile

from netCDF4 import Dataset
from netCDF4 import num2date
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("acceptance", choices=("A11", "A13"))
args = parser.parse_args()
acceptance = args.acceptance
source = Path(os.environ["S"]).resolve()
runs = Path(os.environ["R"]).resolve()
if Path.cwd() != source:
    message = f"Run {acceptance} from S: {source}"
    raise AssertionError(message)

checks = runs / "checks" / acceptance
checks.mkdir(parents=True, exist_ok=True)
evidence = Path(tempfile.mkdtemp(prefix="assimilation-", dir=checks))
sys.stdout.write(f"{acceptance} evidence: {evidence}\n")
sys.stdout.flush()
manifest_path = evidence / "manifest.json"
result: dict[str, object] = {"acceptance": acceptance, "status": "BLOCKED"}
manifest_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

YEAR = 2020
SPECIES = "POLLEN_BIRCH"
NX, NY = 120, 80
DX, DY = 0.05, 0.05
EARTH_RADIUS = 6_378_000
G5_MASS_RTOL = 0.01
G5_MASS_ATOL = 1.0
lon = 8.525 + DX * np.arange(NX)
lat = 47.025 + DY * np.arange(NY)
UTC = timezone.utc
STEP = timedelta(minutes=15)
HOUR = timedelta(hours=1)
ABS_OBS_TOL = 0.01
REL_OBS_TOL = 0.001
GRAD_TOL = 0.01
COORD_TOL = 5e-6
ASSIM_HOURS = "2711 hr"
RHO_METRES = 100_000
OBS_SIGMA = 6.0
OBS_COLUMNS = 9
WINDOW_HOURS = 48
DUMP_COLUMNS = 10
COV_STDEV = 31.6227766
EPSILONS = (0.01, 0.005, 0.0025)
MIN_DIRECTION_SIGNAL = 1e-10
MIN_MATCHING_STEPS = 2
MIN_WEATHER_WINDOW_HOURS = 60
MIN_WEATHER_TRIALS = 2
NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?"
ASSIGNMENT = re.compile(r"(?m)^[ \t]*([\w]+)[ \t]*=[ \t]*([^!#\r\n]*)")
DA_BLOCK = re.compile(
    r"(?ms)^[ \t]*LIST\s*=\s*DATA_ASSIMILATION[ \t]*\n"
    r"(.*?)^[ \t]*END_LIST\s*=\s*DATA_ASSIMILATION[ \t]*\n\n?",
    re.IGNORECASE,
)
COST = re.compile(
    rf"Iter\s+(\d+):\s+\[obs\]\s*\+\s*\[b_emis\]\s*=\s*"
    rf"({NUMBER})\s*\+\s*({NUMBER})\s*=\s*({NUMBER})"
)
GRADIENT = re.compile(rf"\|\|grad\|\|\s*=\s*({NUMBER})")
FALLBACK = re.compile(
    r"fallback\s+to\s+background|reverting\s+to\s+background|"
    r"all assimilations failed|requested step is beyond the trajectory|"
    r"abnormal termination ABNO|L-BFGS-B had an error",
    re.IGNORECASE,
)
APPLIED = re.compile(r"Applying iteration\s*\((cost|L-curve)\):\s*(\d+)")
WRITTEN = re.compile(
    r"Analysis written to\s+([^\r\n]+\.grads)\s*$", re.MULTILINE
)
OBS_STATS = re.compile(
    rf"mdl_obs_values (ASSIM|EVAL) from model, nobs=\s*(\d+) *: min, max, mean"
    rf"\s+({NUMBER})\s+({NUMBER})\s+({NUMBER})"
)
LOG_FILE = re.compile(
    r"(?m)^[ \t]*(?:Log file|Keeping log file):[ \t]*([^\n]+)"
)
NATIVE_TIME = r"(\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{1,2}\.\d)"
MODEL_STEP = re.compile(
    rf"(?m)^Time in loop now:[ \t]*{NATIVE_TIME}[ \t]*, run to:[ \t]*"
    rf"{NATIVE_TIME}[ \t]*$"
)
WEATHER_BRACKET = re.compile(
    rf"(?m)^Exact V5 weather bracket at[ \t]*{NATIVE_TIME}[ \t]*:[ \t]*"
    rf"{NATIVE_TIME}[ \t]*to[ \t]*{NATIVE_TIME}[ \t]*$"
)
WEATHER_REWIND = re.compile(
    rf"(?m)^Exact V5 rewinding dynamic meteorological caches to[ \t]*"
    rf"{NATIVE_TIME}[ \t]*$"
)
WEATHER_REBUILT = re.compile(
    rf"(?m)^Exact V5 meteorological cache rebuilt through[ \t]*{NATIVE_TIME}"
    rf"[ \t]*, bracket:[ \t]*{NATIVE_TIME}[ \t]*to[ \t]*{NATIVE_TIME}[ \t]*$"
)
REPLAY_MARKER = re.compile(r"(?m)^4DVAR: Will do final forecast[ \t]*$")
LEVELS = np.array([25.0, 100.0, 350.0, 1050.0, 2550.0, 5050.0])
GROUND_LEVEL = LEVELS[0]
FIELD_UNITS = {
    "cnc": "number/m3",
    "emf": "number/m2s",
    "dd": "number/m2/s",
    "wd": "number/m2/s",
}
UNDEF = re.compile(rf"(?mi)^UNDEF\s+({NUMBER})\s*$")
SUBSTANCE = re.compile(rf"(?mi)^\s*substance_name\s*=\s*{SPECIES}\s*$")
EVAL_COST = re.compile(rf"\[obs_eval\]\s*=\s*({NUMBER})")
HOLDOUT = {"DEBAMB", "DEMIND"}
REPLAY_RTOL, REPLAY_ATOL = 1e-4, 1e-6

if acceptance == "A13":
    # Each example is read through the same checks as a production log.
    serial_banner = re.compile(r"(?m)^[ \t]*Serial version[ \t]*$")
    EXAMPLE_ANALYSIS = "analysis_da_2020-03-09_23_00_00_UTC.grads"
    EXAMPLE_LOG = (
        "Serial version\n"
        "DA: Analysis time: 2020-03-09 23:00:00\n"
        "DA: Iter   0: [obs] + [b_emis] = 12. + 0. = 12.\n"
        "DA: ||grad|| = 2.\n"
        "DA: Iter   1: [obs] + [b_emis] = 7. + 1. = 8.\n"
        "DA: ||grad|| = 0.1\n"
        "DA: Applying iteration (cost): 1\n"
        f"DA: Analysis written to {EXAMPLE_ANALYSIS}\n"
    )
    EXAMPLE_WEATHER = EXAMPLE_LOG.replace(
        "DA: Analysis time: 2020-03-09 23:00:00\n",
        "Analysis time:\n"
        "Analysis time:1800-01-01 00:00:0.0\n"
        "Analysis time:2020-03-01 00:00:0.0\n"
        "4DVAR: Analysis time: 2020-03-09 23:00:0.0\n"
        "Analysis time:2020-03-09 23:00:0.0\n",
    )
    # The binary includes its compile-time Git diff in the native log.
    EXAMPLE_DIFF = (
        "diff --git a/source/da_driver.silam.mod.f90 "
        "b/source/da_driver.silam.mod.f90\n"
        "+ call msg('assimilate returned with error, "
        "fallback to background')\n"
        "+ call msg('DA: Iter 0: [obs] + [b_emis] = 1. + 0. = 1.')\n"
        "+ call msg('DA: ||grad|| = 0.')\n"
        "+ call msg('DA: Applying iteration (cost): 2')\n"
    )
    fixtures = {
        "valid": (EXAMPLE_LOG, ""),
        "valid_with_diff": (EXAMPLE_DIFF + EXAMPLE_LOG, ""),
        "valid_with_weather": (EXAMPLE_DIFF + EXAMPLE_WEATHER, ""),
        "fallback": (
            EXAMPLE_LOG
            + "assimilate returned with error, fallback to background\n",
            "fallback",
        ),
        "fallback_with_diff": (
            EXAMPLE_DIFF
            + EXAMPLE_LOG
            + "assimilate returned with error, fallback to background\n",
            "fallback",
        ),
        "missing_banner": (
            EXAMPLE_LOG.removeprefix("Serial version\n"),
            "runtime banner",
        ),
        "duplicate_banner": (
            EXAMPLE_LOG + "Serial version\n",
            "runtime banner",
        ),
        "zero_gradient": (
            EXAMPLE_LOG.replace("||grad|| = 2.", "||grad|| = 0."),
            "gradient",
        ),
        "wrong_year": (EXAMPLE_LOG.replace("2020", "2021"), "year"),
        "wrong_analysis_year": (
            EXAMPLE_WEATHER.replace(
                "4DVAR: Analysis time: 2020", "4DVAR: Analysis time: 2021"
            ),
            "analysis time",
        ),
        "wrong_analysis_hour": (
            EXAMPLE_WEATHER.replace(
                "4DVAR: Analysis time: 2020-03-09 23:00:0.0",
                "4DVAR: Analysis time: 2020-03-09 22:00:0.0",
            ),
            "analysis time",
        ),
        "weather_only_analysis_time": (
            EXAMPLE_WEATHER.replace(
                "4DVAR: Analysis time: 2020-03-09 23:00:0.0\n", ""
            ),
            "analysis time",
        ),
        "duplicate_analysis_time": (
            EXAMPLE_WEATHER + "4DVAR: Analysis time: 2020-03-09 23:00:0.0\n",
            "analysis time",
        ),
        "missing_analysis": (EXAMPLE_LOG.rsplit("DA:", 1)[0], "analysis"),
    }
    for label, (content, _) in fixtures.items():
        (evidence / f"{label}.log").write_text(content, encoding="utf-8")

    simulated = {}
    archive: dict[str, object] = {}
    for label in (*fixtures, "2020", "2021"):
        synthetic = label in fixtures
        year = YEAR if synthetic else int(label)
        case = runs / str(year) / "EXP2"
        if synthetic:
            log_path = evidence / f"{label}.log"
        else:
            output_path = case / "run.log"
            if not output_path.is_file():
                message = f"BLOCKED A13 {year}: missing {output_path}"
                raise AssertionError(message)
            output = output_path.read_text(encoding="utf-8", errors="replace")
            stdout_banners = list(serial_banner.finditer(output))
            if len(stdout_banners) != 1:
                message = f"BLOCKED A13 {year}: missing unique stdout runtime"
                raise AssertionError(message)
            native = LOG_FILE.findall(output[stdout_banners[0].end() :])
            if len(native) != 1 or not (case / native[0].strip()).is_file():
                message = f"BLOCKED A13 {year}: missing unique native log"
                raise AssertionError(message)
            log_path = case / native[0].strip()

        log = log_path.read_text(encoding="utf-8", errors="replace")
        runtime_banners = list(serial_banner.finditer(log))
        # Only runtime lines are evidence of assimilation and replay.
        log = (
            log[runtime_banners[0].end() :]
            if len(runtime_banners) == 1
            else ""
        )
        applications = APPLIED.findall(log)
        analysis = WRITTEN.findall(log)
        analysis_times = re.findall(
            r"(?m)^(?:4DVAR|DA): Analysis time:[ \t]*([^\r\n]*)$", log
        )
        annual_cost_rows = COST.findall(log)
        evaluations = {
            int(iteration): (float(obs), float(background), float(total))
            for iteration, obs, background, total in annual_cost_rows
        }
        norms = [float(norm) for norm in GRADIENT.findall(log)]
        selected = int(applications[0][1]) if len(applications) == 1 else -1
        iterations_in_order = [
            int(row[0]) for row in annual_cost_rows
        ] == list(range(len(annual_cost_rows)))
        fault = ""
        if len(runtime_banners) != 1:
            fault = "runtime banner"
        elif FALLBACK.search(log):
            fault = "fallback"
        elif len(analysis) != 1 or len(applications) != 1:
            fault = "analysis"
        elif f"{year}-03-09" not in Path(analysis[0]).name:
            fault = "year"
        elif len(analysis_times) != 1 or not re.fullmatch(
            rf"{year}-03-09 23:00:0{{1,2}}(?:\.0)?", analysis_times[0].strip()
        ):
            fault = "analysis time"
        elif (
            len(norms) != len(evaluations)
            or not np.isfinite(norms).all()
            or not norms
            or norms[0] <= 0
        ):
            fault = "gradient"
        elif (
            not iterations_in_order
            or not 0 < selected < len(evaluations)
            or not np.isfinite(list(evaluations.values())).all()
        ) or evaluations[selected][2] >= evaluations[0][2]:
            fault = "cost"

        if synthetic:
            expected_fault = fixtures[label][1]
            if fault != expected_fault:
                message = (
                    f"A13 probe {label}: rejected for {fault!r},"
                    f" expected {expected_fault!r}"
                )
                raise AssertionError(message)
            simulated[label] = fault or "accepted"
            result["synthetic"] = simulated
            manifest_path.write_text(
                json.dumps(result, indent=2) + "\n", encoding="utf-8"
            )
            continue
        if fault:
            message = f"A13 {year}: rejected {fault} evidence in {log_path}"
            raise AssertionError(message)

        obs_path = runs / str(year) / "obs"
        counts = []
        for obs_file, holdout in (("assim.ts", False), ("eval.ts", True)):
            path = obs_path / obs_file
            if not path.is_file():
                message = f"BLOCKED A13 {year}: missing {path}"
                raise AssertionError(message)
            obs_lines = path.read_text(encoding="utf-8").splitlines()
            obs_rows = [line.split() for line in obs_lines if line.strip()]
            if not obs_rows or any(
                len(row) != OBS_COLUMNS
                or row[1:3] != [SPECIES, str(year)]
                or not np.isclose(float(row[6]), WINDOW_HOURS)
                or not np.isclose(float(row[8]), OBS_SIGMA)
                or (row[0] in HOLDOUT) != holdout
                for row in obs_rows
            ):
                message = f"A13 {year}: invalid observation file {path}"
                raise AssertionError(message)
            counts.append(len(obs_rows))
        logged_counts = [
            (purpose, int(count))
            for purpose, count, *_ in OBS_STATS.findall(log)
        ]
        expected_counts = [("ASSIM", counts[0]), ("EVAL", counts[1])]
        if logged_counts != expected_counts * len(evaluations):
            message = f"A13 {year}: observation counts differ from TS files"
            raise AssertionError(message)
        if (
            "Spin-up complete, Now:" not in log
            or "Will do final forecast" not in log
            or "Finalising files after data assimilation run" not in log
        ):
            message = f"A13 {year}: missing native spin-up/replay completion"
            raise AssertionError(message)

        analysis_file = Path(analysis[0])
        iteration_dir = case / "iteration"
        suffix = analysis_file.name.removeprefix("analysis_da_")
        selected_file = iteration_dir / (
            f"control_da_{suffix.removesuffix('.grads')}_{selected:02}.grads"
        )
        if analysis_file.parent != iteration_dir or list(
            iteration_dir.glob("analysis_da_*.grads")
        ) != [analysis_file]:
            message = f"A13 {year}: analysis missing or ambiguous"
            raise AssertionError(message)
        fields = []
        for prefix in (analysis_file, selected_file):
            control_file = prefix.with_suffix(".grads.ctl")
            super_file = prefix.with_suffix(".grads.super_ctl")
            if any(
                not path.is_file()
                for path in (prefix, control_file, super_file)
            ):
                message = (
                    f"BLOCKED A13 {year}: incomplete GrADS package {prefix}"
                )
                raise AssertionError(message)
            ctl = control_file.read_text(encoding="utf-8")
            metadata = super_file.read_text(encoding="utf-8")
            dims = re.findall(
                r"(?mi)^([XY])DEF\s+(\d+)\s+LINEAR\s+(\S+)\s+(\S+)", ctl
            )
            grid_definition = [
                (axis, int(size), float(origin), float(spacing))
                for axis, size, origin, spacing in dims
            ]
            grid_reference = [("X", NX, lon[0], DX), ("Y", NY, lat[0], DY)]
            if len(grid_definition) != len(grid_reference):
                message = f"A13 {year}: missing GrADS grid in {control_file}"
                raise AssertionError(message)
            for actual, reference_grid in zip(
                grid_definition, grid_reference, strict=True
            ):
                if actual[:2] != reference_grid[:2] or not np.allclose(
                    actual[2:], reference_grid[2:], atol=COORD_TOL, rtol=0
                ):
                    message = (
                        f"A13 {year}: GrADS grid mismatch in {control_file}"
                    )
                    raise AssertionError(message)
            if (
                not re.search(
                    rf"(?mi)^DSET\s+\^{re.escape(prefix.name)}\s*$", ctl
                )
                or not re.search(
                    r"(?mi)^TDEF\s+1\s+LINEAR\s+(?:23|23:00)Z09mar"
                    + str(year),
                    ctl,
                )
                or not re.search(r"(?mi)^VARS\s+1\s*$", ctl)
                or not re.search(r"(?mi)^OPTIONS\s+LITTLE_ENDIAN\s*$", ctl)
            ):
                message = f"A13 {year}: invalid GrADS control {control_file}"
                raise AssertionError(message)
            if not re.search(
                r"(?mi)^\s*quantity_short_name\s*=\s*ems_scale\b", metadata
            ) or not SUBSTANCE.search(metadata):
                message = (
                    f"A13 {year}: inconsistent GrADS field metadata {prefix}"
                )
                raise AssertionError(message)
            raw = np.fromfile(prefix, dtype="<f4")
            undef = UNDEF.search(ctl)
            if (
                raw.size != NY * NX
                or not np.isfinite(raw).all()
                or undef is None
                or np.any(np.isclose(raw, float(undef[1]), rtol=1e-6, atol=0))
            ):
                message = (
                    f"A13 {year}: invalid two-dimensional scaling {prefix}"
                )
                raise AssertionError(message)
            fields.append(raw.reshape(NY, NX))
        if not np.array_equal(fields[0], fields[1]) or np.all(fields[0] == 1):
            message = (
                f"A13 {year}: analysis differs from selected or is background"
            )
            raise AssertionError(message)
        physical_scale = np.maximum(fields[0], 0)

        start = datetime(year, 3, 1, tzinfo=UTC)
        analysis_start = datetime(year, 3, 9, 23, tzinfo=UTC)
        end = datetime(year, 7, 1, tzinfo=UTC)
        total_hours = (end - start) // HOUR
        seen_hours: dict[str, set[datetime]] = {
            experiment: set() for experiment in ("EXP1", "EXP2")
        }
        files: dict[str, dict[str, Path]] = {}
        for experiment in seen_hours:
            hourly = runs / str(year) / experiment / "hourly"
            indexed = {}
            for path in sorted(hourly.glob("*.nc4")):
                suffix_date = path.stem.rsplit("_", 1)[-1]
                if suffix_date in indexed:
                    message = f"A13 {year}: duplicate date in {hourly}"
                    raise AssertionError(message)
                indexed[suffix_date] = path
            files[experiment] = indexed
        if not files["EXP1"] or files["EXP1"].keys() != files["EXP2"].keys():
            message = f"BLOCKED A13 {year}: incomplete paired hourly files"
            raise AssertionError(message)
        maximum_difference = 0.0
        active_changed = False
        replay_peak = 0.0
        preheat_hashes = {}
        for date in sorted(files["EXP1"]):
            by_experiment = {}
            for experiment, hours in seen_hours.items():
                path = files[experiment][date]
                with Dataset(path) as nc:
                    for axis, expected in (("lon", lon), ("lat", lat)):
                        if not np.allclose(
                            nc.variables[axis][:],
                            expected,
                            rtol=0,
                            atol=COORD_TOL,
                        ):
                            message = (
                                f"A13 {year}: misaligned {axis} in {path}"
                            )
                            raise AssertionError(message)
                    time = nc.variables["time"]
                    times = num2date(
                        time[:],
                        time.units,
                        time.calendar,
                        only_use_cftime_datetimes=False,
                    )
                    variables = {}
                    for prefix_name, units in FIELD_UNITS.items():
                        names = [
                            name
                            for name in nc.variables
                            if name.startswith(f"{prefix_name}_{SPECIES}_m22")
                        ]
                        if len(names) != 1:
                            message = (
                                f"A13 {year}: missing {prefix_name} in {path}"
                            )
                            raise AssertionError(message)
                        variable = nc.variables[names[0]]
                        shape = (
                            (LEVELS.size, NY, NX)
                            if prefix_name == "cnc"
                            else (NY, NX)
                        )
                        if (
                            variable.units != units
                            or variable.shape[1:] != shape
                        ):
                            message = (
                                f"A13 {year}: invalid {prefix_name} in {path}"
                            )
                            raise AssertionError(message)
                        variables[prefix_name] = variable
                    z_name = variables["cnc"].dimensions[1]
                    if not np.allclose(
                        nc.variables[z_name][:], LEVELS, rtol=0, atol=COORD_TOL
                    ):
                        message = (
                            f"A13 {year}: invalid layer heights in {path}"
                        )
                        raise AssertionError(message)
                    collection = {}
                    for index, raw_stamp in enumerate(np.atleast_1d(times)):
                        stamp = raw_stamp.replace(tzinfo=UTC)
                        if stamp == start:
                            continue
                        if (
                            not start < stamp <= end
                            or (stamp - start) % HOUR
                            or stamp in hours
                        ):
                            message = (
                                f"A13 {year}: bad {experiment} time {stamp}"
                            )
                            raise AssertionError(message)
                        hours.add(stamp)
                        hourly_fields = {
                            name: np.ma.filled(variable[index], np.nan)
                            for name, variable in variables.items()
                        }
                        for name, values in hourly_fields.items():
                            if not np.isfinite(values).all() or np.any(
                                values < 0
                            ):
                                message = (
                                    f"A13 {year}: invalid {name} at {stamp}"
                                )
                                raise AssertionError(message)
                        collection[stamp] = hourly_fields["emf"]
                        conc = hourly_fields["cnc"]
                        if stamp <= analysis_start:
                            preheat_hashes[experiment, stamp] = hashlib.sha256(
                                conc.tobytes()
                            ).hexdigest()
                        elif experiment == "EXP2":
                            replay_peak = max(replay_peak, float(np.max(conc)))
                    by_experiment[experiment] = collection
            prior, replay = (by_experiment[key] for key in ("EXP1", "EXP2"))
            if prior.keys() != replay.keys():
                message = f"A13 {year}: missing replay time on {date}"
                raise AssertionError(message)
            for stamp, flux in prior.items():
                active = stamp > analysis_start
                expected = flux * physical_scale if active else flux
                maximum_difference = max(
                    maximum_difference,
                    float(np.max(np.abs(replay[stamp] - expected))),
                )
                if not np.allclose(
                    replay[stamp], expected, rtol=REPLAY_RTOL, atol=REPLAY_ATOL
                ):
                    message = (
                        f"A13 {year}: wrong replay emission scale at {stamp}"
                    )
                    raise AssertionError(message)
                if active and np.any(np.abs(expected - flux) > REPLAY_ATOL):
                    active_changed = True
                if not active and (
                    preheat_hashes["EXP1", stamp]
                    != preheat_hashes["EXP2", stamp]
                ):
                    message = (
                        f"A13 {year}: pre-analysis state changed at {stamp}"
                    )
                    raise AssertionError(message)
        if (
            any(len(hours) != total_hours for hours in seen_hours.values())
            or not active_changed
            or replay_peak <= 0
        ):
            message = (
                f"A13 {year}: incomplete season or no effective replay signal"
            )
            raise AssertionError(message)
        archive[str(year)] = {
            "analysis": str(analysis_file),
            "selected": selected,
            "selection_method": applications[0][0],
            "evaluations": evaluations,
            "gradient_norms": norms,
            "observation_counts": counts,
            "replay_hours": len(seen_hours["EXP2"]),
            "max_emission_difference": maximum_difference,
            "replay_concentration_peak": replay_peak,
        }
        result["annual"] = archive
        manifest_path.write_text(
            json.dumps(result, indent=2) + "\n", encoding="utf-8"
        )

if acceptance == "A11":
    # Check analytic integration and ensure an incorrect result fails.
    for analytic_hours in (24, 48):
        count = analytic_hours * (HOUR // STEP) + 1
        for profile, expected_mean, series in (
            ("constant", 100.0, np.full(count, 100.0)),
            ("linear", 50.0, np.linspace(0.0, 100.0, count)),
        ):
            integrated = float(np.trapezoid(series, dx=1.0 / (count - 1)))
            if abs(integrated - expected_mean) > ABS_OBS_TOL:
                message = (
                    f"A11 {profile} {analytic_hours} h: mean {integrated}"
                )
                raise AssertionError(message)
            if abs(200.0 - integrated) <= max(
                ABS_OBS_TOL, REL_OBS_TOL * integrated
            ):
                message = (
                    f"A11 {profile} {analytic_hours} h: "
                    "accepted wrong mean 200"
                )
                raise AssertionError(message)
    result["synthetic"] = {
        "constant": 100,
        "linear": 50,
        "mean_200": "rejected",
    }
    manifest_path.write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8"
    )

    ctrl_path = source / "ini/DA_iter_birch.ctrl"
    ctrl_template = ctrl_path.read_text(encoding="utf-8")
    da_list = DA_BLOCK.findall(ctrl_template)
    da_keys = dict(ASSIGNMENT.findall(da_list[0])) if len(da_list) == 1 else {}
    if da_keys.get("assimilation_window", "").strip() != ASSIM_HOURS:
        found = da_keys.get("assimilation_window", "missing").strip()
        message = (
            f"A11: assimilation_window is {found!r}, expected {ASSIM_HOURS!r}"
        )
        raise AssertionError(message)
    da_expected = {
        "method": "4D_SEQ",
        "exact_v5_adjoint": "YES",
        "control_variable": "emission_correction",
        "analysis_substance": SPECIES,
        "interval_between_assimilations": ASSIM_HOURS,
        "first_analysis_time": "$Y 3 9 23 0 0.",
        "last_analysis_time": "$Y 3 9 23 0 0.",
        "cov_setup_emission": "$S/ini/cov_birch.ini",
        "station_list": "$R/$Y/obs/stations.prn",
        "obs_data_assim": "cnc number $R/$Y/obs/assim.ts",
        "obs_data_eval": "cnc number $R/$Y/obs/eval.ts",
        "output_directory": "$C/iteration",
        "da_output": "da_trajectory",
        "search_method": "l_bfgs_b",
        "max_iterations": "25",
        "grad_rel_tol": "1e-2",
        "cost_rel_tol": "1e-4",
        "cost_incr_rel_tol": "1e-4",
        "ignore_deviation_from_background": "no",
    }
    for key, required in da_expected.items():
        provided = " ".join(da_keys.get(key, "").split())
        if provided != required:
            message = f"A11: {key} is {provided!r}, expected {required!r}"
            raise AssertionError(message)
    ref_template = (source / "ini/DA_ref.ctrl").read_text(encoding="utf-8")
    if DA_BLOCK.sub("", ctrl_template).split() != ref_template.split():
        message = "A11: EXP2 shared configuration differs from DA_ref.ctrl"
        raise AssertionError(message)

    cov_path = source / "ini/cov_birch.ini"
    if not cov_path.is_file():
        message = f"BLOCKED A11: missing {cov_path}"
        raise AssertionError(message)
    cov_text = cov_path.read_text(encoding="utf-8")
    cov_settings = {
        key: val.strip() for key, val in ASSIGNMENT.findall(cov_text)
    }
    cov_expected = {
        "LIST": "cov_emis",
        "substance": SPECIES,
        "quantity": "ems_scale",
        "correlation_method": "decomposition",
        "correlation_distance_x": f"{RHO_METRES} m",
        "correlation_distance_y": f"{RHO_METRES} m",
        "vertical_method": "SURFACE_LEVEL",
        "vert_correlation": "1 1.0",
        "stdev_method": "constant",
        "stdev_const": str(COV_STDEV),
        "END_LIST": "cov_emis",
    }
    if cov_settings != cov_expected:
        message = f"A11: wrong two-dimensional covariance {cov_settings}"
        raise AssertionError(message)
    data = Path(os.environ["D"]).resolve()
    binary = Path(os.environ["BIN"]).resolve()
    code_sha = os.environ["CODE_SHA"]
    programs = {}
    for command_name in ("git", "sha256sum"):
        executable = shutil.which(command_name)
        if executable is None:
            message = f"BLOCKED A11: missing {command_name}"
            raise AssertionError(message)
        programs[command_name] = executable
    commands = (
        ([programs["git"], "rev-parse", "HEAD"], code_sha),
        ([programs["git"], "diff", "--exit-code", "HEAD", "--"], ""),
        (
            [programs["sha256sum"], "-c", str(runs / "binary.sha256")],
            f"{binary}: OK",
        ),
    )
    for command, expected_stdout in commands:
        checked = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
            command, check=True, capture_output=True, text=True
        )
        if expected_stdout:
            verified = expected_stdout in checked.stdout.splitlines()
        else:
            verified = not checked.stdout.strip()
        if not verified:
            message = f"BLOCKED A11: verification differs for {command[0]}"
            raise AssertionError(message)

    affinity = sorted(os.sched_getaffinity(0))
    cpu_spec = os.environ.get("A11_CPUSET", "0,1,2,3")
    if re.fullmatch(r"\d+(,\d+){3}", cpu_spec) is None:
        message = (
            f"BLOCKED A11: expected four explicit CPU IDs, got {cpu_spec}"
        )
        raise AssertionError(message)
    requested_affinity = sorted(map(int, cpu_spec.split(",")))
    thread_names = (
        "OMP_NUM_THREADS",
        "OMP_THREAD_LIMIT",
        "OPENBLAS_NUM_THREADS",
        "BLIS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    )
    thread_limits = {name: os.environ.get(name) for name in thread_names}
    if affinity != requested_affinity or (
        list(thread_limits.values()) != ["4", "4", "1", "1", "1", "1"]
    ):
        message = (
            f"BLOCKED A11: affinity {affinity}, "
            f"requested {requested_affinity}, thread limits {thread_limits}"
        )
        raise AssertionError(message)
    gnu_time = Path(
        os.environ.get("GNU_TIME", str(data / "runtime/gnu-time/bin/time"))
    )
    if not os.access(gnu_time, os.X_OK):
        message = f"BLOCKED A11: GNU time unavailable at {gnu_time}"
        raise AssertionError(message)

    reuse_spec = os.environ.get("A11_REUSE")
    reuse_sums_spec = os.environ.get("A11_REUSE_SUMS")
    reuse_root = Path(reuse_spec).resolve() if reuse_spec else None
    previous_manifest = {}
    previous_cases = {}
    if bool(reuse_spec) != bool(reuse_sums_spec):
        message = "BLOCKED A11: A11_REUSE and A11_REUSE_SUMS are a pair"
        raise AssertionError(message)
    if reuse_root is not None and reuse_sums_spec is not None:
        reuse_sums = Path(reuse_sums_spec).resolve()
        listed_paths = set()
        for checksum_row in reuse_sums.read_text(
            encoding="utf-8"
        ).splitlines():
            entry = re.fullmatch(r"([0-9a-f]{64}) [ *](.+)", checksum_row)
            if entry is None:
                message = "BLOCKED A11: invalid reuse checksum line"
                raise AssertionError(message)
            rel_path = Path(entry[2])
            if (
                rel_path.is_absolute()
                or ".." in rel_path.parts
                or rel_path in listed_paths
            ):
                message = (
                    "BLOCKED A11: unsafe or duplicate reuse checksum path"
                )
                raise AssertionError(message)
            listed_paths.add(rel_path)
        tree_paths = list(reuse_root.rglob("*"))
        if any(path.is_symlink() for path in tree_paths) or listed_paths != {
            path.relative_to(reuse_root)
            for path in tree_paths
            if path.is_file()
        }:
            message = "BLOCKED A11: reuse checksum tree incomplete"
            raise AssertionError(message)
        verified_reuse = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
            [programs["sha256sum"], "--strict", "-c", str(reuse_sums)],
            cwd=reuse_root,
            check=True,
            capture_output=True,
            text=True,
        )
        (evidence / "reuse-sha256-check.log").write_text(
            verified_reuse.stdout, encoding="utf-8"
        )
        previous_manifest = json.loads(
            (reuse_root / "manifest.json").read_text(encoding="utf-8")
        )
        previous_sha = previous_manifest["code_sha"]
        if previous_manifest["acceptance"] != "A11" or not re.fullmatch(
            r"[0-9a-f]{40}", previous_sha
        ):
            message = "BLOCKED A11: invalid reused model provenance"
            raise AssertionError(message)
        # Only a parser-level revision may retain the original binary.
        # Model, template and native probe changes require new runs.
        subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
            [
                programs["git"],
                "diff",
                "--exit-code",
                previous_sha,
                "HEAD",
                "--",
                "source",
                "build",
                "ini",
                "tests/bavaria/a11_observation.f90",
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        previous_cases = previous_manifest["cases"]
        with reuse_sums.open("rb") as stream:
            checksum_digest = hashlib.file_digest(stream, "sha256").hexdigest()
        result["reuse"] = {
            "evidence": str(reuse_root),
            "checksums": str(reuse_sums),
            "checksums_sha256": checksum_digest,
            "files_verified": len(listed_paths),
            "model_code_sha": previous_sha,
        }

    a10_candidates = sorted(
        (runs / "checks/A10").glob("forward-*/manifest.json")
    )
    usable = {}
    for a10_manifest in a10_candidates:
        a10 = json.loads(a10_manifest.read_text(encoding="utf-8"))
        if a10["status"] == "PASS":
            usable[a10["finished_utc"]] = a10_manifest
    if not usable:
        message = f"BLOCKED A11: no passed A10 fixture under {runs}"
        raise AssertionError(message)
    a10_manifest = (
        Path(previous_manifest["dry_fixture"])
        if previous_manifest
        else usable[max(usable)]
    )
    if a10_manifest not in usable.values():
        message = "BLOCKED A11: original passed weather fixture is unavailable"
        raise AssertionError(message)
    a10 = json.loads(a10_manifest.read_text(encoding="utf-8"))
    weather = a10_manifest.parent / "weather-dry"
    start = datetime.fromisoformat(a10["start"])
    spinup_end = start + 120 * HOUR
    end = datetime.fromisoformat(a10["stop"]) - HOUR
    reference_end = end + STEP
    mask_path = data / "inputs/birch" / str(YEAR) / "mask.nc"
    input_paths = [a10_manifest, mask_path]
    input_paths.extend(
        data / "inputs/static" / member
        for member in ("phys.sfc", "c4_frac.nc", "irrigated_area.nc")
    )
    input_paths.extend(
        weather / f"{start + offset * HOUR:%Y%m%d%H}.{ext}"
        for offset in range(-1, (reference_end - start) // HOUR + 2)
        for ext in ("ml", "sfc")
    )
    input_hashes = {}
    for input_path in input_paths:
        if not input_path.is_file():
            message = f"BLOCKED A11: missing input {input_path}"
            raise AssertionError(message)
        with input_path.open("rb") as stream:
            input_hashes[str(input_path)] = hashlib.file_digest(
                stream, "sha256"
            ).hexdigest()
    with Dataset(mask_path) as nc:
        for axis, expected in (("lon", lon), ("lat", lat)):
            if not np.allclose(
                nc.variables[axis][:], expected, rtol=0, atol=COORD_TOL
            ):
                message = (
                    f"A11: diagnostic mask {axis} differs from configured grid"
                )
                raise AssertionError(message)
        mask_array = np.ma.filled(nc.variables["birch_fraction"][0], np.nan)
        state_array = np.ma.filled(nc.variables["state_fraction"][0], np.nan)
        if (
            nc.getncattr("year") != YEAR
            or nc.getncattr("species") != SPECIES
            or not np.isfinite(mask_array).all()
            or not np.isfinite(state_array).all()
        ):
            message = f"A11: invalid annual source map {mask_path}"
            raise AssertionError(message)
    WEST_LIMIT, EAST_LIMIT = 11.9, 12.1
    SOUTH_LIMIT, NORTH_LIMIT = 49.6, 49.75
    INTERIOR_FRACTION = 0.99
    DOWNWIND_CELLS = 3
    eligible = (
        (lon[None, :] > WEST_LIMIT)
        & (lon[None, :] < EAST_LIMIT)
        & (lat[:, None] > SOUTH_LIMIT)
        & (lat[:, None] < NORTH_LIMIT)
        & (state_array > INTERIOR_FRACTION)
        & (np.roll(state_array, -DOWNWIND_CELLS, axis=1) > INTERIOR_FRACTION)
        & (mask_array < 1 / (1 + max(EPSILONS)))
    )
    inside_strength = np.where(eligible, mask_array, 0)
    SOURCE_INDEX = int(inside_strength.argmax())
    iy, ix = divmod(SOURCE_INDEX, NX)
    site_x = ix + DOWNWIND_CELLS
    source_fraction = float(inside_strength[iy, ix])
    if source_fraction <= 0:
        message = "BLOCKED A11: no Bavarian source and downwind pair"
        raise AssertionError(message)

    with binary.open("rb") as stream:
        binary_hash = hashlib.file_digest(stream, "sha256").hexdigest()
    result.update(
        code_sha=code_sha,
        model_code_sha=previous_manifest.get("code_sha", code_sha),
        binary_sha256=binary_hash,
        python=sys.version,
        source_grid_cell=[int(iy), int(ix)],
        site_grid_cell=[int(iy), int(site_x)],
        dry_fixture=str(a10_manifest),
        input_sha256=input_hashes,
        affinity=affinity,
        requested_affinity=requested_affinity,
        thread_limits=thread_limits,
        network_response_bytes=0,
    )
    if previous_manifest and any(
        previous_manifest[key] != result[key]
        for key in (
            "binary_sha256",
            "python",
            "source_grid_cell",
            "site_grid_cell",
            "input_sha256",
            "affinity",
            "thread_limits",
            "dry_fixture",
        )
    ):
        message = "BLOCKED A11: reused binary, inputs or runtime differ"
        raise AssertionError(message)
    source_template = Template(
        (source / "ini/src_pollen_birch.ini").read_text(encoding="utf-8")
    )
    out_text = (source / "ini/output_config_pollen.ini").read_text(
        encoding="utf-8"
    )
    instantaneous, replacements = re.subn(
        r"(?m)^(out_var\s*=\s*2\s+concentration\s+\[FULL_INVENTORY\]\s+)AVERAGE",
        r"\g<1>INSTANT",
        out_text,
    )
    if replacements != 1:
        message = "A11: missing unique concentration diagnostic request"
        raise AssertionError(message)
    centre = (0.0, "base")
    cases = [(0.0, "reference"), centre, (0.0, "instant")]
    cases.extend(
        (sign * spacing, f"{'plus' if sign > 0 else 'minus'}-{spacing:g}")
        for spacing in EPSILONS
        for sign in (-1, 1)
    )
    cases.extend(
        (0.0, name)
        for name in (
            "correlated",
            "boundary",
            "tail-control",
            "tail",
            "clipped-gradient",
            "weather-rewind",
        )
    )
    tail_roles = {"tail-control", "tail"}
    covariance_roles = {"correlated", "weather-rewind", *tail_roles}
    optimization_roles = covariance_roles | {"clipped-gradient"}
    tail_duration = 2 * HOUR
    obs_windows: dict[str, list[tuple[datetime, float]]] = {
        "ASSIM": [(end - 24 * HOUR, 24), (end, 24)],
        "EVAL": [(end - HOUR, 48), (end, 48)],
    }
    instant_windows: dict[str, list[tuple[datetime, float]]] = {
        "ASSIM": [(end - 12 * HOUR, 0)],
        "EVAL": [(end - 6 * HOUR, 0)],
    }
    boundary_windows: dict[str, list[tuple[datetime, float]]] = {
        "ASSIM": [(end - 12 * HOUR, 23.875), (end, 0)],
        "EVAL": [(spinup_end, 0), (end - 6 * HOUR, 0)],
    }
    failures = []
    # Link the probe against the objects used to build BIN. Prescribed
    # states permit exact means and sub-hour instants independent of
    # weather, and a direct native forward/transpose test.
    probe_case = evidence / "native-observation"
    probe_case.mkdir()
    object_dir = Path(
        os.environ.get("A11_OBJDIR", source / "obj/gnu")
    ).resolve()
    object_list = source / "build/silam_main.objects"
    object_names = re.findall(
        r"\$\(OBJDIR\)(\S+\.o)", object_list.read_text(encoding="utf-8")
    )
    probe_objects = [
        str(object_dir / name)
        for name in dict.fromkeys(object_names)
        if name != "silam_main.o"
    ]
    options = dict(
        ASSIGNMENT.findall(
            (source / "build/options.gnu").read_text(encoding="utf-8")
        )
    )
    compiler = shutil.which(options["F90C"].strip())
    if (
        compiler is None
        or not probe_objects
        or any(not Path(path).is_file() for path in probe_objects)
    ):
        message = "BLOCKED A11: missing model compiler or object files"
        raise AssertionError(message)
    probe_binary = probe_case / "observation-probe"
    compile_command = [
        compiler,
        "-fcheck=all",
        "-fopenmp",
        "-ffree-line-length-none",
        f"-I{object_dir}",
        "-I/usr/include",
        str(source / "tests/bavaria/a11_observation.f90"),
        *probe_objects,
        *shlex.split(options["LFLAGS"]),
        "-o",
        str(probe_binary),
    ]
    with (probe_case / "build.log").open("x", encoding="utf-8") as build_log:
        compiled = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
            compile_command,
            cwd=probe_case,
            stdout=build_log,
            stderr=subprocess.STDOUT,
            check=False,
        )
    probe_evidence: dict[str, object] = {
        "compile_command": compile_command,
        "compile_exit": compiled.returncode,
    }
    result["native_observation"] = probe_evidence
    if compiled.returncode:
        failures.append(
            f"native observation test failed to compile: {probe_case}"
        )
    else:
        with (probe_case / "run.log").open("x", encoding="utf-8") as probe_log:
            probe = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
                [str(probe_binary)],
                cwd=probe_case,
                stdout=probe_log,
                stderr=subprocess.STDOUT,
                check=False,
            )
        probe_evidence["exit"] = probe.returncode
        if probe.returncode or "A11 native observation PASS" not in (
            probe_case / "run.log"
        ).read_text(encoding="utf-8"):
            failures.append(f"native observation test failed: {probe_case}")
    manifest_path.write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8"
    )
    outputs: dict[str, dict[str, object]] = {}
    concentrations: dict[datetime, float] = {}
    baseline_flux: dict[datetime, float] = {}
    evaluation_costs: dict[str, float] = {}
    grad_fields: dict[str, np.ndarray] = {}
    analyses: dict[str, np.ndarray] = {}
    site_lat = float(lat[iy] + DY / 4)
    site_lon = float(lon[site_x] + DX / 4)
    station_ids = ["A11A", "A11B", "A11C", "A11D"]
    for epsilon, role in cases:
        if role == "correlated":
            gradient_field = grad_fields["base"]
            adjoint = float(gradient_field[iy, ix])
            gradient_field[iy, ix] = 0
            if (
                np.any(gradient_field != 0)
                or abs(adjoint) <= MIN_DIRECTION_SIGNAL
            ):
                failures.append(
                    "base: unexpected support or zero directional gradient"
                )
            directions = []
            for spacing in EPSILONS:
                lower = evaluation_costs[f"minus-{spacing:g}"]
                upper = evaluation_costs[f"plus-{spacing:g}"]
                numerical = (upper - lower) / (2 * spacing)
                difference = abs(numerical - adjoint) / max(
                    abs(numerical), abs(adjoint), MIN_DIRECTION_SIGNAL
                )
                passed = numerical * adjoint > 0 and difference <= GRAD_TOL
                directions.append(
                    {
                        "epsilon": spacing,
                        "J_minus": lower,
                        "J_plus": upper,
                        "central_difference": numerical,
                        "relative_error": difference,
                        "pass": passed,
                    }
                )
            if (
                sum(bool(entry["pass"]) for entry in directions)
                < MIN_MATCHING_STEPS
            ):
                failures.append(
                    f"gradient comparison failed for adjoint {adjoint:.7g}"
                )
            result["derivative"] = {
                "adjoint": adjoint,
                "differences": directions,
            }
            result["failures"] = failures
            manifest_path.write_text(
                json.dumps(result, indent=2) + "\n", encoding="utf-8"
            )
        case = evidence / role
        case.mkdir()
        (case / "hourly").mkdir()
        (case / "iteration").mkdir()
        # Begin the extra window during the reference's zero-pollen
        # spin-up. Its 71 hours exceed the 59-hour weather cache span
        # of the earlier failure. Keep the original observations.
        case_da_begin = (
            spinup_end - 12 * HOUR if role == "weather-rewind" else spinup_end
        )
        analysis_end = end - tail_duration if role in tail_roles else end
        case_end = {
            "reference": reference_end,
            "tail-control": analysis_end,
        }.get(role, end)
        case_da_hours = (analysis_end - case_da_begin) // HOUR
        if role == "weather-rewind":
            if case_da_hours <= MIN_WEATHER_WINDOW_HOURS:
                message = "BLOCKED A11: weather-rewind window too short"
                raise AssertionError(message)
            extension_times = [
                case_da_begin + step * STEP
                for step in range((spinup_end - case_da_begin) // STEP + 1)
            ]
            if any(
                baseline_flux[stamp] != 0 or concentrations[stamp] != 0
                for stamp in extension_times
            ):
                message = "A11 weather-rewind: extension has reference pollen"
                raise AssertionError(message)
            result["weather_rewind_reference"] = {
                "zero_pollen_from": case_da_begin.isoformat(),
                "zero_pollen_through": spinup_end.isoformat(),
                "zero_pollen_nodes": len(extension_times),
            }
        mask_file = case / "mask.nc"
        shutil.copyfile(mask_path, mask_file)
        with Dataset(mask_file, "r+") as nc:
            nc.variables["birch_fraction"][:] = 0
            nc.variables["birch_fraction"][0, iy, ix] = source_fraction * (
                1 + epsilon
            )
        out_file = case / "output_config_pollen.ini"
        out_file.write_text(instantaneous, encoding="utf-8")
        rendered = {
            "Y": str(YEAR),
            "E": f"A11_{role}",
            "S": str(source),
            "C": str(case),
            "R": str(runs),
            "D": str(data),
            "DOY": "61",
            "CORR": f"TEST_FIELD pollen_corr_{SPECIES}_m22 SURFACE_LEVEL 1.0",
        }
        src_text = source_template.substitute(rendered)
        src_text = src_text.replace(str(mask_path), str(mask_file))
        (case / "source.ini").write_text(src_text, encoding="utf-8")
        current_ctrl = ref_template if role == "reference" else ctrl_template
        ctl_text = Template(current_ctrl).substitute(rendered)
        ctl_text = (
            ctl_text.replace(
                str(data / "inputs/era5" / str(YEAR)), str(weather)
            )
            .replace(f"{YEAR} 7 1 0 0 0.", f"{case_end:%Y %m %d %H %M} 0.")
            .replace("output_time_step = 1 hr", "output_time_step = 15 min")
            .replace(
                str(source / "ini/output_config_pollen.ini"), str(out_file)
            )
        )
        windows = {
            "instant": instant_windows,
            "boundary": boundary_windows,
        }.get(role, obs_windows)
        if role in tail_roles:
            windows = {
                purpose: [
                    (stamp - tail_duration, hours)
                    for stamp, hours in definitions
                ]
                for purpose, definitions in obs_windows.items()
            }
        if role != "reference":
            # Trace actual meteorological buffers for this test only.
            ctl_text = ctl_text.replace(
                "exact_v5_adjoint = YES",
                "exact_v5_adjoint = YES\n   exact_v5_trace = YES",
            )
            covariance = cov_text
            if role == "clipped-gradient":
                covariance = covariance.replace(
                    f"stdev_const = {COV_STDEV}", "stdev_const = 1000"
                )
            elif role not in covariance_roles:
                covariance = covariance.replace(
                    "correlation_method = decomposition",
                    "correlation_method = none",
                ).replace(f"stdev_const = {COV_STDEV}", "stdev_const = 1")
            cov_fixture = case / "cov_birch.ini"
            cov_fixture.write_text(covariance, encoding="utf-8")
            (case / "stations.prn").write_text(
                "".join(
                    f"station = {site} {site_lat:.8f} {site_lon:.8f}"
                    f" 0 {site}\n"
                    for site in station_ids
                ),
                encoding="utf-8",
            )
            replacements_by_key = {
                "first_analysis_time": f"{case_da_begin:%Y %m %d %H %M} 0.",
                "last_analysis_time": f"{case_da_begin:%Y %m %d %H %M} 0.",
                "assimilation_window": f"{case_da_hours} hr",
                "interval_between_assimilations": f"{case_da_hours} hr",
                "cov_setup_emission": str(cov_fixture),
                "station_list": str(case / "stations.prn"),
                "obs_data_assim": f"cnc number {case / 'assim.ts'}",
                "obs_data_eval": f"cnc number {case / 'eval.ts'}",
                "max_iterations": (
                    "1"
                    if role == "clipped-gradient"
                    else "8"
                    if role in covariance_roles
                    else "0"
                ),
            }
            for key, value in replacements_by_key.items():
                ctl_text, changed = re.subn(
                    rf"(?m)^([ \t]*{key}\s*=)[^\n]*",
                    rf"\g<1> {value}",
                    ctl_text,
                )
                if changed != 1:
                    message = f"A11 {role}: cannot set unique {key}"
                    raise AssertionError(message)
            expected_by_purpose = {}
            observed_by_purpose = {}
            callback_by_purpose = {}
            stations_by_purpose = {}
            for purpose, definitions in windows.items():
                records = []
                physical_means = []
                callback_means = []
                obs_values = []
                window_stations = []
                for index, (stop, duration) in enumerate(definitions):
                    start_obs = stop - duration * HOUR
                    # Integrate the piecewise-linear physical state over
                    # the interval endpoints and all internal nodes.
                    integration_times = [start_obs]
                    if duration:
                        integration_times.extend(
                            stamp
                            for stamp in sorted(concentrations)
                            if start_obs < stamp < stop
                        )
                        integration_times.append(stop)
                    seconds = [
                        (stamp - start).total_seconds()
                        for stamp in integration_times
                    ]
                    reference_times = sorted(concentrations)
                    physical = np.interp(
                        seconds,
                        [
                            (stamp - start).total_seconds()
                            for stamp in reference_times
                        ],
                        [concentrations[stamp] for stamp in reference_times],
                    )
                    if duration:
                        reference = float(
                            np.trapezoid(physical, x=seconds)
                            / (stop - start_obs).total_seconds()
                        )
                    else:
                        reference = float(physical[0])
                    # Retain the old callback prediction for diagnostic
                    # comparisons of aligned windows.
                    legacy_mean = None
                    if (start_obs - start) % STEP == timedelta(0):
                        steps = (stop - start_obs) // STEP
                        if steps:
                            weight = np.full(steps + 1, 2.0 / steps)
                            weight[0] = 1.5 / steps
                            weight[-1] = 0.5 / steps
                        else:
                            weight = np.ones(1)
                        labelled = np.array(
                            [
                                concentrations[stamp + STEP]
                                if stamp < end
                                else 0.0
                                for stamp in integration_times
                            ]
                        )
                        legacy_mean = float(np.dot(weight, labelled))
                    lookup = int(index > 0 and duration == WINDOW_HOURS)
                    site = station_ids[lookup + (purpose == "EVAL")]
                    observation = float(np.float32(reference / 4))
                    window_stations.append(site)
                    if reference <= 0 and stop != spinup_end:
                        failures.append(
                            f"{role} {purpose}: zero reference at {stop}"
                        )
                    records.append(
                        f"{site} {SPECIES} {stop:%Y %m %d %H} "
                        f"{duration:g} {observation:.9g} {OBS_SIGMA:g}\n"
                    )
                    obs_values.append(observation)
                    physical_means.append(reference)
                    callback_means.append(legacy_mean)
                if role == "boundary":
                    # Reject windows extending outside the DA interval.
                    # Large observations expose inclusion in the cost.
                    records.extend(
                        f"A11D {SPECIES} {stamp:%Y %m %d %H} "
                        f"24 100 {OBS_SIGMA:g}\n"
                        for stamp in (spinup_end + HOUR, end + HOUR)
                    )
                (case / f"{purpose.lower()}.ts").write_text(
                    "".join(records), encoding="utf-8"
                )
                expected_by_purpose[purpose] = physical_means
                observed_by_purpose[purpose] = obs_values
                callback_by_purpose[purpose] = callback_means
                stations_by_purpose[purpose] = window_stations
        ctl_file = case / "case.ctrl"
        ctl_file.write_text(ctl_text, encoding="utf-8")
        model_case = case
        original_run = previous_cases.get(role, {})
        original_case = reuse_root / role if reuse_root is not None else None
        if original_case is not None and original_run.get("exit") == 0:
            original_inputs = {
                path.name for path in case.iterdir() if path.is_file()
            }
            original_command = [
                str(gnu_time),
                "-v",
                str(binary),
                str(original_case / "case.ctrl"),
            ]
            if original_run["command"] != original_command or not all(
                (original_case / name).is_file() for name in original_inputs
            ):
                message = (
                    f"BLOCKED A11 {role}: reused command or inputs differ"
                )
                raise AssertionError(message)
            for name in sorted(original_inputs):
                expected_file = case / name
                reused_file = original_case / name
                if name == "mask.nc":
                    with expected_file.open("rb") as stream:
                        expected_hash = hashlib.file_digest(
                            stream, "sha256"
                        ).hexdigest()
                    with reused_file.open("rb") as stream:
                        old_hash = hashlib.file_digest(
                            stream, "sha256"
                        ).hexdigest()
                    equivalent = expected_hash == old_hash
                else:
                    equivalent = expected_file.read_text(encoding="utf-8") == (
                        reused_file.read_text(encoding="utf-8").replace(
                            str(original_case), str(case)
                        )
                    )
                if not equivalent:
                    message = (
                        f"BLOCKED A11 {role}: reused input differs: {name}"
                    )
                    raise AssertionError(message)
            model_case = original_case
            run_evidence = {
                key: original_run[key]
                for key in ("command", "started_utc", "exit", "finished_utc")
            }
            run_evidence["reused_case"] = str(model_case)
            run_evidence["verified_inputs"] = sorted(original_inputs)
            (case / "reused-from.json").write_text(
                json.dumps(run_evidence, indent=2) + "\n", encoding="utf-8"
            )
        else:
            (case / ".run-started").mkdir()
            command = [str(gnu_time), "-v", str(binary), str(ctl_file)]
            began = datetime.now(tz=UTC)
            with (
                (case / "run.log").open("x", encoding="utf-8") as stdout,
                (case / "resources.log").open("x", encoding="utf-8") as stderr,
            ):
                completed = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
                    command,
                    cwd=case,
                    stdout=stdout,
                    stderr=stderr,
                    check=False,
                )
            run_evidence = {
                "command": command,
                "started_utc": began.isoformat(),
                "exit": completed.returncode,
                "finished_utc": datetime.now(tz=UTC).isoformat(),
            }
        outputs[role] = run_evidence
        result["cases"] = outputs
        manifest_path.write_text(
            json.dumps(result, indent=2) + "\n", encoding="utf-8"
        )
        stdout_text = (model_case / "run.log").read_text(
            encoding="utf-8", errors="replace"
        )
        # SILAM writes the compile-time Git diff into its log before the
        # serial/MPI runtime banner. Treat only runtime lines as events.
        serial_banner = re.compile(r"(?m)^[ \t]*Serial version[ \t]*$")
        stdout_banners = list(serial_banner.finditer(stdout_text))
        if len(stdout_banners) != 1:
            message = f"BLOCKED A11 {role}: missing unique stdout runtime"
            raise AssertionError(message)
        native = LOG_FILE.findall(stdout_text[stdout_banners[0].end() :])
        if len(native) != 1:
            message = f"BLOCKED A11 {role}: missing unique native log name"
            raise AssertionError(message)
        log_path = (model_case / native[0].strip()).resolve()
        if not log_path.is_file() or not log_path.is_relative_to(model_case):
            message = f"BLOCKED A11 {role}: invalid native log path"
            raise AssertionError(message)
        log = log_path.read_text(encoding="utf-8", errors="replace")
        runtime_banner = list(serial_banner.finditer(log))
        if len(runtime_banner) != 1:
            message = f"BLOCKED A11 {role}: missing unique serial runtime"
            raise AssertionError(message)
        log = log[runtime_banner[0].end() :]
        run_evidence["native_log"] = str(log_path)
        case_exit = run_evidence["exit"]
        if case_exit:
            failures.append(f"{role}: model exit {case_exit} at {model_case}")
        if role != "reference":
            cost_rows = COST.findall(log)
            norms = GRADIENT.findall(log)
            if not cost_rows or cost_rows[0][0] != "0" or not norms:
                message = (
                    f"BLOCKED A11 {role}: no initial cost or gradient "
                    f"in {log_path}"
                )
                raise AssertionError(message)
            _, obs_cost, background_cost, total_cost = cost_rows[0]
            evaluation_costs[role] = float(obs_cost)
            run_evidence.update(
                cost_evaluations=cost_rows,
                gradient_norms=norms,
                selections=APPLIED.findall(log),
                fallbacks=FALLBACK.findall(log),
            )
            first_trial_cost = float(
                0.5
                * np.sum(
                    (
                        (
                            np.array(expected_by_purpose["ASSIM"])
                            * (1 + epsilon)
                            - observed_by_purpose["ASSIM"]
                        )
                        / OBS_SIGMA
                    )
                    ** 2
                )
            )
            run_evidence["independent_first_trial_cost"] = first_trial_cost
            if not np.isclose(
                float(obs_cost), first_trial_cost, rtol=REL_OBS_TOL, atol=1e-10
            ):
                failures.append(
                    f"{role}: unexpected first-trial observation cost"
                )
            if (
                not np.isclose(float(background_cost), 0)
                or not np.isclose(float(total_cost), float(obs_cost))
                or not np.isfinite(float(norms[0]))
                or float(norms[0]) <= 0
            ):
                failures.append(f"{role}: invalid first gradient or cost")
            if (
                "Setting initial condition from cached" not in log
                or "Restoring emission massmap from TLA" not in log
            ):
                failures.append(
                    f"{role}: missing state or emission reset evidence"
                )
            if role in covariance_roles:
                chosen = APPLIED.findall(log)
                applied = int(chosen[0][1]) if len(chosen) == 1 else 0
                if (
                    FALLBACK.search(log)
                    or len(WRITTEN.findall(log)) != 1
                    or not 0 < applied < len(cost_rows)
                    or float(cost_rows[applied][3]) >= float(total_cost)
                ):
                    failures.append(
                        f"{role}: no successful cost reduction and selection"
                    )
            elif role == "clipped-gradient":
                chosen = APPLIED.findall(log)
                applied = int(chosen[0][1]) if len(chosen) == 1 else -1
                if (
                    FALLBACK.search(log)
                    or len(WRITTEN.findall(log)) != 1
                    or len(cost_rows) != MIN_MATCHING_STEPS
                    or not 0 <= applied < len(cost_rows)
                ):
                    failures.append(f"{role}: missing clipped trial")
            elif len(cost_rows) != 1:
                failures.append(
                    f"{role}: expected exactly one cost evaluation"
                )

            # The gradient consumes the forward tape in strict reverse
            # order (enforced by v5_tape_read_step). Keep each tape
            # lifecycle separate, including cost-only trials.
            assimilation_steps = (analysis_end - case_da_begin) // STEP
            tape_plans = list(
                re.finditer(
                    r"(?m)^Exact V5 tape planned steps=(\d+) bytes=(\d+) "
                    r"budget=(\d+)[ \t]*$",
                    log,
                )
            )
            tape_lifecycles = []
            for plan_index, tape_plan in enumerate(tape_plans):
                next_plan_start = (
                    tape_plans[plan_index + 1].start()
                    if plan_index + 1 < len(tape_plans)
                    else len(log)
                )
                tape_log = log[tape_plan.end() : next_plan_start]
                forward_done = list(
                    re.finditer(
                        r"(?m)^Exact V5 tape forward complete: steps=(\d+) "
                        r"allocated bytes=(\d+)[ \t]*$",
                        tape_log,
                    )
                )
                reverse_done = list(
                    re.finditer(
                        r"(?m)^Exact V5 adjoint steps completed:"
                        r"\s*(\d+)[ \t]*$",
                        tape_log,
                    )
                )
                tape_closed = list(
                    re.finditer(
                        r"(?m)^Exact V5 tape closed: planned steps=(\d+) "
                        r"recorded=(\d+) reverse reads=(\d+) "
                        r"peak allocated bytes=(\d+)[ \t]*$",
                        tape_log,
                    )
                )
                if len(forward_done) != 1 or len(tape_closed) != 1:
                    failures.append(f"{role}: exact tape lifecycle incomplete")
                    continue
                planned_steps, planned_bytes, byte_budget = map(
                    int, tape_plan.groups()
                )
                recorded_steps, allocated_bytes = map(
                    int, forward_done[0].groups()
                )
                closed_steps, stored_steps, reverse_reads, peak_bytes = map(
                    int, tape_closed[0].groups()
                )
                if (
                    {planned_steps, recorded_steps, closed_steps, stored_steps}
                    != {assimilation_steps}
                    or not 0 < allocated_bytes <= planned_bytes <= byte_budget
                    or not allocated_bytes <= peak_bytes <= byte_budget
                    or forward_done[0].start() >= tape_closed[0].start()
                ):
                    failures.append(
                        f"{role}: incorrect forward tape extent or storage"
                    )
                if reverse_reads == 0:
                    if reverse_done:
                        failures.append(
                            f"{role}: cost-only tape has reverse completion"
                        )
                elif (
                    reverse_reads != assimilation_steps
                    or len(reverse_done) != 1
                    or int(reverse_done[0][1]) != assimilation_steps
                    or not forward_done[0].start()
                    < reverse_done[0].start()
                    < tape_closed[0].start()
                ):
                    failures.append(f"{role}: exact reverse tape incomplete")
                tape_lifecycles.append(
                    {
                        "planned_steps": planned_steps,
                        "recorded_steps": recorded_steps,
                        "reverse_reads": reverse_reads,
                        "planned_bytes": planned_bytes,
                        "peak_bytes": peak_bytes,
                        "budget_bytes": byte_budget,
                    }
                )
            if (
                len(cost_rows) != len(norms)
                or sum(
                    life["reverse_reads"] == assimilation_steps
                    for life in tape_lifecycles
                )
                != len(norms)
                or len(tape_lifecycles) != len(tape_plans)
            ):
                failures.append(
                    f"{role}: exact tape and gradient evaluation counts differ"
                )
            run_evidence["exact_tapes"] = tape_lifecycles
            # A complete tape can leave weather cached at the end of
            # the trial. Check the hourly buffers at every forward step
            # independently of the tape and the source trajectory.
            replay_markers = list(REPLAY_MARKER.finditer(log))
            weather_phases = []
            if (
                not tape_plans
                or len(replay_markers) != 1
                or tape_plans[-1].start() >= replay_markers[0].start()
            ):
                failures.append(f"{role}: missing weather trial or replay")
            else:
                phase_offsets = [
                    0,
                    *(plan.start() for plan in tape_plans),
                    replay_markers[0].start(),
                    len(log),
                ]
                phase_windows = [
                    ("spinup", start, case_da_begin),
                    *(
                        (
                            f"trial-{index}",
                            case_da_begin,
                            analysis_end if index else case_end,
                        )
                        for index in range(len(tape_plans))
                    ),
                    ("replay", case_da_begin, case_end),
                ]
                for phase_index, (phase, begin, finish) in enumerate(
                    phase_windows
                ):
                    phase_log = log[
                        phase_offsets[phase_index] : phase_offsets[
                            phase_index + 1
                        ]
                    ]
                    expected_now = [
                        begin + step * STEP
                        for step in range((finish - begin) // STEP)
                    ]
                    expected_past = [
                        (stamp + STEP / 2).replace(
                            minute=0, second=0, microsecond=0
                        )
                        for stamp in expected_now
                    ]
                    expected_brackets = [
                        (now, past, past + HOUR)
                        for now, past in zip(
                            expected_now, expected_past, strict=True
                        )
                    ]
                    model_steps = list(MODEL_STEP.finditer(phase_log))
                    weather_steps = list(WEATHER_BRACKET.finditer(phase_log))
                    model_times = [
                        tuple(
                            datetime.strptime(
                                stamp, "%Y-%m-%d %H:%M:%S.%f"
                            ).replace(tzinfo=UTC)
                            for stamp in step.groups()
                        )
                        for step in model_steps
                    ]
                    actual_brackets = [
                        tuple(
                            datetime.strptime(
                                stamp, "%Y-%m-%d %H:%M:%S.%f"
                            ).replace(tzinfo=UTC)
                            for stamp in step.groups()
                        )
                        for step in weather_steps
                    ]
                    if (
                        model_times
                        != [(stamp, finish) for stamp in expected_now]
                        or actual_brackets != expected_brackets
                        or any(
                            not step.start() < bracket.start() < next_start
                            for step, bracket, next_start in zip(
                                model_steps,
                                weather_steps,
                                [
                                    *(
                                        step.start()
                                        for step in model_steps[1:]
                                    ),
                                    len(phase_log),
                                ],
                                strict=False,
                            )
                        )
                    ):
                        failures.append(
                            f"{role} {phase}: wrong weather bracket or step"
                        )
                    weather_hours = len({row[1] for row in actual_brackets})
                    if (
                        role == "weather-rewind"
                        and phase != "spinup"
                        and weather_hours <= MIN_WEATHER_WINDOW_HOURS
                    ):
                        failures.append(
                            f"{role} {phase}: insufficient weather extent"
                        )
                    phase_evidence = {
                        "phase": phase,
                        "start": begin.isoformat(),
                        "end": finish.isoformat(),
                        "steps": len(actual_brackets),
                        "expected_steps": len(expected_now),
                        "weather_hours": weather_hours,
                    }
                    rewinds = list(WEATHER_REWIND.finditer(phase_log))
                    rebuilt = list(WEATHER_REBUILT.finditer(phase_log))
                    # The first trial directly follows spin-up. Later
                    # trials and the replay restart an earlier hour.
                    expected_rewinds = int(phase not in {"spinup", "trial-0"})
                    if (
                        len(rewinds) != expected_rewinds
                        or len(rebuilt) != expected_rewinds
                    ):
                        failures.append(
                            f"{role} {phase}: missing or extra weather rewind"
                        )
                    elif expected_rewinds:
                        previous_step = begin - STEP
                        previous_hour = previous_step.replace(minute=0)
                        rewind_time, *rebuild_bracket = (
                            datetime.strptime(
                                stamp, "%Y-%m-%d %H:%M:%S.%f"
                            ).replace(tzinfo=UTC)
                            for stamp in (
                                *rewinds[0].groups(),
                                *rebuilt[0].groups(),
                            )
                        )
                        if (
                            rewind_time != begin
                            or rebuild_bracket
                            != [
                                previous_step,
                                previous_hour,
                                previous_hour + HOUR,
                            ]
                            or not model_steps
                            or not rewinds[0].end()
                            < rebuilt[0].start()
                            < model_steps[0].start()
                        ):
                            failures.append(
                                f"{role} {phase}: bad weather rebuild endpoint"
                            )
                        # Read both files per hour from the prior UTC
                        # day through the restart boundary.
                        rebuild_log = phase_log[
                            rewinds[0].end() : rebuilt[0].start()
                        ]
                        rebuild_start = max(
                            start,
                            begin.replace(hour=0, minute=0) - 24 * HOUR,
                        )
                        expected_hours = [
                            f"{rebuild_start + offset * HOUR:%Y%m%d%H}"
                            for offset in range(
                                (begin - rebuild_start) // HOUR + 1
                            )
                        ]
                        reads = re.findall(
                            rf"(?m)^Storing to supermarket [^\n]* multitime: "
                            rf"{re.escape(str(weather))}/(\d{{10}})"
                            r"\.(ml|sfc)[ \t]*$",
                            rebuild_log,
                        )
                        for suffix in ("ml", "sfc"):
                            read_hours = list(
                                dict.fromkeys(
                                    hour
                                    for hour, ext in reads
                                    if ext == suffix
                                )
                            )
                            if read_hours != expected_hours:
                                failures.append(
                                    f"{role} {phase}: missing {suffix} data"
                                )
                        if MODEL_STEP.search(
                            rebuild_log
                        ) or WEATHER_BRACKET.search(rebuild_log):
                            failures.append(
                                f"{role} {phase}: model advanced in rebuild"
                            )
                        phase_evidence["rewind_start"] = (
                            rewind_time.isoformat()
                        )
                        phase_evidence["rebuild_through"] = rebuild_bracket[
                            0
                        ].isoformat()
                        phase_evidence["rebuild_file_reads"] = reads
                    weather_phases.append(phase_evidence)
            run_evidence["weather_phases"] = weather_phases
            if (
                role == "weather-rewind"
                and len(tape_plans) < MIN_WEATHER_TRIALS
            ):
                failures.append(
                    f"{role}: multi-trial long weather window not exercised"
                )
            if role in tail_roles or role == "weather-rewind":
                markers = list(
                    re.finditer(r"Prepare TLA step, ind_step:\s*(\d+)", log)
                )
                step_events = []
                for marker_index, marker in enumerate(markers):
                    next_start = (
                        markers[marker_index + 1].start()
                        if marker_index + 1 < len(markers)
                        else len(log)
                    )
                    step_log = log[marker.end() : next_start]
                    step_events.append(
                        (
                            int(marker[1]),
                            step_log.count("Storing emission massmap to TLA"),
                            step_log.count(
                                "Restoring emission massmap from TLA"
                            ),
                        )
                    )
                forecast_steps = (case_end - case_da_begin) // STEP
                expected_events: list[tuple[int, int, int]] = []
                for evaluation in range(len(tape_lifecycles)):
                    trial_steps = (
                        assimilation_steps if evaluation else forecast_steps
                    )
                    expected_events.extend(
                        (index, int(evaluation == 0), int(evaluation > 0))
                        for index in range(1, trial_steps + 1)
                    )
                expected_events.extend(
                    (index, 0, 1) for index in range(1, forecast_steps + 1)
                )
                run_evidence["trajectory"] = {
                    "analysis_steps": assimilation_steps,
                    "forecast_steps": forecast_steps,
                    "events": step_events,
                    "expected_events": expected_events,
                }
                if step_events != expected_events:
                    failures.append(f"{role}: incomplete trajectory coverage")

            if role in {"base", "instant", "boundary"}:
                stats = OBS_STATS.findall(log)
                for purpose, definitions in windows.items():
                    found = [row for row in stats if row[0] == purpose]
                    expected_means = expected_by_purpose[purpose]
                    source_replay = callback_by_purpose[purpose]
                    if len(found) != 1 or int(found[0][1]) != len(definitions):
                        message = (
                            f"BLOCKED A11 {role}: no {purpose} predictions"
                        )
                        raise AssertionError(message)
                    _, _, low, high, mean = found[0]
                    final_files = sorted(
                        (model_case / "iteration").glob(
                            f"obs_final_{purpose.lower()}da_*.in_situ"
                        )
                    )
                    if len(final_files) != 1:
                        message = f"BLOCKED A11 {role}: no {purpose} dump"
                        raise AssertionError(message)
                    lines = (
                        final_files[0].read_text(encoding="utf-8").splitlines()
                    )
                    obs_dump = [
                        row.split() for row in lines if not row.startswith("#")
                    ]
                    if len(obs_dump) != len(definitions) or any(
                        len(row) != DUMP_COLUMNS for row in obs_dump
                    ):
                        message = f"A11 {role}: invalid {purpose} final dump"
                        raise AssertionError(message)
                    rounded = []
                    observed_values = observed_by_purpose[purpose]
                    for row, (stamp, duration), site, observed in zip(
                        obs_dump,
                        definitions,
                        stations_by_purpose[purpose],
                        observed_values,
                        strict=True,
                    ):
                        stamp_parts = [*map(int, row[2:5]), float(row[5])]
                        expected_parts = [
                            stamp.year,
                            stamp.month,
                            stamp.day,
                            stamp.hour,
                        ]
                        if (
                            row[0] != site
                            or not row[1].startswith(SPECIES)
                            or stamp_parts != expected_parts
                        ):
                            message = f"A11 {role}: bad {purpose} station/time"
                            raise AssertionError(message)
                        # The dump rounds duration to 0.01 hours; allow
                        # the two possible nearest values for a tie.
                        dump_duration = round(duration, 2)
                        half_rounding = 0.0051 if role == "boundary" else 0
                        if not np.allclose(
                            [float(row[6]), float(row[-1])],
                            [
                                duration if half_rounding else dump_duration,
                                OBS_SIGMA**2,
                            ],
                            rtol=0,
                            atol=[half_rounding, 0],
                        ):
                            message = f"A11 {role}: bad {purpose} interval"
                            raise AssertionError(message)
                        if not np.isclose(
                            float(row[-3]), observed, rtol=0.005
                        ):
                            message = (
                                f"A11 {role}: bad {purpose} observation value"
                            )
                            raise AssertionError(message)
                        rounded.append(float(row[-2]))
                    precise = (
                        [float(mean)]
                        if len(definitions) == 1
                        else [float(low), float(high)]
                    )
                    logged_eval = EVAL_COST.findall(log)
                    if len(logged_eval) != 1:
                        message = f"A11 {role}: missing evaluation cost"
                        raise AssertionError(message)
                    logged_cost = float(
                        obs_cost if purpose == "ASSIM" else logged_eval[0]
                    )
                    assignments = []
                    for ordering in set(permutations(precise)):
                        if not np.allclose(
                            ordering, rounded, rtol=0.005, atol=0.001
                        ):
                            continue
                        residual = np.array(ordering) - observed_values
                        recomputed = float(
                            0.5 * np.sum((residual / OBS_SIGMA) ** 2)
                        )
                        if np.isclose(
                            recomputed, logged_cost, rtol=3e-5, atol=1e-7
                        ):
                            assignments.append(ordering)
                    if len(assignments) != 1:
                        message = (
                            f"A11 {role}: {purpose} dump and cost cannot be"
                            " matched uniquely"
                        )
                        raise AssertionError(message)
                    measured = assignments[0]
                    run_evidence[purpose] = {
                        "utc_end_duration_h": [
                            [stamp.isoformat(), hours]
                            for stamp, hours in definitions
                        ],
                        "measured_grains_per_m3": measured,
                        "physical_trapezoid": expected_means,
                        "legacy_callback_prediction": source_replay,
                        "legacy_callback_absolute_errors": [
                            None if old is None else abs(model_value - old)
                            for model_value, old in zip(
                                measured, source_replay, strict=True
                            )
                        ],
                    }
                    for model_value, reference, (stamp, duration) in zip(
                        measured, expected_means, definitions, strict=True
                    ):
                        tolerance = max(
                            ABS_OBS_TOL, REL_OBS_TOL * abs(reference)
                        )
                        if abs(model_value - reference) > tolerance:
                            failures.append(
                                f"{role} {purpose} {duration} h {stamp}: "
                                f"model {model_value:.6g}, "
                                f"ref {reference:.6g}, "
                                f"tolerance {tolerance:.6g} grains/m3"
                            )

            iteration_dir = model_case / "iteration"
            background_files = sorted(
                iteration_dir.glob("background_da_*.grads")
            )
            control_files = sorted(iteration_dir.glob("control_da_*_00.grads"))
            gradient_files = sorted(
                iteration_dir.glob("gradient_da_*_00.grads")
            )
            loaded = []
            for group in (background_files, control_files, gradient_files):
                if len(group) != 1:
                    message = (
                        f"BLOCKED A11 {role}: missing unique field {group}"
                    )
                    raise AssertionError(message)
                field_path = group[0]
                field_ctl = field_path.with_suffix(".grads.ctl")
                field_description = field_path.with_suffix(".grads.super_ctl")
                if not field_ctl.is_file() or not field_description.is_file():
                    message = f"A11 {role}: incomplete GrADS {field_path}"
                    raise AssertionError(message)
                ctl = field_ctl.read_text(encoding="utf-8")
                description = field_description.read_text(encoding="utf-8")
                grid = re.findall(
                    r"(?mi)^([XY])DEF\s+(\d+)\s+LINEAR\s+(\S+)\s+(\S+)",
                    ctl,
                )
                if (
                    "OPTIONS LITTLE_ENDIAN" not in ctl
                    or "quantity_short_name = ems_scale" not in description
                    or not SUBSTANCE.search(description)
                    or len(grid) != len((lon, lat))
                ):
                    message = f"A11 {role}: invalid GrADS {field_path}"
                    raise AssertionError(message)
                for (_, length, origin, increment), coordinate in zip(
                    grid, (lon, lat), strict=True
                ):
                    reference_axis = float(origin) + float(
                        increment
                    ) * np.arange(int(length))
                    if (
                        reference_axis.shape != coordinate.shape
                        or not np.allclose(
                            reference_axis, coordinate, rtol=0, atol=COORD_TOL
                        )
                    ):
                        message = f"A11 {role}: misaligned GrADS {field_path}"
                        raise AssertionError(message)
                field = np.fromfile(field_path, dtype="<f4").astype(float)
                undef = UNDEF.search(ctl)
                if (
                    field.size != NX * NY
                    or not np.isfinite(field).all()
                    or undef is None
                    or np.any(
                        np.isclose(field, float(undef[1]), rtol=1e-6, atol=0)
                    )
                ):
                    message = f"A11 {role}: invalid iteration field {group[0]}"
                    raise AssertionError(message)
                loaded.append(field.reshape(NY, NX))
            background, control, gradient = loaded[0], loaded[1], loaded[2]
            if not np.all(background == 1) or not np.array_equal(
                control, background
            ):
                failures.append(
                    f"{role}: background or initial control differs from 1"
                )
            grad_fields[role] = gradient - background
            if role == "clipped-gradient":
                # The oversized covariance proposes a negative raw
                # factor at the sole emitting cell. Its physical field
                # is zero, so the observation
                # cost is flat and the gradient consists solely of the
                # background derivative. Its physical-space dump must
                # equal the raw trial field, including negative values.
                trial_fields = []
                for field_prefix in ("control", "gradient"):
                    candidates = sorted(
                        iteration_dir.glob(f"{field_prefix}_da_*_01.grads")
                    )
                    if len(candidates) != 1:
                        message = f"A11 {role}: missing trial {field_prefix}"
                        raise AssertionError(message)
                    trial_fields.append(
                        np.fromfile(candidates[0], dtype="<f4")
                        .astype(float)
                        .reshape(NY, NX)
                    )
                raw_control, raw_gradient = trial_fields[0], trial_fields[1]
                clipped_target = float(raw_control[iy, ix])
                zero_cost = float(
                    0.5
                    * np.sum(
                        (np.array(observed_by_purpose["ASSIM"]) / OBS_SIGMA)
                        ** 2
                    )
                )
                assimilation_stats = [
                    row for row in OBS_STATS.findall(log) if row[0] == "ASSIM"
                ]
                if (
                    len(cost_rows) != MIN_MATCHING_STEPS
                    or cost_rows[1][0] != "1"
                    or len(assimilation_stats) != MIN_MATCHING_STEPS
                    or int(assimilation_stats[1][1]) != len(windows["ASSIM"])
                ):
                    message = f"A11 {role}: missing trial cost or statistics"
                    raise AssertionError(message)
                if (
                    clipped_target >= -REPLAY_ATOL
                    or not np.isclose(
                        float(cost_rows[1][1]),
                        zero_cost,
                        rtol=3e-5,
                        atol=1e-10,
                    )
                    or not np.allclose(
                        list(map(float, assimilation_stats[1][2:])),
                        0,
                        rtol=0,
                        atol=1e-10,
                    )
                    or not np.allclose(
                        raw_control, raw_gradient, rtol=1e-6, atol=1e-6
                    )
                ):
                    failures.append(f"{role}: clipped observation gradient")
                run_evidence["clipped_gradient"] = {
                    "raw_target_control": clipped_target,
                    "expected_observation_cost": zero_cost,
                    "actual_observation_cost": float(cost_rows[1][1]),
                    "gradient_minus_background_max": float(
                        np.max(np.abs(raw_gradient - raw_control))
                    ),
                }
            if role in optimization_roles and len(WRITTEN.findall(log)) == 1:
                picked = Path(WRITTEN.findall(log)[0])
                selected_fields = sorted(
                    iteration_dir.glob(f"control_da_*_{applied:02}.grads")
                )
                if (
                    picked.is_file()
                    and len(selected_fields) == 1
                    and picked.resolve().is_relative_to(model_case)
                ):
                    analyses[role] = np.fromfile(picked, dtype="<f4").astype(
                        float
                    )
                    expected = np.fromfile(
                        selected_fields[0], dtype="<f4"
                    ).astype(float)
                    if analyses[role].size != NX * NY or not np.array_equal(
                        analyses[role], expected
                    ):
                        failures.append(
                            f"{role}: wrong selected analysis field"
                        )
                else:
                    failures.append(f"{role}: missing selected analysis field")

        # Quarter-hour output records the forward or selected replay.
        quarter_hour_flux = {}
        quarter_hour_concentration = {}
        actual_times = set()
        for output_path in sorted((model_case / "hourly").glob("*.nc4")):
            with Dataset(output_path) as nc:
                time = nc.variables["time"]
                dates = num2date(
                    time[:],
                    time.units,
                    time.calendar,
                    only_use_cftime_datetimes=False,
                )
                concentration = next(
                    variable
                    for name, variable in nc.variables.items()
                    if name.startswith(f"cnc_{SPECIES}_m22")
                )
                emission = next(
                    variable
                    for name, variable in nc.variables.items()
                    if name.startswith(f"emf_{SPECIES}_m22")
                )
                for axis, coordinate in (("lon", lon), ("lat", lat)):
                    if not np.allclose(
                        nc.variables[axis][:],
                        coordinate,
                        rtol=0,
                        atol=COORD_TOL,
                    ):
                        message = (
                            f"A11 {role}: wrong {axis} grid in {output_path}"
                        )
                        raise AssertionError(message)
                vertical = concentration.dimensions[1]
                if (
                    concentration.units != "number/m3"
                    or emission.units != "number/m2s"
                    or not np.isclose(nc.variables[vertical][0], GROUND_LEVEL)
                    or emission.shape[1:] != (NY, NX)
                ):
                    message = f"A11 {role}: wrong output units, level, or grid"
                    raise AssertionError(message)
                for index, raw_stamp in enumerate(np.atleast_1d(dates)):
                    stamp = raw_stamp.replace(tzinfo=UTC)
                    if (
                        stamp in actual_times
                        or not start <= stamp <= case_end
                        or (stamp - start) % STEP
                    ):
                        message = f"A11 {role}: invalid output time {stamp}"
                        raise AssertionError(message)
                    actual_times.add(stamp)
                    flux = np.ma.filled(emission[index], np.nan)
                    ground = float(
                        np.ma.filled(
                            concentration[index, 0, iy, site_x], np.nan
                        )
                    )
                    if (
                        not np.isfinite(flux).all()
                        or np.any(flux < 0)
                        or not np.isfinite(ground)
                        or ground < 0
                    ):
                        message = f"A11 {role}: invalid output at {stamp}"
                        raise AssertionError(message)
                    amount = float(flux[iy, ix])
                    flux[iy, ix] = 0
                    if np.any(flux != 0):
                        message = f"A11 {role}: off-target emission at {stamp}"
                        raise AssertionError(message)
                    if stamp <= spinup_end and (amount != 0 or ground != 0):
                        message = (
                            f"A11 {role}: nonzero initial pollen at {stamp}"
                        )
                        raise AssertionError(message)
                    quarter_hour_flux[stamp] = amount
                    quarter_hour_concentration[stamp] = ground
                    if role == "reference":
                        concentrations[stamp] = ground
                        baseline_flux[stamp] = amount
        expected_times = {
            start + index * STEP
            for index in range((case_end - start) // STEP + 1)
        }
        if actual_times != expected_times:
            failures.append(
                f"{role}: quarter-hour output incomplete ({len(actual_times)})"
            )
            if role == "reference":
                message = f"BLOCKED A11: incomplete reference in {case}"
                raise AssertionError(message)
        if role == "reference":
            in_flower = [
                value
                for stamp, value in concentrations.items()
                if stamp >= spinup_end
            ]
            if not np.any(in_flower) or np.ptp(in_flower) <= ABS_OBS_TOL:
                message = (
                    "BLOCKED A11: missing varying positive station signal"
                )
                raise AssertionError(message)
            (case / "station.json").write_text(
                json.dumps(
                    {
                        stamp.isoformat(): value
                        for stamp, value in concentrations.items()
                    }
                )
                + "\n",
                encoding="utf-8",
            )
        else:
            scale = 1 + epsilon
            if role in analyses:
                scale = max(0, float(analyses[role].reshape(NY, NX)[iy, ix]))
            differences = [
                abs(value - baseline_flux[stamp] * scale)
                for stamp, value in quarter_hour_flux.items()
            ]
            if not np.allclose(
                list(quarter_hour_flux.values()),
                [baseline_flux[stamp] * scale for stamp in quarter_hour_flux],
                rtol=REPLAY_RTOL,
                atol=REPLAY_ATOL,
            ):
                failures.append(
                    f"{role}: incorrect target-cell emission scaling"
                )
            run_evidence["flux_difference_max"] = max(differences, default=0.0)
            reference_replay = [
                concentrations[stamp] * scale
                for stamp in quarter_hour_concentration
            ]
            replay_signal = list(quarter_hour_concentration.values())
            if not np.allclose(
                replay_signal,
                reference_replay,
                rtol=REPLAY_RTOL,
                atol=REPLAY_ATOL,
            ):
                failures.append(f"{role}: incorrect replay concentration")
            replay_concentration_error = float(
                np.max(np.abs(np.array(replay_signal) - reference_replay))
            )
            run_evidence["replay_concentration_difference_max"] = (
                replay_concentration_error
            )
            if role in covariance_roles:
                # Source reports are at midstep; flux outputs use the
                # right interval endpoint. Check the raw source before
                # control and the actual injected mass after control.
                replay_markers = list(REPLAY_MARKER.finditer(log))
                if len(replay_markers) != 1:
                    message = f"A11 {role}: missing unique replay marker"
                    raise AssertionError(message)
                final_log = log[replay_markers[0].end() :]
                step_mass: dict[str, dict[datetime, float]] = {}
                for mass_tag in ("__src", "__scaled_src"):
                    pattern = re.compile(
                        rf"{SPECIES}\S*{mass_tag} "
                        rf"(\d{{4}}-\d{{2}}-\d{{2}} \d{{2}}:\d{{2}}):"
                        rf"(\d+\.\d+)\s+({NUMBER})"
                    )
                    mass_by_step: dict[datetime, float] = {}
                    for day_minute, seconds, grains in pattern.findall(
                        final_log
                    ):
                        endpoint = (
                            datetime.fromisoformat(day_minute).replace(
                                tzinfo=UTC
                            )
                            + timedelta(seconds=float(seconds))
                            + STEP / 2
                        )
                        if endpoint in mass_by_step:
                            message = (
                                f"A11 {role}: duplicate {mass_tag} {endpoint}"
                            )
                            raise AssertionError(message)
                        mass_by_step[endpoint] = float(grains)
                    step_mass[mass_tag] = mass_by_step
                replay_times = {
                    stamp
                    for stamp in quarter_hour_flux
                    if stamp > case_da_begin
                }
                positive_reference_times = {
                    stamp for stamp in replay_times if baseline_flux[stamp] > 0
                }
                # The legacy source reporter omits exactly zero steps;
                # the scaled diagnostic reports every step explicitly.
                if (
                    set(step_mass["__scaled_src"]) != replay_times
                    or not positive_reference_times.issubset(
                        step_mass["__src"]
                    )
                    or not set(step_mass["__src"]).issubset(replay_times)
                ):
                    message = (
                        f"A11 {role}: incomplete source or scaled mass log"
                    )
                    raise AssertionError(message)
                ordered_times = sorted(replay_times)
                cell_area = (
                    2
                    * EARTH_RADIUS
                    * np.sin(np.deg2rad(DX) / 2)
                    * np.cos(np.deg2rad(lat[iy]))
                    * EARTH_RADIUS
                    * np.deg2rad(DY)
                )
                timestep_area = cell_area * STEP.total_seconds()
                raw_log = np.array(
                    [
                        step_mass["__src"].get(stamp, 0.0)
                        for stamp in ordered_times
                    ]
                )
                scaled_log = np.array(
                    [
                        step_mass["__scaled_src"][stamp]
                        for stamp in ordered_times
                    ]
                )
                raw_reference = np.array(
                    [
                        baseline_flux[stamp] * timestep_area
                        for stamp in ordered_times
                    ]
                )
                actual_output_mass = np.array(
                    [
                        quarter_hour_flux[stamp] * timestep_area
                        for stamp in ordered_times
                    ]
                )
                raw_times_scale = raw_log * scale
                mass_comparisons = (
                    (
                        "unscaled log vs independent reference",
                        raw_log,
                        raw_reference,
                    ),
                    (
                        "scaled log vs selected control",
                        scaled_log,
                        raw_times_scale,
                    ),
                    (
                        "scaled log vs actual NetCDF flux",
                        scaled_log,
                        actual_output_mass,
                    ),
                )
                diagnostics = {}
                for label, mass_actual, mass_expected in mass_comparisons:
                    delta = np.abs(mass_actual - mass_expected)
                    mass_tolerance = np.maximum(
                        G5_MASS_ATOL, G5_MASS_RTOL * np.abs(mass_expected)
                    )
                    diagnostics[label] = {
                        "max_step_error": float(np.max(delta)),
                        "total_error": abs(
                            float((mass_actual - mass_expected).sum())
                        ),
                    }
                    total_tolerance = max(
                        G5_MASS_ATOL,
                        G5_MASS_RTOL * abs(float(mass_expected.sum())),
                    )
                    if (
                        not np.isfinite(mass_actual).all()
                        or np.any(delta > mass_tolerance)
                        or diagnostics[label]["total_error"] > total_tolerance
                    ):
                        failures.append(
                            f"{role}: {label} outside G5 tolerance"
                        )
                if np.isclose(scale, 1, rtol=0, atol=REPLAY_ATOL):
                    failures.append(f"{role}: no nonunit replay scale tested")
                run_evidence["post_scale_mass"] = {
                    "scale": scale,
                    "cell_area_m2": float(cell_area),
                    "steps": len(ordered_times),
                    "unscaled_reference_total": float(raw_reference.sum()),
                    "unscaled_log_total": float(raw_log.sum()),
                    "scaled_log_total": float(scaled_log.sum()),
                    "actual_flux_total": float(actual_output_mass.sum()),
                    "max_error_by_comparison": diagnostics,
                    "tolerance": [G5_MASS_ATOL, G5_MASS_RTOL],
                }
                (case / "source-mass-comparison.json").write_text(
                    json.dumps(
                        [
                            {
                                "interval_end_utc": stamp.isoformat(),
                                "raw_log": float(raw),
                                "scaled_log": float(post),
                                "unscaled_reference": float(ref),
                                "expected_scaled": float(scaled),
                                "output_mass": float(output),
                            }
                            for stamp, raw, post, ref, scaled, output in zip(
                                ordered_times,
                                raw_log,
                                scaled_log,
                                raw_reference,
                                raw_times_scale,
                                actual_output_mass,
                                strict=True,
                            )
                        ],
                        indent=2,
                    )
                    + "\n",
                    encoding="utf-8",
                )
            if role in tail_roles:
                tail_times = [
                    stamp
                    for stamp in sorted(quarter_hour_flux)
                    if analysis_end < stamp <= case_end
                ]
                expected_tail_count = (case_end - analysis_end) // STEP
                if len(tail_times) != expected_tail_count or (
                    expected_tail_count
                    and not any(
                        baseline_flux[stamp] > 0 for stamp in tail_times
                    )
                ):
                    failures.append(
                        f"{role}: incomplete or zero emission tail"
                    )
                run_evidence["tail"] = {
                    "analysis_end": analysis_end.isoformat(),
                    "forecast_end": case_end.isoformat(),
                    "steps": len(tail_times),
                    "positive_flux_steps": sum(
                        baseline_flux[stamp] > 0 for stamp in tail_times
                    ),
                    "scale": scale,
                    "maximum_concentration_difference": (
                        replay_concentration_error
                    ),
                }

        manifest_path.write_text(
            json.dumps(result, indent=2) + "\n", encoding="utf-8"
        )

    # A longer forecast must preserve the original window's cost,
    # gradient and selected control.
    failures.extend(
        f"tail: changed assimilation {key}"
        for key in ("cost_evaluations", "gradient_norms", "selections")
        if outputs["tail"][key] != outputs["tail-control"][key]
    )
    if (
        not np.allclose(
            grad_fields["tail"],
            grad_fields["tail-control"],
            rtol=1e-6,
            atol=1e-9,
        )
        or not tail_roles.issubset(analyses)
        or not np.array_equal(analyses["tail"], analyses["tail-control"])
    ):
        failures.append("tail: original window gradient or control changed")

    if not np.allclose(
        grad_fields["weather-rewind"],
        grad_fields["correlated"],
        rtol=GRAD_TOL,
        atol=1e-8,
    ):
        failures.append(
            "weather-rewind: zero-pollen extension changed first gradient"
        )

    correlated = grad_fields["correlated"]
    diagonal = float(correlated[iy, ix])
    if not np.isclose(
        diagonal, COV_STDEV**2 * adjoint, rtol=GRAD_TOL, atol=1e-8
    ):
        failures.append(
            "correlated: wrong centre variance from gradient response"
        )
    kernel = []
    dx_m = (
        2
        * EARTH_RADIUS
        * np.sin(np.deg2rad(DX) / 2)
        * np.cos(np.deg2rad(lat[NY // 2 - 1]))
    )
    dy_m = EARTH_RADIUS * np.deg2rad(DY)
    for axis, line, centre_index, spacing in (
        ("x", correlated[iy, :], ix, dx_m),
        ("y", correlated[:, ix], iy, dy_m),
    ):
        direction = 1 if len(line) - centre_index >= centre_index else -1
        lower_index = int(RHO_METRES // spacing)
        offsets = np.array([lower_index, lower_index + 1])
        if diagonal == 0:
            failures.append(f"correlated: missing {axis} gradient response")
            continue
        ratios = line[centre_index + direction * offsets] / diagonal
        if np.any(ratios <= 0):
            failures.append(
                f"correlated: nonpositive {axis} gradient response"
            )
            continue
        measured_kernel = float(
            np.exp(
                np.interp(
                    RHO_METRES**2, (offsets * spacing) ** 2, np.log(ratios)
                )
            )
        )
        kernel.append(
            {
                "axis": axis,
                "at_100_km": measured_kernel,
                "goal": float(np.exp(-1)),
            }
        )
        if not np.isclose(measured_kernel, np.exp(-1), rtol=GRAD_TOL, atol=0):
            failures.append(
                f"correlated: {axis} value at 100 km is {measured_kernel}"
            )
    result["covariance"] = {"kernel": kernel, "centre_gradient": diagonal}
    if failures:
        result["failures"] = failures
        manifest_path.write_text(
            json.dumps(result, indent=2) + "\n", encoding="utf-8"
        )
        message = f"A11: {'; '.join(failures)}. Evidence: {manifest_path}"
        raise AssertionError(message)

result["status"] = "PASS"
manifest_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
sys.stdout.write(f"{acceptance} PASS: {manifest_path}\n")
