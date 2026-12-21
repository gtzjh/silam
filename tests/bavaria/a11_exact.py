"""Independent forward/cost differences for the exact V5 adjoint."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from datetime import timedelta
from datetime import timezone
import hashlib
from itertools import starmap
import json
import os
from pathlib import Path
import re
import shutil
from string import Template
import subprocess  # ruff: ignore[suspicious-subprocess-import]
import sys
import tempfile

from netCDF4 import Dataset
from netCDF4 import num2date
import numpy as np

NX, NY = 120, 80
YEAR = 2020
SPECIES = "POLLEN_BIRCH"
STEP = timedelta(minutes=15)
HOUR = timedelta(hours=1)
UTC = timezone.utc
EPSILONS = (0.01, 0.005, 0.0025)
SIGMA = 6.0
GRAD_TOL = 0.01
COST_TOL = 0.001
MIN_SIGNAL = 1e-10
GRADIENT_RECORD_RTOL = 8 * np.finfo(np.float32).eps
GRADIENT_RECORD_COLUMNS = 3
NATIVE_FIXED_MIN, NATIVE_FIXED_MAX = np.float32(1e-6), 1e6
MIN_PASSES = 2
MASS_INVENTORY_COLUMNS = 7
CPU_COUNT = 4
INTERIOR_FRACTION = 0.99
EAST_LONGITUDE = 13
NEARBY_CELLS_SQUARED = 9
RTOL, ATOL = 1e-4, 1e-6
COORD_TOL = 5e-6
STATION_OFFSET_DEG = 0.05 / 4
LON = 8.525 + 0.05 * np.arange(NX)
LAT = 47.025 + 0.05 * np.arange(NY)
LEVELS = [25, 100, 350, 1050, 2550, 5050]
NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?"
COST = re.compile(
    rf"Iter\s+0:\s+\[obs\]\s*\+\s*\[b_emis\]\s*=\s*"
    rf"({NUMBER})\s*\+\s*({NUMBER})\s*=\s*({NUMBER})"
)
CONTROL_GRADIENT_HEADER = re.compile(
    rf"# exact_v5_control_gradient count=\s*(\d+)\s+xscale=\s*({NUMBER})"
)
GRADIENT_LOG = re.compile(
    rf"(?m)^[ \t]*4DVAR: \|\|grad\|\|[ \t]*=[ \t]*({NUMBER})[ \t]*$"
)
LOG_FILE = re.compile(
    r"(?m)^[ \t]*(?:Log file|Keeping log file):[ \t]*([^\n]+)"
)
SERIAL_BANNER = re.compile(r"(?m)^[ \t]*Serial version[ \t]*$")
FALLBACK = re.compile(
    r"fallback\s+to\s+background|reverting\s+to\s+background|"
    r"all assimilations failed|requested step is beyond the trajectory|"
    r"abnormal termination ABNO|L-BFGS-B had an error",
    re.IGNORECASE,
)
TRACE = re.compile(r"Exact V5 trace (record|replay)\s+(\d+)\s+([0-9A-F]{32})")
TAPE_FORWARD = re.compile(
    r"Exact V5 tape forward complete: steps=(\d+) allocated bytes=(\d+)"
)
TAPE_REVERSE = re.compile(r"Exact V5 adjoint steps completed:\s*(\d+)")
TAPE_CLOSED = re.compile(
    r"Exact V5 tape closed: planned steps=(\d+) recorded=(\d+) "
    r"reverse reads=(\d+) peak allocated bytes=(\d+)"
)
MASS_REPORT = re.compile(
    r"Cloud time: (\d{4}-\d{2}-\d{2} \d{2}:\d{2}):(\d+\.\d+)"
    r"[ \t]*,[^\n]*\n[^\n]*InAir[^\n]*\n\s*POLLEN_BIRCH\S* +([^\n]+)"
)
FIELDS = {
    "cnc": "number/m3",
    "emf": "number/m2s",
    "dd": "number/m2/s",
    "wd": "number/m2/s",
}


def require(condition: object, message: object) -> None:
    """Fail even if Python is invoked with optimization."""
    if not condition:
        raise AssertionError(message)


def read_gradient_norms(
    runtime_log: str, stdout_runtime: str
) -> tuple[float, float]:
    """Read the unique norms and check native log rounding."""
    native_norms = GRADIENT_LOG.findall(runtime_log)
    stdout_norms = GRADIENT_LOG.findall(stdout_runtime)
    require(
        len(native_norms) == len(stdout_norms) == 1,
        "Missing unique initial gradient norm in both logs",
    )
    reported_norm = float(stdout_norms[0])
    require(
        np.isfinite(reported_norm) and reported_norm > 0,
        "Invalid initial gradient norm",
    )
    # msg_real4 uses PRINT* on stdout and F15.7 or E15.7 in the native
    # log. Check its exact rounded value while using stdout precision.
    native_precision_norm = np.float32(reported_norm)
    native_format = (
        ".7f"
        if NATIVE_FIXED_MIN < native_precision_norm < NATIVE_FIXED_MAX
        else ".6e"
    )
    native_logged_norm = float(native_norms[0])
    np.testing.assert_equal(
        native_logged_norm,
        float(format(native_precision_norm, native_format)),
        "Native gradient norm differs from the rounded stdout norm",
    )
    return native_logged_norm, reported_norm


def read_control_gradient(
    grads_path: Path,
    raw_field: np.ndarray,
    background_field: np.ndarray,
    runtime_log: str,
    stdout_runtime: str,
) -> tuple[np.ndarray, dict[str, object]]:
    """Validate the unshifted and legacy optimizer gradients."""
    diagnostic = grads_path.with_name(
        grads_path.name + ".control-gradient.txt"
    )
    with diagnostic.open(encoding="utf-8") as gradient_stream:
        header = CONTROL_GRADIENT_HEADER.fullmatch(
            gradient_stream.readline().strip()
        )
        if header is None:
            message = (
                f"Invalid control-gradient diagnostic header: {diagnostic}"
            )
            raise AssertionError(message)
        count = int(header[1])
        xscale = float(header[2])
        entries = np.loadtxt(
            gradient_stream, dtype=float, comments=None, ndmin=2
        )
    require(count == NX * NY, "Unexpected optimizer gradient dimension")
    require(
        entries.shape == (count, GRADIENT_RECORD_COLUMNS),
        "Incomplete optimizer gradient rows",
    )
    require(np.isfinite(entries).all(), "Nonfinite optimizer gradient")
    np.testing.assert_array_equal(entries[:, 0], np.arange(1, count + 1))
    require(np.isfinite(xscale) and xscale > 0, "Invalid optimizer xscale")
    np.testing.assert_allclose(
        xscale,
        np.float32(100) / np.sqrt(np.float32(count)),
        rtol=GRADIENT_RECORD_RTOL,
        atol=0,
    )
    unshifted = entries[:, 1].reshape(NY, NX)
    optimizer = entries[:, 2].reshape(NY, NX)
    # The unshifted vector is native default real. L-BFGS divides by
    # the default-real xscale before conversion to optimizer precision.
    native_gradient = unshifted.astype(np.float32)
    np.testing.assert_array_equal(unshifted, native_gradient)
    np.testing.assert_allclose(
        optimizer,
        native_gradient / np.float32(xscale),
        rtol=GRADIENT_RECORD_RTOL,
        atol=0,
    )
    native_logged_norm, reported_norm = read_gradient_norms(
        runtime_log, stdout_runtime
    )
    computed_norm = float(np.linalg.norm(unshifted))
    np.testing.assert_allclose(
        computed_norm, reported_norm, rtol=GRADIENT_RECORD_RTOL, atol=0
    )
    # Identity covariance, unit physical background, and zero initial
    # increment imply that GrADS is the rounded sum of background and g.
    np.testing.assert_array_equal(
        raw_field, background_field.astype(np.float32) + native_gradient
    )
    with diagnostic.open("rb") as gradient_stream:
        diagnostic_hash = hashlib.file_digest(
            gradient_stream, "sha256"
        ).hexdigest()
    details = {
        "path": str(diagnostic),
        "sha256": diagnostic_hash,
        "count": count,
        "xscale": xscale,
        "native_logged_norm": native_logged_norm,
        "stdout_logged_norm": reported_norm,
        "unshifted_norm": computed_norm,
        "optimizer_norm": float(np.linalg.norm(optimizer)),
        "max_legacy_rounding_error": float(
            np.max(np.abs((raw_field - background_field) - unshifted))
        ),
    }
    return unshifted, details


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--scenario", required=True, choices=("dry", "wet", "era5")
)
parser.add_argument("--a10-manifest", type=Path)
parser.add_argument("--exp1-hourly", type=Path)
args = parser.parse_args()
source = Path(os.environ["S"]).resolve()
runs = Path(os.environ["R"]).resolve()
data = Path(os.environ["D"]).resolve()
binary = Path(os.environ["BIN"]).resolve()
require(
    Path.cwd() == source,
    "A11 exact: Path.cwd() == source",
)
checks = runs / "checks/A11"
checks.mkdir(parents=True, exist_ok=True)
evidence = Path(tempfile.mkdtemp(prefix=f"exact-{args.scenario}-", dir=checks))
manifest_path = evidence / "manifest.json"
result: dict[str, object] = {
    "acceptance": "A11 exact",
    "scenario": args.scenario,
    "status": "BLOCKED",
}
manifest_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
sys.stdout.write(f"A11 exact evidence {evidence}\n")
sys.stdout.flush()

code_sha = os.environ["CODE_SHA"]
model_code_sha = os.environ.get("A11_MODEL_CODE_SHA", code_sha)
require(re.fullmatch(r"[0-9a-f]{40}", code_sha), "Invalid test commit SHA")
require(
    re.fullmatch(r"[0-9a-f]{40}", model_code_sha),
    "Invalid binary build commit SHA",
)
commands = (
    (["git", "rev-parse", "HEAD"], code_sha),
    (["git", "diff", "--exit-code", "HEAD", "--"], ""),
    (
        [
            "git",
            "diff",
            "--exit-code",
            model_code_sha,
            code_sha,
            "--",
            "source",
            "build",
            "ini",
        ],
        "",
    ),
    (["sha256sum", "-c", str(runs / "binary.sha256")], f"{binary}: OK"),
)
for verification, expected_stdout in commands:
    verified = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
        verification,
        check=True,
        capture_output=True,
        text=True,
    )
    require(
        verified.stdout.strip() == expected_stdout,
        "Model binary or source identity differs from the approved run",
    )
result["code_sha"] = code_sha
result["model_code_sha"] = model_code_sha

cpu_spec = os.environ["A11_CPUSET"]
affinity = sorted(os.sched_getaffinity(0))
require(
    len(affinity) >= CPU_COUNT and len(affinity) % CPU_COUNT == 0,
    "Assign a whole number of four-CPU model workers",
)
require(
    affinity == sorted(map(int, cpu_spec.split(","))),
    "A11 exact: affinity == sorted(map(int, cpu_spec.split(',')))",
)
cpu_groups = [
    affinity[i : i + CPU_COUNT] for i in range(0, len(affinity), CPU_COUNT)
]
taskset = shutil.which("taskset")
require(taskset is not None, "taskset unavailable")
thread_limits = {
    key: os.environ.get(key)
    for key in (
        "OMP_NUM_THREADS",
        "OMP_THREAD_LIMIT",
        "OPENBLAS_NUM_THREADS",
        "BLIS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    )
}
require(
    list(thread_limits.values()) == ["4", "4", "1", "1", "1", "1"],
    "Unexpected OpenMP or numerical-library thread limits",
)
gnu_time = Path(
    os.environ.get("GNU_TIME", str(data / "runtime/gnu-time/bin/time"))
)
require(
    os.access(gnu_time, os.X_OK),
    "A11 exact: os.access(gnu_time, os.X_OK)",
)
require(
    os.access(binary, os.X_OK),
    "A11 exact: os.access(binary, os.X_OK)",
)

mask_path = data / "inputs/birch" / str(YEAR) / "mask.nc"
with Dataset(mask_path) as nc:
    require(
        nc.getncattr("year") == YEAR,
        "A11 exact: nc.getncattr('year') == YEAR",
    )
    require(
        nc.getncattr("species") == SPECIES,
        "A11 exact: nc.getncattr('species') == SPECIES",
    )
    np.testing.assert_allclose(nc["lon"][:], LON, rtol=0, atol=COORD_TOL)
    np.testing.assert_allclose(nc["lat"][:], LAT, rtol=0, atol=COORD_TOL)
    mask = np.ma.filled(nc["birch_fraction"][0], np.nan)
    state = np.ma.filled(nc["state_fraction"][0], np.nan)
require(
    np.isfinite(mask).all(),
    "A11 exact: np.isfinite(mask).all()",
)
require(
    np.isfinite(state).all(),
    "A11 exact: np.isfinite(state).all()",
)
require(
    np.all((mask >= 0) & (mask <= 1)),
    "A11 exact: np.all((mask >= 0) & (mask <= 1))",
)
eligible = (
    (state > INTERIOR_FRACTION) & (mask > 0) & (mask < 1 / (1 + max(EPSILONS)))
)
start = datetime(YEAR, 3, 1, tzinfo=UTC)
if args.scenario == "era5":
    # Find flowering onset from the accepted independent EXP1 output.
    # The chosen cells must have emitted exactly zero in the preheat.
    weather = data / "inputs/era5" / str(YEAR)
    exp1 = args.exp1_hourly or runs / str(YEAR) / "EXP1/hourly"
    prior = np.zeros((NY, NX), dtype=bool)
    selected = []
    for hourly in sorted(exp1.glob("*.nc4")):
        with Dataset(hourly) as nc:
            name = next(
                name
                for name in nc.variables
                if name.startswith(f"emf_{SPECIES}_m22")
            )
            flux = np.ma.filled(nc[name][:], np.nan)
            require(
                np.isfinite(flux).all(),
                "A11 exact: np.isfinite(flux).all()",
            )
            require(
                np.all(flux >= 0),
                "A11 exact: np.all(flux >= 0)",
            )
            maximum = flux.max(axis=0)
            available = eligible & ~prior & (maximum > 0)
            if np.count_nonzero(available) >= MIN_PASSES:
                # Select two positive sources on the same onset day.
                order = np.argsort(np.where(available, maximum, 0).ravel())
                selected = [
                    tuple(map(int, np.unravel_index(i, mask.shape)))
                    for i in order[-2:]
                ]
                times = nc["time"]
                onset_stamps = np.asarray(
                    num2date(
                        times[:],
                        times.units,
                        times.calendar,
                        only_use_cftime_datetimes=False,
                    )
                )
                spinup_end = (
                    onset_stamps[0]
                    .replace(tzinfo=UTC)
                    .replace(hour=0, minute=0, second=0, microsecond=0)
                    - HOUR
                )
                end = spinup_end + 72 * HOUR
                break
            prior |= maximum > 0
    require(
        selected,
        "No two un-emitted cells with flowering onset in EXP1",
    )
else:
    require(
        args.a10_manifest is not None,
        "A11 exact: args.a10_manifest is not None",
    )
    a10 = json.loads(args.a10_manifest.read_text(encoding="utf-8"))
    require(
        a10["status"] == "PASS",
        "A11 exact: a10['status'] == 'PASS'",
    )
    require(
        datetime.fromisoformat(a10["start"]) == start,
        "A11 exact: datetime.fromisoformat(a10['start']) == start",
    )
    weather = args.a10_manifest.parent / f"weather-{args.scenario}"
    spinup_end = start + 120 * HOUR
    end = datetime.fromisoformat(a10["stop"]) - HOUR
    # Two independent interior-source cells, close enough to mix in an
    # advected plume. Use an eastern pair to exercise domain outflow.
    eastern = np.where(eligible & (LON[None, :] > EAST_LONGITUDE), mask, 0)
    first = tuple(map(int, np.unravel_index(eastern.argmax(), mask.shape)))
    radius = np.indices(mask.shape) - np.array(first)[:, None, None]
    separation = np.sum(radius**2, axis=0)
    nearby = np.where(
        eligible & (separation > 0) & (separation <= NEARBY_CELLS_SQUARED),
        mask,
        0,
    )
    second = tuple(map(int, np.unravel_index(nearby.argmax(), mask.shape)))
    selected = [first, second]
    require(
        eastern[first] > 0,
        "A11 exact: eastern[first] > 0",
    )
    require(
        nearby[second] > 0,
        "A11 exact: nearby[second] > 0",
    )
require(
    start < spinup_end < end,
    "A11 exact: start < spinup_end < end",
)
require(
    len(set(selected)) == MIN_PASSES,
    "A11 exact: len(set(selected)) == MIN_PASSES",
)
sparse_mask = np.zeros_like(mask)
for cell in selected:
    sparse_mask[cell] = mask[cell]
# Earlier independent reference runs identified zero-signal stations.
# Use nearby plume cells while retaining both original source controls
# and the independently chosen hourly peak for the instantaneous anchor.
first_y, first_x = selected[0]
third = (first_y, min(NX - 1, first_x + 2))
if args.scenario == "era5":
    second_site = selected[1]
    previous_station = third
    third = (first_y, first_x - 1)
    fixture_basis = {
        "previous_station": previous_station,
        "replacement_station": third,
        "metric": "hourly peak, grains/m3",
        "previous_signal": 0.0,
        "replacement_signal": 0.0728697851300,
        "reference_peak_utc": "2020-03-23T18:00:00+00:00",
    }
else:
    second_site = (first_y, first_x + 1)
    require(second_site not in selected, "Expected a non-source plume cell")
    fixture_basis = {
        "previous_station": selected[1],
        "replacement_station": second_site,
        "metric": "same 24-hour mean, grains/m3",
        "previous_signal": 0.0,
        "replacement_signal": (
            1.86015873029828 if args.scenario == "dry" else 1.326922238891996
        ),
        "positive_nodes": 97 if args.scenario == "dry" else 82,
        "total_nodes": 97,
    }
    if third in selected:
        third = (first_y, first_x - 1)
sites = [selected[0], second_site, third]
result["earlier_reference_station_basis"] = fixture_basis
require(len(set(sites)) == len(sites), "Duplicate station locations")
windows = [(end - HOUR, 48), (end, 24), (end, 0)]
require(
    all(stop - duration * HOUR >= spinup_end for stop, duration in windows),
    "An observation window extends outside the assimilation window",
)
window_seconds = [
    np.array(
        [
            (stamp - start).total_seconds()
            for stamp in (
                [stop]
                if not duration
                else [
                    stop - duration * HOUR + i * STEP
                    for i in range(duration * 4 + 1)
                ]
            )
        ]
    )
    for stop, duration in windows
]

input_paths = [
    mask_path,
    *(
        data / "inputs/static" / name
        for name in ("phys.sfc", "c4_frac.nc", "irrigated_area.nc")
    ),
]
input_paths.extend(
    weather / f"{start + offset * HOUR:%Y%m%d%H}.{ext}"
    for offset in range(-1, (end - start) // HOUR + 2)
    for ext in ("ml", "sfc")
)
if args.a10_manifest is not None:
    input_paths.append(args.a10_manifest)
input_hashes = {}
for member in [binary, *input_paths]:
    with member.open("rb") as stream:
        input_hashes[str(member)] = hashlib.file_digest(
            stream, "sha256"
        ).hexdigest()
result.update(
    start=start.isoformat(),
    spinup_end=spinup_end.isoformat(),
    end=end.isoformat(),
    inputs=input_hashes,
    cpu_groups=cpu_groups,
    cpus=affinity,
    thread_limits=thread_limits,
    sources=[
        {"cell": cell, "fraction": float(mask[cell])} for cell in selected
    ],
    sites=sites,
    windows=[(stamp.isoformat(), duration) for stamp, duration in windows],
)
manifest_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

ref_template = (source / "ini/DA_ref.ctrl").read_text(encoding="utf-8")
da_template = (source / "ini/DA_iter_birch.ctrl").read_text(encoding="utf-8")
for exact_key in ("exact_v5_adjoint", "exact_v5_trace"):
    da_template = re.sub(
        rf"(?m)^[ \t]*{exact_key}\s*=[^\n]*\n",
        "",
        da_template,
    )
da_template = da_template.replace(
    "END_LIST = DATA_ASSIMILATION",
    "   exact_v5_adjoint = YES\n   exact_v5_trace = YES\n"
    "END_LIST = DATA_ASSIMILATION",
)
src_template = Template(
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
require(
    replacements == 1,
    "A11 exact: replacements == 1",
)
covariance = (
    (source / "ini/cov_birch.ini")
    .read_text(encoding="utf-8")
    .replace(
        "correlation_method = decomposition",
        "correlation_method = none",
    )
    .replace("stdev_const = 31.6227766", "stdev_const = 1")
)
require(
    "correlation_method = none" in covariance,
    "A11 exact: 'correlation_method = none' in covariance",
)
require(
    "stdev_const = 1\n" in covariance,
    "A11 exact: 'stdev_const = 1\\n' in covariance",
)

# Independent directions in the two source cells. No perturbed run uses
# an adjoint or the tangent-linear emission trajectory.
directions = {"mixed": (1.0, -0.45), "second": (0.0, 1.0)}
require(
    np.linalg.matrix_rank(np.array(list(directions.values()))) == MIN_PASSES,
    "The test directions are linearly dependent",
)
cases: list[tuple[str, tuple[float, ...]]] = [
    ("reference", (0.0, 0.0)),
    ("exact", (0.0, 0.0)),
]
for name, vector in directions.items():
    for epsilon in EPSILONS:
        for sign in (-1, 1):
            role = f"{name}-{'minus' if sign < 0 else 'plus'}-{epsilon:g}"
            cases.append(
                (
                    role,
                    tuple(sign * epsilon * component for component in vector),
                )
            )
outputs: dict[str, object] = {}
costs: dict[str, float] = {}
reference_files: dict[datetime, Path] = {}
observations = np.zeros(len(sites))
gradient = np.zeros(mask.shape)
failures = []


def prepare_case(case_role: str, change_vector: tuple[float, ...]) -> Path:
    """Render an isolated model input case."""
    case_path = evidence / case_role
    case_path.mkdir()
    (case_path / "hourly").mkdir()
    (case_path / "iteration").mkdir()
    run_mask = sparse_mask.copy()
    for source_cell, change_amount in zip(
        selected, change_vector, strict=True
    ):
        run_mask[source_cell] *= 1 + change_amount
    require(
        np.all((run_mask >= 0) & (run_mask <= 1)),
        "A11 exact: np.all((run_mask >= 0) & (run_mask <= 1))",
    )
    mask_file = case_path / "mask.nc"
    shutil.copyfile(mask_path, mask_file)
    with Dataset(mask_file, "r+") as mask_nc:
        mask_nc["birch_fraction"][0] = run_mask
    out_file = case_path / "output_config_pollen.ini"
    out_file.write_text(instantaneous, encoding="utf-8")
    rendered = {
        "Y": str(YEAR),
        "E": f"A11_exact_{case_role}",
        "S": str(source),
        "C": str(case_path),
        "R": str(runs),
        "D": str(data),
        "DOY": "61",
        "CORR": f"TEST_FIELD pollen_corr_{SPECIES}_m22 SURFACE_LEVEL 1.0",
    }
    src_text = src_template.substitute(rendered).replace(
        str(mask_path), str(mask_file)
    )
    (case_path / "source.ini").write_text(src_text, encoding="utf-8")
    ctl_text = Template(
        da_template if case_role == "exact" else ref_template
    ).substitute(rendered)
    ctl_text = (
        ctl_text.replace(str(data / "inputs/era5" / str(YEAR)), str(weather))
        .replace(
            f"{YEAR} 7 1 0 0 0.",
            f"{end:%Y %m %d %H %M} 0.",
        )
        .replace("output_time_step = 1 hr", "output_time_step = 15 min")
        .replace(
            str(source / "ini/output_config_pollen.ini"),
            str(out_file),
        )
    )
    if case_role == "exact":
        cov_file = case_path / "cov.ini"
        cov_file.write_text(covariance, encoding="utf-8")
        # The model uses floor on default-real grid coordinates. Put a
        # synthetic station a quarter cell inside its intended grid.
        (case_path / "stations.prn").write_text(
            "".join(
                f"station = AX{index} {LAT[iy] + STATION_OFFSET_DEG:.8f} "
                f"{LON[ix] + STATION_OFFSET_DEG:.8f} 0 AX{index}\n"
                for index, (iy, ix) in enumerate(sites)
            )
            + f"station = AXE {LAT[sites[0][0]] + STATION_OFFSET_DEG:.8f} "
            f"{LON[sites[0][1]] + STATION_OFFSET_DEG:.8f} 0 AXE\n",
            encoding="utf-8",
        )
        record_lines = [
            f"AX{index} {SPECIES} {stamp:%Y %m %d %H} "
            f"{duration} {obs:.9g} {SIGMA:g}\n"
            for index, ((stamp, duration), obs) in enumerate(
                zip(windows, observations, strict=True)
            )
        ]
        (case_path / "assim.ts").write_text(
            "".join(record_lines), encoding="utf-8"
        )
        (case_path / "eval.ts").write_text(
            record_lines[0].replace("AX0 ", "AXE ", 1), encoding="utf-8"
        )
        duration_hours = (end - spinup_end) // HOUR
        settings = {
            "first_analysis_time": f"{spinup_end:%Y %m %d %H %M} 0.",
            "last_analysis_time": f"{spinup_end:%Y %m %d %H %M} 0.",
            "assimilation_window": f"{duration_hours} hr",
            "interval_between_assimilations": f"{duration_hours} hr",
            "station_list": str(case_path / "stations.prn"),
            "obs_data_assim": f"cnc number {case_path / 'assim.ts'}",
            "obs_data_eval": f"cnc number {case_path / 'eval.ts'}",
            "cov_setup_emission": str(cov_file),
            "max_iterations": "0",
        }
        for key, value in settings.items():
            ctl_text, changed = re.subn(
                rf"(?m)^([ \t]*{key}\s*=)[^\n]*", rf"\g<1> {value}", ctl_text
            )
            require(
                changed == 1,
                key,
            )
    ctl_file = case_path / "case.ctrl"
    ctl_file.write_text(ctl_text, encoding="utf-8")
    return case_path


def execute_lane(model_cases: list[Path], cpus: list[int]) -> None:
    """Run model cases on one reserved four-CPU group."""
    for model_case in model_cases:
        command = [
            str(taskset),
            "-c",
            ",".join(map(str, cpus)),
            str(gnu_time),
            "-v",
            str(binary),
            str(model_case / "case.ctrl"),
        ]
        began = datetime.now(tz=UTC)
        with (
            (model_case / "run.log").open("x", encoding="utf-8") as stdout,
            (model_case / "resources.log").open(
                "x", encoding="utf-8"
            ) as stderr,
        ):
            completed = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
                command,
                cwd=model_case,
                stdout=stdout,
                stderr=stderr,
                check=False,
            )
        execution = {
            "command": command,
            "cpus": cpus,
            "started_utc": began.isoformat(),
            "finished_utc": datetime.now(tz=UTC).isoformat(),
            "exit": completed.returncode,
        }
        (model_case / "execution.json").write_text(
            json.dumps(execution, indent=2) + "\n", encoding="utf-8"
        )


# The independent reference fixes observations before any gradient or
# perturbed cost is computed. All subsequent runs are independent.
for phase in (cases[:1], cases[1:]):
    prepared = list(starmap(prepare_case, phase))
    with ThreadPoolExecutor(max_workers=len(cpu_groups)) as executor:
        futures = [
            executor.submit(execute_lane, prepared[i :: len(cpu_groups)], cpus)
            for i, cpus in enumerate(cpu_groups)
        ]
        for future in futures:
            future.result()
    for role, change in phase:
        case = evidence / role
        run_evidence = json.loads(
            (case / "execution.json").read_text(encoding="utf-8")
        )
        run_evidence["change"] = change
        outputs[role] = run_evidence
        result["cases"] = outputs
        manifest_path.write_text(
            json.dumps(result, indent=2) + "\n", encoding="utf-8"
        )
        require(run_evidence["exit"] == 0, case)
        # The pre-runtime section contains a compile-time Git diff.
        stdout_text = (case / "run.log").read_text(
            encoding="utf-8", errors="replace"
        )
        stdout_banners = list(SERIAL_BANNER.finditer(stdout_text))
        require(len(stdout_banners) == 1, "Missing unique stdout runtime")
        native = LOG_FILE.findall(stdout_text[stdout_banners[0].end() :])
        require(len(native) == 1, "Missing unique native log name")
        log_path = (case / native[0].strip()).resolve()
        require(
            log_path.is_file() and log_path.is_relative_to(case),
            "Invalid native log path",
        )
        log = log_path.read_text(encoding="utf-8", errors="replace")
        runtime_banners = list(SERIAL_BANNER.finditer(log))
        require(len(runtime_banners) == 1, "Missing unique native runtime")
        log = log[runtime_banners[0].end() :]
        require(
            not FALLBACK.search(log),
            case,
        )
        run_evidence["native_log"] = str(log_path)
        if role == "exact":
            steps = (end - spinup_end) // STEP
            forward = TAPE_FORWARD.findall(log)
            reverse = TAPE_REVERSE.findall(log)
            closed = TAPE_CLOSED.findall(log)
            require(len(forward) == 1, "Missing unique recorded forward")
            require(len(reverse) == 1, "Missing unique exact reverse")
            require(len(closed) == 1, "Missing unique closed tape")
            require(int(forward[0][0]) == steps, "Incomplete forward tape")
            require(int(reverse[0]) == steps, "Incomplete exact adjoint")
            require(
                [int(value) for value in closed[0][:3]] == [steps] * 3,
                "Inconsistent tape counters",
            )
            require(
                int(forward[0][1]) > 0 and int(closed[0][3]) > 0,
                "No allocated tape bytes",
            )
            traces = TRACE.findall(log)
            records = [
                (int(k), signature)
                for phase_name, k, signature in traces
                if phase_name == "record"
            ]
            replays = [
                (int(k), signature)
                for phase_name, k, signature in traces
                if phase_name == "replay"
            ]
            require(
                [k for k, _ in records] == list(range(1, steps + 1)),
                "Incomplete or repeated recorded step fingerprints",
            )
            require(
                records == replays, "Physical recorded/replay state differs"
            )
            run_evidence["tape"] = {
                "steps": steps,
                "allocated_bytes": int(forward[0][1]),
                "peak_bytes": int(closed[0][3]),
                "state_fingerprints": records,
            }
            rows = COST.findall(log)
            require(
                len(rows) == 1,
                case,
            )
            native_cost, background_cost, total_cost = map(float, rows[0])
            require(
                native_cost > 0,
                "A11 exact: native_cost > 0",
            )
            require(
                background_cost == 0,
                "A11 exact: background_cost == 0",
            )
            require(
                native_cost == total_cost,
                "A11 exact: native_cost == total_cost",
            )
            fields = []
            for pattern in (
                "background_da_*.grads",
                "control_da_*_00.grads",
                "gradient_da_*_00.grads",
            ):
                paths = sorted((case / "iteration").glob(pattern))
                require(
                    len(paths) == 1,
                    pattern,
                )
                values = np.fromfile(paths[0], dtype="<f4").astype(float)
                require(
                    values.size == NX * NY,
                    "A11 exact: values.size == NX * NY",
                )
                require(
                    np.isfinite(values).all(),
                    "A11 exact: np.isfinite(values).all()",
                )
                fields.append(values.reshape(NY, NX))
            background, control, raw_gradient = fields[0], fields[1], fields[2]
            require(
                np.all(background == 1),
                "A11 exact: np.all(background == 1)",
            )
            require(
                np.array_equal(control, background),
                "A11 exact: np.array_equal(control, background)",
            )
            legacy_gradient = raw_gradient - background
            gradient, gradient_record = read_control_gradient(
                paths[0],
                raw_gradient,
                background,
                log,
                stdout_text[stdout_banners[0].end() :],
            )
            require(
                np.all(legacy_gradient[sparse_mask == 0] == 0),
                "Nonzero legacy gradient outside emitting cells",
            )
            require(
                np.all(gradient[sparse_mask == 0] == 0),
                "Nonzero unshifted gradient outside emitting cells",
            )
            run_evidence["native_cost"] = native_cost
            run_evidence["control_gradient_diagnostic"] = gradient_record
            run_evidence["legacy_gradient_at_sources"] = [
                float(legacy_gradient[cell]) for cell in selected
            ]
            run_evidence["gradient_at_sources"] = [
                float(gradient[cell]) for cell in selected
            ]

        else:
            require(
                not TAPE_FORWARD.search(log), "Independent forward used tape"
            )
        if role == "reference":
            budgets = MASS_REPORT.findall(log)
            final_reports = [
                row
                for stamp, second, row in budgets
                if stamp == f"{end:%Y-%m-%d %H:%M}"
                and np.isclose(float(second), 0, atol=0, rtol=0)
            ]
            require(
                bool(final_reports), "Missing final boundary mass inventory"
            )
            inventory = np.fromstring(final_reports[-1], sep=" ")
            require(
                inventory.size == MASS_INVENTORY_COLUMNS
                and np.isfinite(inventory).all(),
                "Malformed final mass inventory",
            )
            require(
                inventory[4] == 0, "Positive incoming mass in zero-inflow case"
            )
            if args.scenario in {"dry", "wet"}:
                require(
                    inventory[3] > 0,
                    "No actual boundary outflow in controlled case",
                )
            run_evidence["final_mass_inventory"] = inventory.tolist()

        # Read each time and grid point. Reference and exact replay must
        # agree in all four fields, including zeros. Perturbation flux
        # must be scaled exactly in the intended cells and nowhere else.
        concentrations = {}
        totals = dict.fromkeys(FIELDS, 0.0)
        for path in sorted((case / "hourly").glob("*.nc4")):
            with Dataset(path) as nc:
                np.testing.assert_allclose(
                    nc["lon"][:], LON, atol=COORD_TOL, rtol=0
                )
                np.testing.assert_allclose(
                    nc["lat"][:], LAT, atol=COORD_TOL, rtol=0
                )
                time = nc["time"]
                dates = num2date(
                    time[:],
                    time.units,
                    time.calendar,
                    only_use_cftime_datetimes=False,
                )
                stamps = [
                    stamp.replace(tzinfo=UTC) for stamp in np.asarray(dates)
                ]
                arrays = {}
                for prefix, units in FIELDS.items():
                    name = next(
                        name
                        for name in nc.variables
                        if name.startswith(f"{prefix}_{SPECIES}_m22")
                    )
                    variable = nc[name]
                    require(
                        variable.units == units,
                        "A11 exact: variable.units == units",
                    )
                    array = np.ma.filled(variable[:], np.nan)
                    require(
                        np.isfinite(array).all(),
                        "A11 exact: np.isfinite(array).all()",
                    )
                    require(
                        np.all(array >= 0),
                        "A11 exact: np.all(array >= 0)",
                    )
                    arrays[prefix] = array
                    totals[prefix] += float(array.sum(dtype=np.float64))
                    if prefix == "cnc":
                        np.testing.assert_allclose(
                            nc[variable.dimensions[1]][:],
                            LEVELS,
                            atol=COORD_TOL,
                            rtol=0,
                        )
                require(
                    arrays["cnc"].shape == (len(stamps), len(LEVELS), NY, NX),
                    "Incorrect concentration dimensions",
                )
                require(
                    arrays["emf"].shape == (len(stamps), NY, NX),
                    "A11 exact: arrays['emf'].shape == (len(stamps), NY, NX)",
                )
                require(
                    arrays["dd"].shape
                    == arrays["wd"].shape
                    == arrays["emf"].shape,
                    "Incorrect deposition dimensions",
                )
                for index, stamp in enumerate(stamps):
                    require(
                        stamp not in concentrations,
                        "A11 exact: stamp not in concentrations",
                    )
                    require(
                        start <= stamp <= end,
                        "A11 exact: start <= stamp <= end",
                    )
                    sample = arrays["cnc"][index, 0]
                    concentrations[stamp] = [
                        float(sample[cell]) for cell in sites
                    ]
                    if stamp <= spinup_end:
                        require(
                            not np.any(arrays["cnc"][index])
                            and not np.any(arrays["emf"][index]),
                            (role, stamp),
                        )
                day = stamps[0]
                if role == "reference":
                    require(
                        day not in reference_files,
                        "A11 exact: day not in reference_files",
                    )
                    reference_files[day] = path
                else:
                    with Dataset(reference_files[day]) as ref:
                        np.testing.assert_array_equal(
                            nc["time"][:], ref["time"][:]
                        )
                        require(
                            nc["time"].units == ref["time"].units,
                            "A11 exact: nc['time'].units == ref['time'].units",
                        )
                        for prefix in FIELDS:
                            name = next(
                                name
                                for name in ref.variables
                                if name.startswith(f"{prefix}_{SPECIES}_m22")
                            )
                            expected = np.asarray(ref[name][:])
                            if role == "exact":
                                np.testing.assert_array_equal(
                                    arrays[prefix], expected
                                )
                            elif prefix == "emf":
                                for cell, delta in zip(
                                    selected, change, strict=True
                                ):
                                    expected[:, cell[0], cell[1]] *= 1 + delta
                                np.testing.assert_allclose(
                                    arrays[prefix],
                                    expected,
                                    rtol=RTOL,
                                    atol=ATOL,
                                )
        expected_stamps = [
            start + i * STEP for i in range((end - start) // STEP + 1)
        ]
        require(
            sorted(concentrations) == expected_stamps,
            "A11 exact: sorted(concentrations) == expected_stamps",
        )
        require(
            totals["emf"] > 0,
            "A11 exact: totals['emf'] > 0",
        )
        require(
            totals["dd"] > 0,
            "A11 exact: totals['dd'] > 0",
        )
        if args.scenario == "wet":
            require(
                totals["wd"] > 0,
                "Wet fixture failed to scavenge pollen",
            )
        elif args.scenario == "dry":
            require(
                totals["wd"] == 0,
                "Dry fixture contains wet deposition",
            )
        run_evidence["sum_of_output_values"] = totals
        sample_data = np.array(
            [concentrations[stamp] for stamp in expected_stamps]
        )
        seconds = np.array(
            [(stamp - start).total_seconds() for stamp in expected_stamps]
        )
        if role == "reference":
            # Choose the strongest hourly instant from the independent
            # forward trajectory before evaluating the adjoint.
            candidates = [
                i
                for i, stamp in enumerate(expected_stamps)
                if stamp >= spinup_end and stamp.minute == 0
            ]
            anchor = candidates[int(np.argmax(sample_data[candidates, 2]))]
            windows[2] = (expected_stamps[anchor], 0)
            window_seconds[2] = np.array([seconds[anchor]])
            result["windows"] = [
                (stamp.isoformat(), duration) for stamp, duration in windows
            ]
        means = []
        for index, coordinates in enumerate(window_seconds):
            values = np.interp(coordinates, seconds, sample_data[:, index])
            means.append(
                float(
                    values[0]
                    if len(values) == 1
                    else np.trapezoid(values, x=coordinates)
                    / (coordinates[-1] - coordinates[0])
                )
            )
        means_array = np.array(means)
        run_evidence["independent_means"] = means
        if role == "reference":
            # Use nonzero residuals of both signs from the reference.
            require(
                np.all(means_array > 0),
                means,
            )
            observations = (
                (means_array * [0.25, 0.5, 1.1])
                .astype(np.float32)
                .astype(float)
            )
            result["synthetic_observation_values"] = observations.tolist()
        cost = float(0.5 * np.sum(((means_array - observations) / SIGMA) ** 2))
        costs[role] = cost
        if role == "exact" and not np.isclose(
            cost, native_cost, rtol=COST_TOL, atol=1e-10
        ):
            failures.append(
                f"exact first cost {native_cost} != independent {cost}"
            )
        run_evidence["independent_cost"] = cost
        manifest_path.write_text(
            json.dumps(result, indent=2) + "\n", encoding="utf-8"
        )

comparisons = {}
for name, vector in directions.items():
    adjoint = sum(
        float(gradient[cell]) * component
        for cell, component in zip(selected, vector, strict=True)
    )
    checks_per_direction = []
    for epsilon in EPSILONS:
        lower = costs[f"{name}-minus-{epsilon:g}"]
        upper = costs[f"{name}-plus-{epsilon:g}"]
        numerical = (upper - lower) / (2 * epsilon)
        relative_error = abs(adjoint - numerical) / max(
            abs(adjoint), abs(numerical), MIN_SIGNAL
        )
        passed = (
            abs(numerical) > MIN_SIGNAL
            and numerical * adjoint > 0
            and relative_error <= GRAD_TOL
        )
        checks_per_direction.append(
            {
                "epsilon": epsilon,
                "J_minus": lower,
                "J_plus": upper,
                "central_difference": numerical,
                "relative_error": relative_error,
                "pass": passed,
            }
        )
    if sum(bool(entry["pass"]) for entry in checks_per_direction) < MIN_PASSES:
        failures.append(f"{name}: independent forward FD exceeds 1%")
    comparisons[name] = {
        "vector": vector,
        "adjoint": adjoint,
        "finite_differences": checks_per_direction,
    }
result["comparisons"] = comparisons
result["failures"] = failures
result["status"] = "FAIL" if failures else "PASS"
manifest_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
require(
    not failures,
    failures,
)
sys.stdout.write(f"A11 exact {args.scenario} PASS: {manifest_path}\n")
