"""Check the Bavarian birch controls and physical short runs."""

import argparse
from datetime import datetime
from datetime import timedelta
from datetime import timezone
import hashlib
from itertools import product
import json
import os
from pathlib import Path
import re
import shutil
import subprocess  # ruff: ignore[suspicious-subprocess-import]
import sys
import tempfile

import eccodes
from netCDF4 import Dataset
from netCDF4 import num2date
import numpy as np
from scipy.interpolate import RegularGridInterpolator

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("acceptance", choices=("A9", "A10"))
acceptance = parser.parse_args().acceptance
source = Path(os.environ["S"]).resolve()
data = Path(os.environ["D"]).resolve()
runs = Path(os.environ["R"]).resolve()
binary = Path(os.environ["BIN"]).resolve()
if Path.cwd() != source:
    message = f"Run {acceptance} from S: {source}"
    raise AssertionError(message)

checks = runs / "checks" / acceptance
checks.mkdir(parents=True, exist_ok=True)
programs = {}
for program in ("envsubst", "git", "sha256sum"):
    executable = shutil.which(program)
    if executable is None:
        message = f"BLOCKED {acceptance}: missing {program}"
        raise AssertionError(message)
    programs[program] = executable
evidence = Path(tempfile.mkdtemp(prefix="forward-", dir=checks))
sys.stdout.write(f"{acceptance} evidence: {evidence}\n")
sys.stdout.flush()

ctrl_path = source / "ini/DA_ref.ctrl"
src_path = source / "ini/src_pollen_birch.ini"
out_path = source / "ini/output_config_pollen.ini"
table_path = source / "ini/netcdf_name_table.silam"
for path in (ctrl_path, src_path, out_path, table_path):
    if not path.is_file():
        message = f"BLOCKED {acceptance}: missing {path}"
        raise AssertionError(message)

ctrl_template = ctrl_path.read_text(encoding="utf-8")
src_template = src_path.read_text(encoding="utf-8")
out_config = out_path.read_text(encoding="utf-8")
table = table_path.read_text(encoding="utf-8")
assignments = re.compile(r"^\s*([\w]+)[ \t]*=[ \t]*([^!#\r\n]*)", re.MULTILINE)
windows = re.compile(r"(?<!\w)[A-Za-z]:[\\/]")
leftover = re.compile(r"\$(?:\{|[A-Za-z_])")
DEFAULT_CORR = "TEST_FIELD pollen_corr_POLLEN_BIRCH_m22 SURFACE_LEVEL 1.0"
clock_step = timedelta(hours=1)
model_step = timedelta(minutes=15)
nx, ny = 120, 80
mnx, mny = 29, 21
DX = DY = 0.05
lon = 8.525 + DX * np.arange(nx)
lat = 47.025 + DY * np.arange(ny)
thickness = np.array([50, 100, 400, 1000, 2000, 3000])
levels = np.cumsum(thickness) - thickness / 2
COORDINATE_TOLERANCE = 5e-6
SPECIES = "POLLEN_BIRCH"
typed_years = (2020, 2021)
static = data / "inputs/static"
rendered: dict[tuple[int, str], tuple[str, str, Path]] = {}

# Render both years and forward modes before starting SILAM.
for year, experiment in product(typed_years, ("EXP1", "EXP3")):
    case = evidence / f"{year}-{experiment}"
    case.mkdir()
    doy = datetime(year, 3, 1, tzinfo=timezone.utc).timetuple().tm_yday
    mask_path = data / "inputs/birch" / str(year) / "mask.nc"
    correction = DEFAULT_CORR
    if experiment == "EXP3":
        correction = f"NETCDF:birch_corr {runs / str(year) / 'final_corr.nc'}"
    tokens = {
        "Y": str(year),
        "E": experiment,
        "DOY": str(doy),
        "D": str(data),
        "R": str(runs),
        "S": str(source),
        "C": str(case),
        "CORR": correction,
    }
    env = {**os.environ, **tokens}
    paths = (case / "case.ctrl", case / "source.ini")
    for template, output in zip(
        (ctrl_template, src_template), paths, strict=True
    ):
        process = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
            [programs["envsubst"], "$Y $E $D $R $S $C $DOY $CORR"],
            input=template,
            text=True,
            capture_output=True,
            check=True,
            env=env,
        )
        output.write_text(process.stdout, encoding="utf-8")

    ctrl, src = (path.read_text(encoding="utf-8") for path in paths)
    lines = [
        (key.lower(), " ".join(val.split()))
        for key, val in assignments.findall(ctrl + "\n" + src)
    ]
    settings = dict(lines)
    active = "\n".join(value for _, value in lines)
    unsafe = windows.search(active) or leftover.search(active)
    if unsafe:
        message = (
            f"{year} {experiment}: invalid rendered path or token {unsafe[0]}"
        )
        raise AssertionError(message)
    required = {
        "start_time": f"{year} 3 1 0 0 0.",
        "end_time": f"{year} 7 1 0 0 0.",
        "emission_source": f"EULERIAN {case / 'source.ini'}",
        "direction_in_time": "FORWARD",
        "simulation_type": "EULERIAN",
        "source_id": "NO_SOURCE_SPLIT",
        "time_step": "15 min",
        "meteo_time_step": "1 hr",
        "number_of_precipitation_fields": "2",
        "precipitation_low_limit": "0.1 mm/hr",
        "allow_zero_forecast_length": "YES",
        "lateral_boundary_type": "ZERO",
        "top_boundary_type": "ZERO",
        "wind_diagnostics": "topdown",
        "x_divisions": "1",
        "y_divisions": "1",
        "use_mpiio": "NO",
        "use_mpiio_netcdf": "NO",
        "use_lai": "DYNAMIC2",
        "abl_parameterization_method": "FULL_PARAM",
        "abl_height_method": "COMBINATION",
        "surface_resistance_method": "WES2013",
        "dry_deposition_scheme": "KS2011_TF",
        "wet_deposition_scheme": "2018_SCAVENGING",
        "max_scav_rate_depends_on": "HORIZONTAL_WIND",
        "output_time_step": "1 hr",
        "time_split": "DAILY_NEW_FILE",
        "variable_list": str(out_path),
        "template": f"{case}/hourly/%case_%y4%m2%d2",
        "grid_type": "lon_lat",
        "cloud_report_interval": "1",
        "ripening_method": "HEATSUM_LINEAR",
        "heatsum_type": "degree_day",
        "release_type": "exponential",
        "fade_in_function": "LINEAR",
        "fade_out_function": "LINEAR",
        "emitted_material": f"1 {SPECIES}",
        "precipitation_threshold": "0.5 mm/hr",
        "lowest_emission_injection_height": "1 m",
        "highest_emission_injection_height": "50 m",
    }
    for key, expected in required.items():
        actual = settings.get(key)
        if actual != expected:
            message = (
                f"{year} {experiment} {key} expected {expected!r}, got"
                f" {actual!r}"
            )
            raise AssertionError(message)
    if settings.get("output_format", settings.get("file_types")) != "NETCDF4":
        message = f"{year} {experiment}: require NetCDF4 output"
        raise AssertionError(message)
    numeric = {
        "nx": nx,
        "ny": ny,
        "lon_start": lon[0],
        "lat_start": lat[0],
        "dx": DX,
        "dy": DY,
        "climate_pollen_amt_per_m2": 1e8,
        "wind_speed_max_impact": 1.5,
    }
    for key, expected in numeric.items():
        if not np.isclose(float(settings[key]), expected, atol=1e-10, rtol=0):
            message = (
                f"{year} {experiment} {key} expected {expected}, got"
                f" {settings[key]}"
            )
            raise AssertionError(message)
    if not np.array_equal(
        np.fromstring(settings["layer_thickness"], sep=" "), thickness
    ):
        message = f"{year} {experiment}: invalid six-layer output"
        raise AssertionError(message)
    if not {"OUTPUT_LEVELS", "CUSTOM_LAYERS"} <= {
        value for key, value in lines if key == "vertical_method"
    }:
        message = (
            f"{year} {experiment}: require six layers in transport and output"
        )
        raise AssertionError(message)
    if any(
        key in settings
        for key in (
            "initialize_quantity",
            "initialization_file",
            "aerosol_dynamics",
            "transformation",
        )
    ):
        message = (
            f"{year} {experiment}: unexpected initial state or active"
            f" chemistry"
        )
        raise AssertionError(message)

    fields = [val for key, val in lines if key == "supplementary_file"]
    expected_fields = {
        f"NETCDF:birch_mask {mask_path}",
        correction,
        f"TEST_FIELD growth_start_dy_{SPECIES}_m22 SURFACE_LEVEL {doy}",
        f"TEST_FIELD hsum_cutoff_t_{SPECIES}_m22 SURFACE_LEVEL 276.65",
        f"TEST_FIELD start_hsum_th_{SPECIES}_m22 SURFACE_LEVEL 87",
        f"TEST_FIELD end_hsum_th_{SPECIES}_m22 SURFACE_LEVEL 169",
    }
    # Real-valued namelist fields allow trailing decimals.
    fields_normalized = {re.sub(r"(?<=\d)\.0?$", "", val) for val in fields}
    expected_fields = {
        re.sub(r"(?<=\d)\.0?$", "", val) for val in expected_fields
    }
    if (
        len(fields) != len(expected_fields)
        or fields_normalized != expected_fields
    ):
        message = (
            f"{year} {experiment}: wrong or duplicate pollen fields {fields}"
        )
        raise AssertionError(message)
    for key, wanted in (
        (
            "static_meteo_file",
            [
                f"GRIB {static / 'phys.sfc'}",
                f"NETCDF:c4_frac {static / 'c4_frac.nc'}",
                f"NETCDF:irrigated_area {static / 'irrigated_area.nc'}",
            ],
        ),
        (
            "dynamic_meteo_file",
            [
                f"GRIB {data}/inputs/era5/{year}/%y4%m2%d2%h2.{suffix}"
                for suffix in ("ml", "sfc")
            ],
        ),
    ):
        got = [value for line_key, value in lines if line_key == key]
        if sorted(wanted) != sorted(got):
            message = f"{year} {experiment} {key}: {got}"
            raise AssertionError(message)
    rendered[year, experiment] = (ctrl, src, case)

output_fields = {
    "2 concentration [FULL_INVENTORY] AVERAGE",
    "2 emission_flux [SOURCE_INVENTORY] AVERAGE %INTEGRATE_COLUMN",
    "2 drydep [TRANSPORT_INVENTORY] AVERAGE",
    "2 wetdep [TRANSPORT_INVENTORY] AVERAGE",
}
enabled = [
    " ".join(value.split())
    for key, value in assignments.findall(out_config)
    if key == "out_var" and not value.strip().startswith("0")
]
if set(enabled) != output_fields or len(enabled) != len(output_fields):
    message = f"Invalid or duplicate forward output requests: {enabled}"
    raise AssertionError(message)

for label, field, model_field in (
    ("birch_mask", "birch_fraction", "emis_mask"),
    ("birch_corr", "pollen_corr", "pollen_correction"),
):
    blocks = re.findall(
        rf"(?ms)^\s*LIST\s*=\s*{label}\s*$"
        rf"(.*?)^\s*END_LIST\s*=\s*{label}\s*$",
        table,
    )
    mapping = f"{field} {model_field} SURFACE_LEVEL -1 {SPECIES} 22e-6 -1 1 0"
    mapping_fields = {"title": label, "var": mapping}
    if len(blocks) != 1:
        message = f"Expected unique NetCDF mapping list {label}"
        raise AssertionError(message)
    mapped = {
        key: " ".join(value.split())
        for key, value in assignments.findall(blocks[0])
    }
    if any(mapped.get(name) != val for name, val in mapping_fields.items()):
        message = f"Invalid {label} NetCDF variable mapping: {mapped}"
        raise AssertionError(message)

PILOT_YEAR = 2020
start = datetime(PILOT_YEAR, 3, 1, tzinfo=timezone.utc)
pilot_stop = start + timedelta(days=1)
pilot_path = data / "pilot/era5" / str(PILOT_YEAR)
mask: dict[int, np.ndarray] = {}
state_mask: dict[int, np.ndarray] = {}
input_paths = {
    static / filename
    for filename in ("phys.sfc", "c4_frac.nc", "irrigated_area.nc")
}
for year in typed_years:
    path = data / "inputs/birch" / str(year) / "mask.nc"
    if not path.is_file():
        message = f"BLOCKED {acceptance}: missing A6 product {path}"
        raise AssertionError(message)
    input_paths.add(path)
    with Dataset(path) as nc:
        mask_var, state_var = (
            nc.variables[name] for name in ("birch_fraction", "state_fraction")
        )
        if (
            nc.getncattr("title") != "birch_mask"
            or nc.getncattr("year") != year
            or nc.getncattr("species") != SPECIES
            or mask_var.dimensions != ("time", "lat", "lon")
        ):
            message = f"{year} A6 mask metadata or dimensions differ"
            raise AssertionError(message)
        for name, expected_coordinate in (("lon", lon), ("lat", lat)):
            if not np.allclose(
                nc.variables[name][:],
                expected_coordinate,
                rtol=0,
                atol=COORDINATE_TOLERANCE,
            ):
                message = f"{year} A6 mask {name} grid differs"
                raise AssertionError(message)
        mask[year] = np.ma.filled(mask_var[0], np.nan)
        state_mask[year] = np.ma.filled(state_var[0], np.nan)
    values = mask[year]
    state = state_mask[year]
    if not (np.isfinite(values).all() and np.isfinite(state).all()):
        message = f"{year}: nonfinite state or birch fraction"
        raise AssertionError(message)
    if np.any(
        (values < 0) | (values > state) | ((state == 0) & (values != 0))
    ):
        message = f"{year}: source fractions exceed state coverage"
        raise AssertionError(message)

pilot_hours = [start + i * clock_step for i in range(-1, 25)]
MODEL_TEMPERATURE = 130
ml_parameters = (131, 132, MODEL_TEMPERATURE, 133, 246, 247)
sfc_parameters = (134, 167, 168, 165, 166, 142, 143, 164, 244, 141, 39, 67, 66)
hybrid = {
    (param, level) for param in ml_parameters for level in range(61, 138)
}
water = {142, 143}
scanned: dict[Path, int] = {}
pilot_fields: dict[tuple[datetime, int], np.ndarray] = {}
pilot_temperature: dict[tuple[datetime, int], np.ndarray] = {}
pilot_samples_at = {start + i * clock_step for i in (1, 12, 24)}
hybrid_coefficients = np.empty(0, dtype=np.float64)
pv_hash = None
L137_COEFFICIENTS = 276
HYBRID_A_LOG_TOLERANCE = 0.02
HYBRID_B_LOG_TOLERANCE = 2e-7
for stamp, suffix in product(pilot_hours, ("ml", "sfc")):
    path = pilot_path / f"{stamp:%Y%m%d%H}.{suffix}"
    if not path.is_file():
        message = f"BLOCKED {acceptance}: missing A4 pilot file {path}"
        raise AssertionError(message)
    input_paths.add(path)
    records: list[tuple[int, int]] = []
    with path.open("rb") as stream:
        while (handle := eccodes.codes_grib_new_from_file(stream)) is not None:
            param = eccodes.codes_get(handle, "paramId")
            level = eccodes.codes_get(handle, "level")
            records.append((param, level))
            required_grid = {
                "Ni": mnx,
                "Nj": mny,
                "longitudeOfFirstGridPointInDegrees": 8,
                "longitudeOfLastGridPointInDegrees": 15,
                "latitudeOfFirstGridPointInDegrees": 51.5,
                "latitudeOfLastGridPointInDegrees": 46.5,
                "validityDate": int(f"{stamp:%Y%m%d}"),
                "validityTime": int(f"{stamp:%H%M}"),
            }
            if any(
                eccodes.codes_get(handle, key) != value
                for key, value in required_grid.items()
            ):
                message = (
                    f"{path.name}: time or GRIB grid differs for"
                    f" {param}/{level}"
                )
                raise AssertionError(message)
            if suffix == "ml":
                pv = np.asarray(
                    eccodes.codes_get_array(handle, "pv"), dtype="<f4"
                )
                digest = hashlib.sha256(pv.tobytes()).hexdigest()
                if pv_hash is None:
                    pv_hash = digest
                    hybrid_coefficients = pv.astype(np.float64)
                if pv.size != L137_COEFFICIENTS or pv_hash != digest:
                    message = (
                        f"{path.name} {param}/{level}: inconsistent"
                        f" L137 coefficients"
                    )
                    raise AssertionError(message)
            if param in water and tuple(
                eccodes.codes_get(handle, k)
                for k in ("stepType", "startStep", "endStep")
            ) != ("accum", 0, 1):
                message = (
                    f"{path.name} {param}: precipitation must be a"
                    f" one-hour amount"
                )
                raise AssertionError(message)
            if suffix == "sfc" and param in {134, 167, *water}:
                pilot_fields[stamp, param] = eccodes.codes_get_values(
                    handle
                ).reshape(mny, mnx)[::-1]
            if (
                suffix == "ml"
                and param == MODEL_TEMPERATURE
                and stamp in pilot_samples_at
            ):
                pilot_temperature[stamp, level] = eccodes.codes_get_values(
                    handle
                ).reshape(mny, mnx)[::-1]
            eccodes.codes_release(handle)

    scanned[path] = len(records)
    if suffix == "ml" and (
        set(records) != hybrid or len(records) != len(hybrid)
    ):
        message = f"{path.name}: incomplete or duplicate hybrid fields"
        raise AssertionError(message)
    if suffix == "sfc" and sorted(param for param, _ in records) != sorted(
        sfc_parameters
    ):
        message = f"{path.name}: incomplete or duplicate surface fields"
        raise AssertionError(message)

code_sha = os.environ["CODE_SHA"]
inspection = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
    [programs["git"], "rev-parse", "HEAD"],
    check=True,
    capture_output=True,
    text=True,
)
if inspection.stdout.strip() != code_sha:
    message = f"BLOCKED {acceptance}: checked-out code differs from {code_sha}"
    raise AssertionError(message)
subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
    [programs["git"], "diff", "--exit-code", "HEAD", "--"], check=True
)
binary_check = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
    [programs["sha256sum"], "-c", str(runs / "binary.sha256")],
    check=True,
    capture_output=True,
    text=True,
)
with binary.open("rb") as stream:
    binary_sha = hashlib.file_digest(stream, "sha256").hexdigest()
if f"{binary}: OK" not in binary_check.stdout.splitlines():
    message = f"BLOCKED {acceptance}: checksum record does not identify BIN"
    raise AssertionError(message)

gnu_time = Path(
    os.environ.get("GNU_TIME", str(data / "runtime/gnu-time/bin/time"))
)
if not os.access(gnu_time, os.X_OK):
    message = f"BLOCKED {acceptance}: GNU time unavailable at {gnu_time}"
    raise AssertionError(message)

source_row = source_col = 0
WARM_AFTER_HOUR = 24
RELEASE_AFTER_HOUR = WARM_AFTER_HOUR + 4 * 24
WET_AFTER_HOUR = WARM_AFTER_HOUR + 6 * 24 + 6
FIXTURE_HOURS = WET_AFTER_HOUR + 6
FLOWERING_START = 87
INTERIOR_FRACTION = 0.99
LIQUID_CLOUD = 246
WET_LAYER_BOTTOM = 131
WET_LAYER_TOP = 100
stop = pilot_stop
cases = {"pilot": pilot_path, "meteo-readback": pilot_path}
if acceptance == "A10":
    stop = start + FIXTURE_HOURS * clock_step
    # Select an eastern Bavarian cell for measurable outflow.
    candidates = (state_mask[PILOT_YEAR] >= INTERIOR_FRACTION) & (
        mask[PILOT_YEAR] > 0
    )
    y_candidates, x_candidates = np.where(candidates)
    if x_candidates.size == 0:
        message = "A10: no interior Bavarian source cell"
        raise AssertionError(message)
    position = int(np.argmax(x_candidates))
    source_row, source_col = (
        int(y_candidates[position]),
        int(x_candidates[position]),
    )
    cases = {
        "zero": evidence / "weather-dry",
        "dry": evidence / "weather-dry",
        "wet": evidence / "weather-wet",
    }
    for root in tuple(dict.fromkeys(cases.values())):
        root.mkdir()
    month_day = range(-1, FIXTURE_HOURS + 1)
    weather = (cases["dry"], cases["wet"])
    for offset, suffix in product(month_day, ("ml", "sfc")):
        stamp = start + offset * clock_step
        # Keep the A4 GRIB format, grid and hybrid metadata.
        reference = pilot_path / f"{start:%Y%m%d%H}.{suffix}"
        item = f"{stamp:%Y%m%d%H}.{suffix}"
        with (
            reference.open("rb") as stream,
            (weather[0] / item).open("xb") as dry_stream,
            (weather[1] / item).open("xb") as wet_stream,
        ):
            while (
                handle := eccodes.codes_grib_new_from_file(stream)
            ) is not None:
                param = eccodes.codes_get(handle, "paramId")
                level = eccodes.codes_get(handle, "level")
                analysis_time = stamp - clock_step if param in water else stamp
                eccodes.codes_set(
                    handle, "dataDate", int(f"{analysis_time:%Y%m%d}")
                )
                eccodes.codes_set(
                    handle, "dataTime", int(f"{analysis_time:%H%M}")
                )
                warm = offset >= WARM_AFTER_HOUR
                temperature = 294 if warm else 272
                weather_values = {
                    131: 8,
                    132: 0,
                    165: 8,
                    166: 0,
                    167: temperature,
                    168: temperature - 14,
                    133: 0.002,
                    246: 0,
                    247: 0,
                    142: 0,
                    143: 0,
                    164: 0,
                }
                if param == MODEL_TEMPERATURE:
                    weather_values[param] = temperature - 0.7 * (138 - level)
                if param in weather_values:
                    eccodes.codes_set_values(
                        handle, np.full(mnx * mny, weather_values[param])
                    )
                eccodes.codes_write(handle, dry_stream)
                if offset > WET_AFTER_HOUR:
                    wet_fields = {142: 0.004, 164: 0.85}
                    if (
                        WET_LAYER_TOP <= level <= WET_LAYER_BOTTOM
                        and param == LIQUID_CLOUD
                    ):
                        wet_fields[param] = 0.0003
                    if param in wet_fields:
                        eccodes.codes_set_values(
                            handle, np.full(mnx * mny, wet_fields[param])
                        )
                eccodes.codes_write(handle, wet_stream)
                eccodes.codes_release(handle)

started = datetime.now(timezone.utc)
input_hashes = {}
for path in sorted(input_paths):
    if not path.is_file():
        message = f"BLOCKED {acceptance}: missing prerequisite {path}"
        raise AssertionError(message)
    with path.open("rb") as stream:
        input_hashes[str(path)] = hashlib.file_digest(
            stream, "sha256"
        ).hexdigest()

details: dict[str, object] = {
    "acceptance": acceptance,
    "code": code_sha,
    "binary_sha256": binary_sha,
    "started_utc": started.isoformat(),
    "start": start.isoformat(),
    "stop": stop.isoformat(),
    "inputs_sha256": input_hashes,
    "grib_records": {path.name: count for path, count in scanned.items()},
    "hybrid_coefficients_sha256": pv_hash,
    "python": sys.version,
    "eccodes": eccodes.codes_get_api_version(),
    "network_response_bytes": 0,
    "logical_cpu_affinity": sorted(os.sched_getaffinity(0)),
    "thread_limits": {
        name: os.environ.get(name)
        for name in (
            "OMP_NUM_THREADS",
            "OMP_THREAD_LIMIT",
            "OPENBLAS_NUM_THREADS",
            "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS",
        )
    },
    "status": "RUNNING",
}
manifest_path = evidence / "manifest.json"
manifest_path.write_text(
    json.dumps(details, indent=2) + "\n", encoding="utf-8"
)

ctrl, src, rendered_case = rendered[PILOT_YEAR, "EXP1"]
diagnostic_rows = (
    "2 temperature_2m INSTANT",
    "2 temperature INSTANT",
    "2 surface_pressure INSTANT",
    "2 geopotential_surface AS_IS",
    "2 fraction_of_land AS_IS",
    "2 large_scale_rain_int AVERAGE",
    "2 convective_rain_int AVERAGE",
)
model_fields = {
    "cnc": ("number/m3", (levels.size, ny, nx)),
    "emf": ("number/m2s", (ny, nx)),
    "dd": ("number/m2/s", (ny, nx)),
    "wd": ("number/m2/s", (ny, nx)),
}
meteo_names = {
    "temp_2m": 167,
    "vrt_dep_srf_pr": 134,
    "ls_rain_inten": 142,
    "cnv_rain_inten": 143,
    "geopot_sfc": 129,
    "land_fract": 172,
}
with (static / "phys.sfc").open("rb") as stream:
    while (handle := eccodes.codes_grib_new_from_file(stream)) is not None:
        try:
            static_param = eccodes.codes_get(handle, "paramId")
            pilot_fields[start, static_param] = eccodes.codes_get_values(
                handle
            ).reshape(mny, mnx)[::-1]
        finally:
            eccodes.codes_release(handle)
meteo_lat = 46.5 + 0.25 * np.arange(mny)
meteo_lon = 8 + 0.25 * np.arange(mnx)
positions = ((20, 60), (40, 61), (59, 59))
samples = [(lat[iy], lon[ix]) for iy, ix in positions]
sample_tolerance = {
    167: 0.1,
    134: 30.0,
    142: 0.000003,
    143: 0.000003,
    129: 80.0,
    172: 0.04,
}
zero_fields = {129, 172}
substances = re.compile(r"^\s*POLLEN_BIRCH\S* +([^\n]+)$", re.MULTILINE)
MASS_NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?"
STAMP_REGEX = r"(\d{4}-\d{2}-\d{2} \d{2}:\d{2}):(\d+\.\d+)"
# Choose a wet hour that differs from its preceding hour.
# The reference is selected within the state, on the model grid.
rain_probe: dict[datetime, tuple[str, int, int, float]] = {}
if acceptance == "A9":
    in_state = np.argwhere(state_mask[PILOT_YEAR] >= INTERIOR_FRACTION)
    points = np.column_stack((lat[in_state[:, 0]], lon[in_state[:, 1]]))
    search_best = 0.0
    cutoff = 0.1 / clock_step.total_seconds()
    for stamp, parameter in product(pilot_hours[2:], sorted(water)):
        accumulated = pilot_fields[stamp, parameter]
        prior = pilot_fields[stamp - clock_step, parameter]
        rain_rate = accumulated * 1000 / clock_step.total_seconds()
        past_rate = prior * 1000 / clock_step.total_seconds()
        rain_rate = np.where(rain_rate < cutoff, 0, rain_rate)
        past_rate = np.where(past_rate < cutoff, 0, past_rate)
        read_at = RegularGridInterpolator((meteo_lat, meteo_lon), rain_rate)
        prev_at = RegularGridInterpolator((meteo_lat, meteo_lon), past_rate)
        this_hour = read_at(points)
        contrast = np.where(
            this_hour > 0, np.abs(this_hour - prev_at(points)), 0
        )
        index = int(contrast.argmax())
        if contrast[index] > search_best:
            search_best = contrast[index]
            iy, ix = map(int, in_state[index])
            name = (
                "ls_rain_inten"
                if parameter == min(water)
                else "cnv_rain_inten"
            )
            rain_probe = {stamp: (name, iy, ix, float(this_hour[index]))}

source_lines = re.compile(
    rf"POLLEN_BIRCH\S*__src {STAMP_REGEX}\s+({MASS_NUMBER})"
)
mass_regex = re.compile(
    rf"Cloud time: {STAMP_REGEX},[^\n]*\n[^\n]*InAir[^\n]*\n"
    r"\s*POLLEN_BIRCH\S* +([^\n]+)"
)
expected_count = (stop - start) // clock_step
expected_times = {
    start + hour * clock_step for hour in range(1, expected_count + 1)
}
EARTH_RADIUS = 6378000
x_spacing = (
    2 * EARTH_RADIUS * np.sin(np.deg2rad(DX) / 2) * np.cos(np.deg2rad(lat))
)
area = x_spacing[:, None] * EARTH_RADIUS * np.deg2rad(DY)
case_results: dict[str, dict[str, object]] = {}

for role, meteo in cases.items():
    case = evidence / role
    case.mkdir()
    (case / "hourly").mkdir()
    (case / "iteration").mkdir()
    copied_out = case / out_path.name
    shutil.copyfile(out_path, copied_out)
    run_ctrl = ctrl.replace(str(rendered_case), str(case))
    run_ctrl = run_ctrl.replace(f"{data}/inputs/era5/{PILOT_YEAR}", str(meteo))
    run_ctrl = run_ctrl.replace(
        f"{PILOT_YEAR} 7 1 0 0 0.", f"{stop:%Y %-m %-d %-H %-M} 0."
    )
    run_src = src
    if role == "meteo-readback":
        if not rain_probe:
            message = "BLOCKED A9: no distinct nonzero Bavarian rain sample"
            raise AssertionError(message)
        addition = "\n".join(f"out_var = {row}" for row in diagnostic_rows)
        entry = re.search(
            r"(?m)^\s*END_LIST\s*=\s*OUTPUT_CONFIG_3_7\s*$", out_config
        )
        if entry is None:
            message = "A9: could not place diagnostic meteorology requests"
            raise AssertionError(message)
        diagnostic_config = (
            f"{out_config[: entry.start()]}\n{addition}\n"
            f"{out_config[entry.start() :]}"
        )
        copied_out.write_text(diagnostic_config, encoding="utf-8")
        run_ctrl = run_ctrl.replace(str(out_path), str(copied_out))
    if acceptance == "A10":
        case_mask = case / "mask.nc"
        shutil.copyfile(data / "inputs/birch/2020/mask.nc", case_mask)
        with Dataset(case_mask, "r+") as nc:
            nc.variables["birch_fraction"][:] = 0
            if role != "zero":
                nc.variables["birch_fraction"][0, source_row, source_col] = (
                    mask[PILOT_YEAR][source_row, source_col]
                )
        run_src = run_src.replace(
            str(data / "inputs/birch/2020/mask.nc"), str(case_mask)
        )

    (case / "case.ctrl").write_text(run_ctrl, encoding="utf-8")
    (case / "source.ini").write_text(run_src, encoding="utf-8")
    (case / ".run-started").mkdir()
    command = [str(gnu_time), "-v", str(binary), str(case / "case.ctrl")]
    case_results[role] = {
        "command": command,
        "started": datetime.now(timezone.utc).isoformat(),
    }
    with (
        (case / "run.log").open("x", encoding="utf-8") as stdout,
        (case / "resources.log").open("x", encoding="utf-8") as stderr,
    ):
        simulation = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
            command, cwd=case, stdout=stdout, stderr=stderr, check=False
        )
    run_log = (case / "run.log").read_text(encoding="utf-8", errors="replace")
    native_names = re.findall(
        r"(?m)^[ \t]*(?:Log file|Keeping log file):[ \t]*([^\n]+)",
        run_log,
    )
    native_files = [case / name.strip() for name in native_names]
    if not native_files:
        native_files = sorted(case.rglob("run_*.tmp.log"))
    native_path = native_files[0] if len(native_files) == 1 else None
    top_pressure = re.search(
        rf"Std pr at domain top \(init_wind_diag\)\s+({MASS_NUMBER})",
        run_log,
    )
    error_lines = re.findall(
        r"(?m)^[ \t]*((?:Error|Place of error):[^\n]+)",
        run_log,
    )

    # Native diagnostics report both the full and the retained profiles.
    # Their L137 numbers need not have the same upper limit.
    layer_evidence = {}
    layer_errors = []
    hybrid_row = re.compile(
        rf"Hybrid level number, coefficient a, b, stdpressure:"
        rf"\s*(\d+)\s+({MASS_NUMBER})\s+({MASS_NUMBER})"
        rf"\s+({MASS_NUMBER})"
    )
    expected_original = list(range(137, 60, -1))
    for section, header in (
        ("source", r"METEO VERTICAL final:"),
        ("model", r"=+ METEO VERTICAL =+"),
    ):
        listing = re.search(
            rf"(?m)^[ \t]*{header}[ \t]*\n"
            rf"[ \t]*(\d+) hybrid levels[ \t]*\n"
            rf"((?:[ \t]*Hybrid level number[^\n]*\n)+)",
            run_log,
        )
        if listing is None:
            layer_errors.append(f"missing native {section} hybrid report")
            continue
        count = int(listing[1])
        rows = hybrid_row.findall(listing[2])
        layer_numbers = [int(row[0]) for row in rows]
        layer_evidence[section] = {
            "count": count,
            "level_numbers": layer_numbers,
        }
        expected_section = (
            expected_original
            if section == "source"
            else expected_original[:count]
        )
        if (
            layer_numbers != expected_section
            or len(rows) != count
            or count < len(levels)
        ):
            layer_errors.append(
                f"{section} reported {count} levels with sequence "
                f"{layer_numbers}, expected {expected_section}"
            )
            continue
        for side, row in (("bottom", rows[0]), ("top", rows[-1])):
            level = int(row[0])
            a, b, pressure = map(float, row[1:])
            half_count = L137_COEFFICIENTS // 2
            a_ref = hybrid_coefficients[level - 1 : level + 1].mean()
            b_ref = hybrid_coefficients[
                half_count + level - 1 : half_count + level + 1
            ].mean()
            layer_evidence[section][side] = {
                "level": level,
                "a": a,
                "b": b,
                "standard_pressure_pa": pressure,
                "raw_a": float(a_ref),
                "raw_b": float(b_ref),
            }
            if (
                abs(a - a_ref) > HYBRID_A_LOG_TOLERANCE
                or abs(b - b_ref) > HYBRID_B_LOG_TOLERANCE
            ):
                layer_errors.append(
                    f"{section} L{level} A/B coefficients differ"
                )

    case_results[role] = {
        **case_results[role],
        "exit": simulation.returncode,
        "finished": datetime.now(timezone.utc).isoformat(),
        "native_log": str(native_path) if native_path else None,
        "standard_top_pressure_pa": (
            float(top_pressure[1]) if top_pressure else None
        ),
        "model_errors": error_lines,
        "meteorology_model_vertical": layer_evidence,
        "meteorology_vertical_errors": layer_errors,
    }
    details["cases"] = case_results
    if simulation.returncode:
        details["status"] = "BLOCKED"
    manifest_path.write_text(
        json.dumps(details, indent=2) + "\n", encoding="utf-8"
    )
    if simulation.returncode:
        message = (
            f"{acceptance} {role}: SILAM exit {simulation.returncode};"
            f" see {case / 'run.log'}"
        )
        raise AssertionError(message)
    if native_path is None or len(native_names) != 1:
        message = f"{role}: no unique completed SILAM native log"
        raise AssertionError(message)
    if layer_errors:
        message = f"BLOCKED {role}: {'; '.join(layer_errors)}"
        raise AssertionError(message)
    native_log = native_path.read_text(encoding="utf-8", errors="replace")
    if (
        "In run_dispersion, before loop forward" not in native_log
        or "In run_dispersion, after loop forward" not in native_log
    ):
        message = f"{role}: native forward start/end markers missing"
        raise AssertionError(message)

    balances = []
    for marker, endpoint in (("before", start), ("after", stop)):
        segment = native_log.split(
            f"In run_dispersion, {marker} loop forward", 1
        )[1]
        match = mass_regex.search(segment)
        if (
            match is None
            or match[1] != f"{endpoint:%Y-%m-%d %H:%M}"
            or not np.isclose(float(match[2]), 0, atol=0, rtol=0)
        ):
            message = f"{role}: missing mass report at {endpoint}"
            raise AssertionError(message)
        mass = np.fromstring(match[3], sep=" ")
        if mass.shape != (7,) or not np.isfinite(mass).all():
            message = f"{role}: invalid mass report {match[3]}"
            raise AssertionError(message)
        balances.append(mass)
    face_numbers = {}
    for label in ("INCOMING", "OUTGOING"):
        reports = re.findall(
            rf"=+ {label} MASS REPORT =+\s+(.*?)"
            rf"\s+-+ END OF {label} MASS REPORT",
            native_log,
            re.DOTALL,
        )
        if not reports:
            message = f"{role}: missing {label} boundary budget"
            raise AssertionError(message)
        last = reports[-1]
        row = substances.findall(last)
        if len(row) != 1 or "x>xMax" not in last or "z>zMax" not in last:
            message = f"{role}: malformed {label} boundary budget"
            raise AssertionError(message)
        face_numbers[label] = np.fromstring(row[0], sep=" ")
        if (
            face_numbers[label].shape != (6,)
            or not np.isfinite(face_numbers[label]).all()
        ):
            message = f"{role}: invalid {label} boundary values"
            raise AssertionError(message)

    time_series: dict[datetime, np.ndarray] = {}
    meteo_samples = []
    temperature_samples = []
    peak_downwind = 0.0
    peak_during_cold = 0.0
    time_files = sorted((case / "hourly").glob("*.nc4"))
    for path in time_files:
        with Dataset(path) as nc:
            if nc.data_model != "NETCDF4":
                message = (
                    f"{role} {path.name}: expected NETCDF4, got"
                    f" {nc.data_model}"
                )
                raise AssertionError(message)
            available = {}
            for prefix, (units, shape) in model_fields.items():
                names = [
                    name
                    for name in nc.variables
                    if name.startswith(f"{prefix}_{SPECIES}_m22")
                ]
                if len(names) != 1:
                    message = (
                        f"{role} {path.name}: expected one field for"
                        f" {prefix}, found {names}"
                    )
                    raise AssertionError(message)
                variable = nc.variables[names[0]]
                if variable.shape[1:] != shape or variable.units != units:
                    message = (
                        f"{role} {path.name}: {names[0]}"
                        f" {variable.shape} {variable.units}"
                    )
                    raise AssertionError(message)
                available[prefix] = variable
            z_name = available["cnc"].dimensions[1]
            for name, target in (("lon", lon), ("lat", lat), (z_name, levels)):
                coords = nc.variables[name][:]
                if coords.shape != target.shape or not np.allclose(
                    coords, target, atol=COORDINATE_TOLERANCE, rtol=0
                ):
                    message = (
                        f"{role} {path.name}: unexpected {name} coordinates"
                    )
                    raise AssertionError(message)
            time = nc.variables["time"]
            dates = num2date(
                time[:],
                time.units,
                time.calendar,
                only_use_cftime_datetimes=False,
            )
            for frame, raw_time in enumerate(np.atleast_1d(dates)):
                stamp = raw_time.replace(tzinfo=timezone.utc)
                if stamp == start:
                    continue  # Start is a snapshot.
                if stamp not in expected_times or stamp in time_series:
                    message = (
                        f"{role} {path.name}: invalid or duplicate"
                        f" output time {stamp}"
                    )
                    raise AssertionError(message)
                raw_values = {
                    key: np.ma.filled(variable[frame], np.nan).astype(
                        np.float64
                    )
                    for key, variable in available.items()
                }
                if any(
                    not np.isfinite(arr).all() or np.any(arr < 0)
                    for arr in raw_values.values()
                ):
                    message = f"{role}: invalid pollen output value at {stamp}"
                    raise AssertionError(message)
                time_series[stamp] = np.array(
                    [
                        (raw_values[key] * area).sum()
                        * clock_step.total_seconds()
                        for key in ("emf", "dd", "wd")
                    ]
                )
                if acceptance == "A10":
                    hour = (stamp - start) // clock_step
                    if hour <= RELEASE_AFTER_HOUR:
                        peak_during_cold = max(
                            peak_during_cold, float(raw_values["cnc"].max())
                        )
                    downwind = raw_values["cnc"][:, :, source_col + 2 :]
                    peak_downwind = max(peak_downwind, float(downwind.max()))
                    active_emission = raw_values["emf"] > 0
                    active_emission[source_row, source_col] = False
                    if active_emission.any() or (
                        role == "zero" and raw_values["cnc"].any()
                    ):
                        message = (
                            f"{role}: unexpected source or"
                            f" concentration at {stamp}"
                        )
                        raise AssertionError(message)

                if role == "meteo-readback" and stamp in rain_probe:
                    name, probe_y, probe_x, expected_rain = rain_probe[stamp]
                    model_rain = float(
                        nc.variables[name][frame, probe_y, probe_x]
                    )
                    meteo_samples.append(
                        {
                            "time": stamp.isoformat(),
                            "field": name,
                            "row": probe_y,
                            "column": probe_x,
                            "actual": model_rain,
                            "expected": expected_rain,
                        }
                    )
                    if not np.isclose(
                        model_rain, expected_rain, rtol=0, atol=3e-6
                    ):
                        message = (
                            f"A9 {stamp} {name} at {probe_y},{probe_x}:"
                            f" model {model_rain}, reference {expected_rain}"
                        )
                        raise AssertionError(message)

                if role == "meteo-readback" and (
                    stamp - start
                ) // clock_step in {1, 12, 24}:
                    model_temperature = nc.variables["temperature"]
                    half_a = hybrid_coefficients[: L137_COEFFICIENTS // 2]
                    half_b = hybrid_coefficients[L137_COEFFICIENTS // 2 :]
                    pressure_2d = RegularGridInterpolator(
                        (meteo_lat, meteo_lon), pilot_fields[stamp, 134]
                    )(samples)
                    for index, (iy, ix) in enumerate(positions):
                        profile = np.array(
                            [
                                RegularGridInterpolator(
                                    (meteo_lat, meteo_lon),
                                    pilot_temperature[stamp, level],
                                )([samples[index]])[0]
                                for level in range(137, 60, -1)
                            ]
                        )
                        half_pressure = (half_a + half_b * pressure_2d[index])[
                            60:
                        ][::-1]
                        # Estimate heights by hypsometry on interfaces.
                        # Test both ends of the temperature readback.
                        layer_depth = (
                            (287.05 / 9.80665)
                            * profile
                            * np.log(half_pressure[:-1] / half_pressure[1:])
                        )
                        height = np.cumsum(layer_depth) - layer_depth / 2
                        ends = [0, len(levels) - 1]
                        expected_t = np.interp(levels[ends], height, profile)
                        model_t = model_temperature[frame, :, iy, ix][ends]
                        temperature_samples.append(
                            {
                                "time": stamp.isoformat(),
                                "row": iy,
                                "column": ix,
                                "actual": model_t.tolist(),
                                "expected": expected_t.tolist(),
                            }
                        )
                        if not np.allclose(
                            model_t, expected_t, rtol=0, atol=3
                        ):
                            message = (
                                f"A9 {stamp} 3-D temperature at {iy},{ix}:"
                                f" model {model_t}, reference {expected_t}"
                            )
                            raise AssertionError(message)

                    for name, parameter in meteo_names.items():
                        variable = nc.variables[name]
                        from_time = (
                            start if parameter in zero_fields else stamp
                        )
                        reference_values = pilot_fields[from_time, parameter]
                        if parameter in water:
                            reference_values = (
                                reference_values
                                * 1000
                                / clock_step.total_seconds()
                            )
                            reference_values = np.where(
                                reference_values
                                < 0.1 / clock_step.total_seconds(),
                                0,
                                reference_values,
                            )
                        regrid = RegularGridInterpolator(
                            (meteo_lat, meteo_lon), reference_values
                        )
                        expected_values = regrid(samples)
                        actual = np.array(
                            [variable[frame, iy, ix] for iy, ix in positions]
                        )
                        meteo_samples.append(
                            {
                                "time": stamp.isoformat(),
                                "field": name,
                                "actual": actual.tolist(),
                                "expected": expected_values.tolist(),
                            }
                        )
                        if not np.allclose(
                            actual,
                            expected_values,
                            rtol=0,
                            atol=sample_tolerance[parameter],
                        ):
                            message = (
                                f"A9 {stamp} {name}: model {actual},"
                                f" independent {expected_values}"
                            )
                            raise AssertionError(message)

    if set(time_series) != expected_times:
        message = (
            f"{role}: found {len(time_series)} complete hours,"
            f" expected {expected_count}"
        )
        raise AssertionError(message)

    totals = np.sum(list(time_series.values()), axis=0)
    by_step = {}
    for day_minute, seconds, grains in source_lines.findall(native_log):
        stamp = datetime.fromisoformat(day_minute).replace(
            tzinfo=timezone.utc
        ) + timedelta(seconds=float(seconds))
        step_offset = stamp - start - model_step / 2
        if (
            stamp in by_step
            or not timedelta(0) <= step_offset < stop - start
            or step_offset % model_step
        ):
            message = f"{role}: invalid or duplicate __src time {stamp}"
            raise AssertionError(message)
        by_step[stamp] = float(grains)

    initial = balances[0]
    final = balances[1]
    net = final - initial
    injected = sum(by_step.values())
    tolerance = max(1.0, 0.01 * injected)
    hourly_logged = dict.fromkeys(expected_times, 0.0)
    for stamp, amount in by_step.items():
        interval_end = start + ((stamp - start) // clock_step + 1) * clock_step
        hourly_logged[interval_end] += amount
    largest_hourly_delta = max(
        abs(series[0] - hourly_logged[stamp])
        for stamp, series in time_series.items()
    )
    residual = injected + net[4] - net[[0, 1, 2, 3, 5]].sum()
    differences = totals - np.array([injected, net[1], net[2]])
    measured = {
        **case_results[role],
        "hours": len(time_series),
        "grid": [nx, ny, levels.size],
        "initial": initial.tolist(),
        "final": final.tolist(),
        "injected": injected,
        "source_steps": len(by_step),
        "largest_hourly_emission_delta": largest_hourly_delta,
        "net_outgoing": float(net[3] - net[4]),
        "garbage": float(net[5]),
        "residual": float(residual),
        "tolerance": tolerance,
        "flux_integrals": totals.tolist(),
        "flux_differences": differences.tolist(),
        "faces": {key: val.tolist() for key, val in face_numbers.items()},
        "meteorology": meteo_samples,
        "meteorology_model_temperature": temperature_samples,
        "peak_downwind": peak_downwind,
    }
    case_results[role] = measured
    manifest_path.write_text(
        json.dumps(details, indent=2) + "\n", encoding="utf-8"
    )
    if abs(residual) > tolerance or (np.abs(differences) > tolerance).any():
        message = (
            f"{role}: G5 imbalance {residual} or flux discrepancies"
            f" {differences}; limit {tolerance}"
        )
        raise AssertionError(message)
    for label, which in (("INCOMING", 4), ("OUTGOING", 3)):
        faces = face_numbers[label]
        if faces[-1] != 0 or abs(faces.sum() - final[which]) > tolerance:
            message = f"{role}: invalid {label} top or face budget {faces}"
            raise AssertionError(message)
    if largest_hourly_delta > tolerance:
        message = (
            f"{role}: hourly emission output disagrees with step injection"
        )
        raise AssertionError(message)
    if initial.any() or net[4] != 0:
        message = (
            f"{role}: nonzero initial inventory or external pollen coming in"
        )
        raise AssertionError(message)
    if role == "zero" and (totals.any() or final.any() or by_step):
        message = "A10 zero: unexpected nonzero pollen budget"
        raise AssertionError(message)
    if acceptance == "A10" and role != "zero":
        heat = re.findall(
            rf"Updated heat sum\. Present and future sum:\s+({MASS_NUMBER})",
            native_log,
        )
        if (
            not heat
            or min(map(float, heat)) != 0
            or max(map(float, heat)) <= FLOWERING_START
        ):
            message = (
                f"{role}: missing zero cold and positive warm"
                f" accumulation evidence"
            )
            raise AssertionError(message)
        if (
            not by_step
            or (totals[:2] <= 0).any()
            or peak_downwind <= 0
            or peak_during_cold != 0
        ):
            message = (
                f"{role}: expected failure-free cold, release, dry"
                f" deposition and downwind transport sequence"
            )
            raise AssertionError(message)
        if face_numbers["OUTGOING"][:4].sum() <= 0:
            message = f"{role}: no verified lateral boundary outflow"
            raise AssertionError(message)
        if role == "dry" and totals[2] != 0:
            message = "A10 dry: unexpected wet deposition"
            raise AssertionError(message)
        wet_start = start + WET_AFTER_HOUR * clock_step
        if role == "wet" and not (
            any(
                stamp <= wet_start and values[0] > 0
                for stamp, values in time_series.items()
            )
            and any(
                stamp > wet_start and values[2] > 0
                for stamp, values in time_series.items()
            )
        ):
            message = (
                "A10 wet: dry release before rain and subsequent wet"
                " deposition must both occur"
            )
            raise AssertionError(message)

details["status"] = "PASS"
details["finished_utc"] = datetime.now(timezone.utc).isoformat()
manifest_path.write_text(
    json.dumps(details, indent=2) + "\n", encoding="utf-8"
)
sys.stdout.write(f"{acceptance} PASS: {manifest_path}\n")
