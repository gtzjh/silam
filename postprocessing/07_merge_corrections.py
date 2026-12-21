"""Merge the selected annual analysis and common EXP2 bias ratio."""  # pylint: disable=invalid-name

import argparse
from datetime import datetime
from datetime import timezone
import hashlib
import os
from pathlib import Path
import re
import sys
import tempfile

from netCDF4 import Dataset
from netCDF4 import num2date
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--analysis-dir", type=Path, required=True)
parser.add_argument("--ratio", type=Path, required=True)
parser.add_argument("--mask", type=Path)
parser.add_argument("--year", type=int, choices=(2020, 2021), required=True)
parser.add_argument("--out", type=Path, required=True)
args = parser.parse_args()
year = args.year
analysis_dir = args.analysis_dir.resolve()
mask_path = args.mask
if mask_path is None:
    if "D" not in os.environ:
        parser.exit(1, f"{year}: --mask or D is required\n")
    mask_path = Path(os.environ["D"]) / "inputs/birch" / str(year) / "mask.nc"
mask_path = mask_path.resolve()
ratio_path = args.ratio.resolve()
destination = args.out.resolve()
annual_path = destination / "annual_scale.nc"
final_path = destination / "final_corr.nc"
if annual_path.exists() or final_path.exists():
    parser.exit(1, f"{year}: duplicate correction output in {destination}\n")

NX, NY = 120, 80
lon = 8.525 + 0.05 * np.arange(NX)
lat = 47.025 + 0.05 * np.arange(NY)
TOL = 5e-6
MIN_VAR_TOKENS = 3
SPECIES = "POLLEN_BIRCH"
analysis_files = list(analysis_dir.glob("analysis_da_*.grads"))
if len(analysis_files) != 1:
    parser.exit(1, f"{year}: expected unique analysis in {analysis_dir}\n")
analysis_path = analysis_files[0]
# SILAM formats the fractional second separator as an underscore.
# Accept the equivalent whole-second spelling in historical fixtures.
date_suffix = analysis_path.stem.removeprefix("analysis_da_")
if date_suffix not in {
    f"{year}-03-09_23_00_0_0_UTC",
    f"{year}-03-09_23_00_00_UTC",
}:
    parser.exit(1, f"{year}: analysis year/time mismatch: {analysis_path}\n")

case = analysis_dir.parent
run_log = case / "run.log"
if not run_log.is_file():
    parser.exit(1, f"{year}: missing run log {run_log}\n")
serial_banner = re.compile(r"(?m)^[ \t]*Serial version[ \t]*$")
stdout = run_log.read_text(encoding="utf-8", errors="replace")
stdout_banners = list(serial_banner.finditer(stdout))
if len(stdout_banners) != 1:
    parser.exit(1, f"{year}: missing unique stdout runtime banner\n")
log_names = re.findall(
    r"(?m)^[ \t]*(?:Log file|Keeping log file):[ \t]*([^\n]+)",
    stdout[stdout_banners[0].end() :],
)
if len(log_names) != 1:
    parser.exit(1, f"{year}: missing unique native analysis log\n")
native_log = case / log_names[0].strip()
if not native_log.is_file():
    parser.exit(1, f"{year}: missing analysis log {native_log}\n")
native_text = native_log.read_text(encoding="utf-8", errors="replace")
banners = list(serial_banner.finditer(native_text))
if len(banners) != 1:
    parser.exit(1, f"{year}: missing unique native runtime banner\n")
# The log prefix includes the build-time Git diff and DA messages.
log = native_text[banners[0].end() :]
da_prefix = r"(?m)^[ \t]*(?:DA|4DVAR):[ \t]*"
selected = re.findall(
    da_prefix + r"Applying iteration\s*\((?:cost|L-curve)\):\s*(\d+)", log
)
written = re.findall(
    da_prefix + r"Analysis written to\s+([^\r\n]+\.grads)\s*$", log
)
if (
    len(selected) != 1
    or len(written) != 1
    or (case / written[0]).resolve() != analysis_path
    or re.search(
        r"fallback\s+to\s+background|reverting\s+to\s+background|"
        r"all assimilations failed|requested step is beyond the trajectory|"
        r"abnormal termination ABNO|L-BFGS-B had an error",
        log,
        re.IGNORECASE,
    )
):
    parser.exit(1, f"{year}: missing unique successful selected analysis\n")
iteration = int(selected[0])
selected_path = analysis_dir / f"control_da_{date_suffix}_{iteration:02}.grads"
if iteration <= 0 or not selected_path.is_file():
    parser.exit(1, f"{year}: missing selected round {iteration}\n")
analysis_times = re.findall(
    da_prefix + r"Analysis time:[ \t]*([^\r\n]+)$", log
)
if len(analysis_times) != 1 or not re.fullmatch(
    rf"{year}-03-09[ \t]+23:00:0{{1,2}}(?:\.0+)?[ \t]*",
    analysis_times[0],
):
    parser.exit(1, f"{year}: native analysis year/time mismatch\n")

fields = []
for path in (analysis_path, selected_path):
    ctl_path = path.with_suffix(".grads.ctl")
    metadata_path = path.with_suffix(".grads.super_ctl")
    if not ctl_path.is_file() or not metadata_path.is_file():
        parser.exit(1, f"{year}: incomplete GrADS package {path}\n")
    ctl = ctl_path.read_text(encoding="utf-8")
    metadata = metadata_path.read_text(encoding="utf-8")
    options = re.findall(r"(?mi)^OPTIONS\s+([^\r\n]+)$", ctl)
    words = [word.upper() for row in options for word in row.split()]
    endian = set(words) & {"LITTLE_ENDIAN", "BIG_ENDIAN"}
    if (
        len(endian) != 1
        or len(words) != len(set(words))
        or set(words) - {"LITTLE_ENDIAN", "BIG_ENDIAN", "YREV"}
    ):
        parser.exit(
            1, f"{year}: unsupported GrADS byte order/options {path}\n"
        )
    if re.findall(r"(?mi)^DSET\s+(\S+)\s*$", ctl) != [f"^{path.name}"]:
        parser.exit(1, f"{year}: invalid GrADS DSET {path}\n")
    if (
        not re.search(
            rf"(?mi)^TDEF\s+1\s+LINEAR\s+(?:23|23:00)Z09mar{year}\s+1hr\s*$",
            ctl,
        )
        or len(re.findall(r"(?mi)^TDEF\b", ctl)) != 1
    ):
        parser.exit(1, f"{year}: GrADS year/time mismatch {path}\n")
    if (
        not re.search(r"(?mi)^ZDEF\s+1\s+LEVELS\s+(?:-1|0)(?:\.0+)?\s*$", ctl)
        or len(re.findall(r"(?mi)^ZDEF\b", ctl)) != 1
    ):
        parser.exit(1, f"{year}: expected surface GrADS field {path}\n")

    var_blocks = re.findall(r"(?msi)^VARS\s+1\s*\n(.*?)^ENDVARS\s*$", ctl)
    if len(var_blocks) != 1 or len(var_blocks[0].splitlines()) != 1:
        parser.exit(1, f"{year}: expected unique GrADS variable {path}\n")
    var_tokens = var_blocks[0].split()
    if (
        len(var_tokens) < MIN_VAR_TOKENS
        or not var_tokens[0].lower().startswith("ems_scale")
        or var_tokens[1] != "0"
    ):
        parser.exit(1, f"{year}: invalid GrADS ems_scale dimension {path}\n")
    general_blocks = re.findall(
        r"(?msi)^\s*LIST\s*=\s*general\s*$\n"
        r"(.*?)^\s*END_LIST\s*=\s*general\s*$",
        metadata,
    )
    variable_blocks = re.findall(
        rf"(?msi)^\s*LIST\s*=\s*{re.escape(var_tokens[0])}\s*$\n"
        rf"(.*?)^\s*END_LIST\s*=\s*{re.escape(var_tokens[0])}\s*$",
        metadata,
    )
    if len(general_blocks) != 1 or len(variable_blocks) != 1:
        parser.exit(1, f"{year}: missing unique super_ctl metadata {path}\n")

    for key, expected in (
        ("ctl_file_name", f"^{ctl_path.name}"),
        ("grid_type", "LON_LAT"),
        ("vertical_method", "SURFACE_LEVEL"),
    ):
        matches = re.findall(
            rf"(?mi)^\s*{key}\s*=\s*(\S+)\s*$", general_blocks[0]
        )
        if matches != [expected]:
            parser.exit(1, f"{year}: GrADS grid/metadata {key} {path}\n")
    for key, expected in (
        ("quantity_short_name", "ems_scale"),
        ("substance_name", SPECIES),
        ("mode_distribution_type", "FIXED_DIAMETER"),
        ("vertical_feature", "FIELD_2D"),
    ):
        matches = re.findall(
            rf"(?mi)^\s*{key}\s*=\s*(\S+)\s*$", variable_blocks[0]
        )
        if matches != [expected]:
            parser.exit(1, f"{year}: GrADS species/field {key} {path}\n")
    diameters = re.findall(
        r"(?mi)^\s*mode_nominal_diameter\s*=\s*(\S+)\s+mkm\s*$",
        variable_blocks[0],
    )
    if len(diameters) != 1 or not np.isclose(
        float(diameters[0]), 22, atol=TOL
    ):
        parser.exit(1, f"{year}: GrADS species aerosol diameter {path}\n")

    # Verify both GrADS and SILAM geographic grid descriptions.
    grid = {}
    for axis, size, coord, start_key, size_key, step_key in (
        ("X", NX, lon, "lon_start", "nx", "dx"),
        ("Y", NY, lat, "lat_start", "ny", "dy"),
    ):
        definition = re.findall(
            rf"(?mi)^{axis}DEF\s+(\d+)\s+LINEAR\s+(\S+)\s+(\S+)\s*$",
            ctl,
        )
        if len(definition) != 1 or int(definition[0][0]) != size:
            parser.exit(1, f"{year}: GrADS grid {axis} dimension {path}\n")
        origin, spacing = map(float, definition[0][1:])
        values = origin + spacing * np.arange(size)
        order = np.argsort(values)
        if not np.allclose(values[order], coord, rtol=0, atol=TOL):
            parser.exit(1, f"{year}: GrADS grid {axis} coordinates {path}\n")
        grid[axis] = order
        for key, expected_value in (
            (start_key, origin),
            (size_key, size),
            (step_key, spacing),
        ):
            matches = re.findall(
                rf"(?mi)^\s*{key}\s*=\s*(\S+)\s*$", general_blocks[0]
            )
            if len(matches) != 1 or not np.isclose(
                float(matches[0]), expected_value, rtol=0, atol=TOL
            ):
                parser.exit(1, f"{year}: GrADS grid {key} {path}\n")
    for key, expected_value in (("lon_s_pole", 0), ("lat_s_pole", -90)):
        matches = re.findall(
            rf"(?mi)^\s*{key}\s*=\s*(\S+)\s*$", general_blocks[0]
        )
        if len(matches) != 1 or not np.isclose(
            float(matches[0]), expected_value, rtol=0, atol=TOL
        ):
            parser.exit(1, f"{year}: GrADS geographic grid pole {path}\n")
    undef = re.findall(r"(?mi)^UNDEF\s+(\S+)\s*$", ctl)
    dtype = "<f4" if "LITTLE_ENDIAN" in endian else ">f4"
    if path.stat().st_size != NX * NY * np.dtype(dtype).itemsize:
        parser.exit(1, f"{year}: GrADS field dimensions/file size {path}\n")
    raw = np.fromfile(path, dtype=dtype).reshape(NY, NX)
    if (
        len(undef) != 1
        or not np.isfinite(raw).all()
        or np.isclose(raw, float(undef[0]), rtol=1e-6, atol=0).any()
    ):
        parser.exit(1, f"{year}: invalid/undefined annual scale {path}\n")
    if "YREV" in words:
        raw = raw[::-1]
    fields.append(raw[np.ix_(grid["Y"], grid["X"])].astype("f4"))

if not np.array_equal(fields[0], fields[1]):
    parser.exit(
        1, f"{year}: analysis differs from selected round {iteration}\n"
    )
raw = fields[0]
# SILAM da_interface clips negative emission scales during replay.
effective = np.maximum(raw, 0)

inputs = {}
for path, field_name, dimensions in (
    (mask_path, "birch_fraction", ("time", "lat", "lon")),
    (ratio_path, "bias_ratio", ("lat", "lon")),
):
    with Dataset(path) as nc:
        if getattr(nc, "species", None) != SPECIES:
            parser.exit(1, f"{year}: wrong species in {path}\n")
        if field_name == "birch_fraction":
            if getattr(nc, "year", None) != year or "time" not in nc.variables:
                parser.exit(1, f"{year}: wrong mask year in {path}\n")
            time = nc["time"]
            dates = np.asarray(
                num2date(
                    time[:],
                    time.units,
                    time.calendar,
                    only_use_cftime_datetimes=False,
                ),
                dtype=object,
            ).reshape(-1)
            if len(dates) != 1 or dates[0].replace(
                tzinfo=timezone.utc
            ) != datetime(year, 3, 1, tzinfo=timezone.utc):
                parser.exit(1, f"{year}: wrong mask year/time in {path}\n")
        elif (
            getattr(nc, "source_experiment", None) != "EXP2"
            or getattr(nc, "source_years", None) != "2020,2021"
        ):
            parser.exit(1, f"{year}: wrong ratio experiment/years in {path}\n")
        if field_name not in nc.variables:
            parser.exit(1, f"{year}: missing {field_name} in {path}\n")
        variable = nc[field_name]
        if variable.dimensions != dimensions:
            parser.exit(
                1, f"{year}: wrong {field_name} dimensions in {path}\n"
            )
        if getattr(variable, "units", None) != "1":
            parser.exit(1, f"{year}: wrong {field_name} units in {path}\n")
        indices = {}
        for name, reference, unit in (
            ("lat", lat, "degrees_north"),
            ("lon", lon, "degrees_east"),
        ):
            coordinate = nc[name]
            values = np.ma.filled(coordinate[:].astype("f8"), np.nan)
            order = np.argsort(values)
            monotonic = np.all(np.diff(values) > 0) or np.all(
                np.diff(values) < 0
            )
            if getattr(coordinate, "units", None) != unit:
                parser.exit(1, f"{year}: grid units {path} {name}\n")
            if (
                values.shape != reference.shape
                or coordinate.dimensions != (name,)
                or not np.allclose(values[order], reference, rtol=0, atol=TOL)
                or not monotonic
            ):
                parser.exit(1, f"{year}: grid mismatch {path} {name}\n")
            indices[name] = order
        values = np.ma.filled(variable[:].astype("f8"), np.nan)
        if field_name == "birch_fraction":
            values = values[0]
        inputs[field_name] = values[np.ix_(indices["lat"], indices["lon"])]

mask = inputs["birch_fraction"]
ratio = inputs["bias_ratio"]
if not np.isfinite(mask).all() or np.any((mask < 0) | (mask > 1)):
    parser.exit(1, f"{year}: invalid birch source fractions\n")
if np.any(~np.isfinite(ratio) | (ratio == 0) | ((mask > 0) & (ratio < 0))):
    parser.exit(
        1, f"{year}: invalid bias_ratio denominator or active-source ratio\n"
    )
with np.errstate(
    over="ignore", divide="ignore", invalid="ignore", under="ignore"
):
    correction = effective.astype("f8") / ratio
    correction_f32 = correction.astype("f4")
if (
    not np.isfinite(correction_f32).all()
    or np.any((mask > 0) & (correction_f32 < 0))
    or np.any((mask > 0) & (effective > 0) & (correction_f32 == 0))
):
    parser.exit(
        1, f"{year}: nonphysical or unrepresentable pollen correction\n"
    )

# Write one correction variable for the existing birch_corr table.
# Stage both output files and publish without replacing results.
destination.mkdir(parents=True, exist_ok=True)
with tempfile.TemporaryDirectory(
    prefix=".corrections-", dir=destination
) as temporary:
    stage = Path(temporary)
    attributes = {
        "year": year,
        "species": SPECIES,
        "selected_iteration": iteration,
        "analysis_sha256": hashlib.sha256(
            analysis_path.read_bytes()
        ).hexdigest(),
        "selected_control_sha256": hashlib.sha256(
            selected_path.read_bytes()
        ).hexdigest(),
        "bias_ratio_sha256": hashlib.sha256(
            ratio_path.read_bytes()
        ).hexdigest(),
        "mask_sha256": hashlib.sha256(mask_path.read_bytes()).hexdigest(),
        "analysis_log_sha256": hashlib.sha256(
            native_log.read_bytes()
        ).hexdigest(),
        "analysis_time_utc": f"{year}-03-09T23:00:00Z",
        "negative_count": int(np.count_nonzero(raw < 0)),
    }
    for filename, maps in (
        (
            annual_path.name,
            (
                ("annual_scale_raw", raw, "Selected annual emission control"),
                (
                    "annual_scale_effective",
                    effective,
                    "Annual emission scale used by replay",
                ),
            ),
        ),
        (
            final_path.name,
            (
                (
                    "pollen_corr",
                    correction_f32,
                    (
                        "Effective annual scale divided by common "
                        "model/observation ratio"
                    ),
                ),
            ),
        ),
    ):
        with Dataset(stage / filename, "w", format="NETCDF4") as nc:
            nc.setncatts(attributes)
            nc.formula = "pollen_corr = max(annual_scale_raw, 0) / bias_ratio"
            nc.Conventions = "CF-1.8"
            for name, coord, units, axis, standard_name in (
                (
                    "time",
                    np.array([0.0]),
                    f"seconds since {year}-03-01 00:00:00 UTC",
                    "T",
                    "time",
                ),
                ("lat", lat, "degrees_north", "Y", "latitude"),
                ("lon", lon, "degrees_east", "X", "longitude"),
            ):
                nc.createDimension(name, len(coord))
                coordinate = nc.createVariable(
                    name, "f8", (name,), fill_value=False
                )
                coordinate.units = units
                coordinate.standard_name = standard_name
                coordinate.axis = axis
                if name == "time":
                    coordinate.calendar = "standard"
                coordinate[:] = coord
            for name, data, description in maps:
                variable = nc.createVariable(
                    name, "f4", ("time", "lat", "lon"), fill_value=False
                )
                variable.units = "1"
                variable.long_name = description
                variable[0] = data
    published = []
    try:
        for path in (annual_path, final_path):
            os.link(stage / path.name, path)
            published.append(path)
    except OSError:
        for path in published:
            path.unlink()
        raise

sys.stdout.write(
    f"{year}: selected iteration {iteration}; annual negative values "
    f"{np.count_nonzero(raw < 0)}; published {annual_path} and {final_path}\n"
)
