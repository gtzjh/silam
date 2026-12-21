"""A16: annual analyses, single correction and forward replay."""

import argparse
from datetime import datetime
from datetime import timedelta
from datetime import timezone
import hashlib
import os
from pathlib import Path
import re
import subprocess  # ruff: ignore[suspicious-subprocess-import]
import sys
import tempfile

from netCDF4 import Dataset
from netCDF4 import num2date
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("acceptance", choices=("A16",))
parser.add_argument(
    "--stage", choices=("synthetic", "replay", "final"), default="final"
)
parser.add_argument("--replay-dir", type=Path)
args = parser.parse_args()
source = Path(os.environ["S"]).resolve()
runs = Path(os.environ["R"]).resolve()
if Path.cwd() != source:
    message = f"Run A16 from S: {source}"
    raise AssertionError(message)
checks = runs / "checks/A16"
checks.mkdir(parents=True, exist_ok=True)
evidence = Path(tempfile.mkdtemp(prefix="corrections-", dir=checks))
sys.stdout.write(f"A16 evidence: {evidence}\n")
script = source / "postprocessing/07_merge_corrections.py"
NX, NY = 120, 80
lon = 8.525 + 0.05 * np.arange(NX)
lat = 47.025 + 0.05 * np.arange(NY)
SPECIES = "POLLEN_BIRCH"
YEAR = 2020
SUFFIX = f"{YEAR}-03-09_23_00_0_0_UTC"
target = (40, 70)
negative = (41, 71)
fraction = np.zeros((NY, NX), dtype="f4")
fraction[target] = 0.25
fraction[negative] = 0.1
annual = np.full((NY, NX), 1.2, dtype="f4")
annual[negative] = -0.25
ratio = np.full((NY, NX), 0.8)
SCALE_TOL = 1e-6
if not (abs(1.2 / 0.8 - 1.5) < SCALE_TOL):
    message = "A16 failed: abs(1.2 / 0.8 - 1.5) < SCALE_TOL"
    raise AssertionError(message)
fixtures = {
    "valid": "",
    "legacy-name": "",
    "big-endian": "",
    "reverse": "",
    "year": "year",
    "wrong-analysis-name-year": "year/time",
    "wrong-analysis-name-time": "year/time",
    "wrong-log-time": "year/time",
    "duplicate-analysis-time": "year/time",
    "missing-banner": "runtime banner",
    "duplicate-banner": "runtime banner",
    "runtime-fallback": "successful selected analysis",
    "shifted": "grid",
    "wrong-layer": "surface",
    "multiple-layers": "surface",
    "wrong-vertical-method": "metadata",
    "duplicate-analysis": "unique",
    "selected-mismatch": "selected",
    "species": "species",
    "undefined": "denominator",
    "nonphysical": "denominator",
    "units": "units",
    "duplicate-field": "unique",
    "wrong-mask-year": "year",
    "nonfinite": "denominator",
}
for label, failure in fixtures.items():
    fixture = evidence / label
    analysis_dir = fixture / "EXP2/iteration"
    analysis_dir.mkdir(parents=True)
    suffix = SUFFIX
    if label == "legacy-name":
        suffix = f"{YEAR}-03-09_23_00_00_UTC"
    elif label == "wrong-analysis-name-year":
        suffix = suffix.replace(str(YEAR), "2021")
    elif label == "wrong-analysis-name-time":
        suffix = suffix.replace("_23_", "_22_")
    analysis = analysis_dir / f"analysis_da_{suffix}.grads"
    selected = analysis_dir / f"control_da_{suffix}_02.grads"
    paths = [analysis, selected]
    if label == "duplicate-analysis":
        paths.append(analysis_dir / f"analysis_da_{SUFFIX}_copy.grads")
    if label == "big-endian":
        byte_order, numpy_type = "BIG_ENDIAN", ">f4"
    else:
        byte_order, numpy_type = "LITTLE_ENDIAN", "<f4"
    for path in paths:
        field = annual.copy()
        if label == "selected-mismatch" and path == selected:
            field[target] = 1.3
        if label == "reverse":
            field = field[::-1]
        field.astype(numpy_type).tofile(path)
        species = "POLLEN_ALDER" if label == "species" else SPECIES
        metadata_year = 2021 if label == "year" else YEAR
        x_start = lon[0] + (0.025 if label == "shifted" else 0)
        level_definition = "1 LEVELS -1.00000"
        if label == "legacy-name":
            level_definition = "1 LEVELS 0"
        elif label == "wrong-layer":
            level_definition = "1 LEVELS 50"
        elif label == "multiple-layers":
            level_definition = "2 LEVELS -1 50"
        vertical_method = (
            "HEIGHT_FROM_SURFACE"
            if label == "wrong-vertical-method"
            else "SURFACE_LEVEL"
        )
        ctl = (
            f"DSET ^{path.name}\nTITLE SILAM GrADS output\n"
            f"OPTIONS {byte_order}{' YREV' if label == 'reverse' else ''}\n"
            f"UNDEF -9.99e33\nXDEF {NX} LINEAR {x_start:.7f} 0.05\n"
            f"YDEF {NY} LINEAR {lat[0]:.7f} 0.05\n"
            f"ZDEF {level_definition}\n"
            f"TDEF 1 LINEAR 23:00Z09mar{metadata_year} 1hr\n"
            "VARS 1\n"
            f"ems_scale_p_001 0 99 99 0 emission_scaling {species}\n"
            "ENDVARS\n"
        )
        if label == "duplicate-field":
            ctl = ctl.replace("VARS 1", "VARS 2").replace(
                "ENDVARS\n", "ems_scale_002 0 99 99 0 duplicate\nENDVARS\n"
            )
        path.with_suffix(".grads.ctl").write_text(ctl, encoding="utf-8")
        path.with_suffix(".grads.super_ctl").write_text(
            "LIST = general\n"
            f"ctl_file_name = ^{path.name}.ctl\n"
            "grid_type = LON_LAT\nlon_s_pole = 0\nlat_s_pole = -90\n"
            f"lon_start = {x_start}\nlat_start = {lat[0]}\n"
            f"nx = {NX}\nny = {NY}\ndx = 0.05\ndy = 0.05\n"
            f"vertical_method = {vertical_method}\nEND_LIST = general\n"
            "LIST = ems_scale_p_001\n"
            f"quantity_short_name = ems_scale\nsubstance_name = {species}\n"
            "mode_distribution_type = FIXED_DIAMETER\n"
            "mode_nominal_diameter = 22 mkm\nvertical_feature = FIELD_2D\n"
            "END_LIST = ems_scale_p_001\n",
            encoding="utf-8",
        )
    # A different, later evaluated trial must not be used.
    later = analysis_dir / f"control_da_{suffix}_03.grads"
    np.full((NY, NX), 3, dtype="<f4").tofile(later)
    native_log = fixture / "EXP2/native.log"
    # The native logs include a compile-time diff before the runtime.
    diff_header = (
        "diff --git a/source/da_driver.silam.mod.f90 "
        "b/source/da_driver.silam.mod.f90\n"
        "+ call msg('fallback to background')\n"
        "+ call da_msg('Applying iteration (cost): 3')\n"
    )
    analysis_time = "23:00:0.0"
    if label == "wrong-log-time":
        analysis_time = "22:00:0.0"
    runtime = (
        "Serial version\n"
        "Analysis time:1800-01-01 00:00:0.0\n"
        f"4DVAR: Analysis time: {YEAR}-03-09 {analysis_time}\n"
        "4DVAR: Applying iteration (L-curve):2\n"
        f"4DVAR: Analysis written to {analysis}\n"
    )
    if label == "runtime-fallback":
        runtime += "4DVAR: fallback to background\n"
    elif label == "duplicate-analysis-time":
        runtime += f"4DVAR: Analysis time: {YEAR}-03-09 22:00:0.0\n"
    elif label == "duplicate-banner":
        runtime += "Serial version\n"
    elif label == "missing-banner":
        runtime = runtime.removeprefix("Serial version\n")
    native_log.write_text(diff_header + runtime, encoding="utf-8")
    (fixture / "EXP2/run.log").write_text(
        diff_header + f"Serial version\nLog file: {native_log}\n",
        encoding="utf-8",
    )
    mask_path, ratio_path = fixture / "mask.nc", fixture / "bias_ratio.nc"
    for path in (mask_path, ratio_path):
        is_mask = path == mask_path
        with Dataset(path, "w", format="NETCDF4") as nc:
            nc.species = SPECIES
            if is_mask:
                nc.year = 2021 if label == "wrong-mask-year" else YEAR
            else:
                nc.source_years = "2020,2021"
                nc.source_experiment = "EXP2"
            for name, reference_values, unit in (
                ("lat", lat, "degrees_north"),
                ("lon", lon, "degrees_east"),
            ):
                coord_values = (
                    reference_values[::-1]
                    if label == "reverse" and name == "lat"
                    else reference_values
                )
                nc.createDimension(name, len(coord_values))
                var = nc.createVariable(name, "f8", (name,))
                var.units = unit
                var[:] = coord_values
            if is_mask:
                nc.createDimension("time", 1)
                time = nc.createVariable("time", "f8", ("time",))
                time.units = f"seconds since {YEAR}-03-01 00:00:00 UTC"
                time.calendar = "standard"
                time[:] = 0
                var = nc.createVariable(
                    "birch_fraction", "f4", ("time", "lat", "lon")
                )
                values = fraction[::-1] if label == "reverse" else fraction
                var[0] = values
            else:
                var = nc.createVariable("bias_ratio", "f8", ("lat", "lon"))
                values = ratio.copy()
                if label == "undefined":
                    values[target] = 0
                if label == "nonphysical":
                    # Even zero annual scale needs a valid divisor.
                    values[negative] = -1
                if label == "nonfinite":
                    values[0, 0] = np.nan
                var[:] = values[::-1] if label == "reverse" else values
            var.units = "m" if label == "units" else "1"
    destination = fixture / "out"
    command = [
        sys.executable,
        "-B",
        str(script),
        "--analysis-dir",
        str(analysis_dir),
        "--ratio",
        str(ratio_path),
        "--mask",
        str(mask_path),
        "--year",
        str(YEAR),
        "--out",
        str(destination),
    ]
    result = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
        command,
        check=False,
        capture_output=True,
        text=True,
    )
    diagnostic = result.stdout + result.stderr
    (fixture / "merge.log").write_text(diagnostic, encoding="utf-8")
    if failure:
        if not (result.returncode != 0 and failure in diagnostic.lower()):
            message = (
                f"{label}: expected {failure} rejection, got {diagnostic}"
            )
            raise AssertionError(message)
        if (destination / "final_corr.nc").exists():
            raise AssertionError(label)
        continue
    if not (result.returncode == 0):
        message = f"{label}: {diagnostic}"
        raise AssertionError(message)
    with Dataset(destination / "annual_scale.nc") as nc:
        np.testing.assert_array_equal(nc["annual_scale_raw"][0], annual)
        np.testing.assert_array_equal(
            nc["annual_scale_effective"][0], np.maximum(annual, 0)
        )
    with Dataset(destination / "final_corr.nc") as nc:
        if not (set(nc.variables) == {"lat", "lon", "time", "pollen_corr"}):
            message = "A16 found duplicate or unexpected correction fields"
            raise AssertionError(message)
        if not (nc.year == YEAR):
            message = "A16 failed: nc.year == YEAR"
            raise AssertionError(message)
        if not (nc.species == SPECIES):
            message = "A16 failed: nc.species == SPECIES"
            raise AssertionError(message)
        if not (nc["pollen_corr"].units == "1"):
            message = "A16 failed: nc['pollen_corr'].units == '1'"
            raise AssertionError(message)
        if not (nc["pollen_corr"].dimensions == ("time", "lat", "lon")):
            message = "A16 wrong correction dimension order"
            raise AssertionError(message)
        actual = nc["pollen_corr"][0]
        np.testing.assert_allclose(
            actual, np.maximum(annual, 0) / ratio, rtol=0, atol=1e-6
        )
        if not (abs(actual[target] - 1.5) < SCALE_TOL):
            message = "A16 failed: abs(actual[target] - 1.5) < SCALE_TOL"
            raise AssertionError(message)
        if not (actual[negative] == 0):
            message = "A16 failed: actual[negative] == 0"
            raise AssertionError(message)
        if not (np.all((actual * fraction)[fraction == 0] == 0)):
            message = "A16 nonzero emissions in a zero-source cell"
            raise AssertionError(message)
        if not (
            nc.bias_ratio_sha256
            == hashlib.sha256(ratio_path.read_bytes()).hexdigest()
        ):
            message = "A16 ratio checksum differs"
            raise AssertionError(message)
    before = (destination / "final_corr.nc").read_bytes()
    repeated = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
        command,
        check=False,
        capture_output=True,
        text=True,
    )
    if not (repeated.returncode != 0):
        message = "A16 failed: repeated.returncode != 0"
        raise AssertionError(message)
    if not ((destination / "final_corr.nc").read_bytes() == before):
        message = "A16 duplicate invocation changed the correction"
        raise AssertionError(message)

sys.stdout.write("A16 synthetic: PASS\n")
if args.stage == "synthetic":
    sys.exit(0)
if args.replay_dir is None:
    message = (
        "BLOCKED A16: --replay-dir with independent model outputs required"
    )
    raise AssertionError(message)

# Prepare cold-start controls and common weather for the replay cases.
# Source runs share a single birch cell and differ by the correction.
replay = args.replay_dir.resolve()
replay_masks = {}
replay_sources = {}
replay_series: dict[str, dict[datetime, tuple[np.ndarray, np.ndarray]]] = {}
REPLAY_RTOL, REPLAY_ATOL = 1e-4, 1e-6
RELEASE_TOL, SINGLE_CORR_TOL = 0.01, 0.015
roles = (
    "zero-baseline",
    "zero-unit",
    "source-baseline",
    "source-unit",
    "source-scaled",
)
for role in roles:
    case = replay / role
    source_file = case / "source.ini"
    if not source_file.is_file():
        message = f"BLOCKED A16: missing {source_file}"
        raise AssertionError(message)
    src = source_file.read_text(encoding="utf-8")
    ctrl = (case / "case.ctrl").read_text(encoding="utf-8")
    if not (re.search(r"(?mi)^\s*direction_in_time\s*=\s*FORWARD\s*$", ctrl)):
        message = f"{role}: not forward"
        raise AssertionError(message)
    if re.search(r"(?mi)^\s*LIST\s*=\s*DATA_ASSIMILATION\s*$", ctrl):
        raise AssertionError(role)
    mask_entries = re.findall(
        r"(?mi)^\s*supplementary_file\s*=\s*NETCDF:birch_mask\s+(\S+)\s*$", src
    )
    corrections = re.findall(
        r"(?mi)^\s*supplementary_file\s*=\s*"
        r"(.*(?:birch_corr|pollen_corr).*?)\s*$",
        src,
    )
    if not (len(mask_entries) == len(corrections) == 1):
        raise AssertionError(role)
    with Dataset(case / mask_entries[0]) as nc:
        mask = np.ma.filled(nc["birch_fraction"][0], np.nan)
    if not (np.isfinite(mask).all() and mask.shape == (NY, NX)):
        raise AssertionError(role)
    if not (np.count_nonzero(mask) == int(role.startswith("source"))):
        raise AssertionError(role)
    replay_masks[role] = mask
    expected_field = np.ones((NY, NX))
    if role.endswith("scaled"):
        expected_field[mask > 0] = 1.5
    if role.endswith("baseline"):
        if not (
            corrections
            == ["TEST_FIELD pollen_corr_POLLEN_BIRCH_m22 SURFACE_LEVEL 1.0"]
        ):
            raise AssertionError(role)
    else:
        match = re.fullmatch(r"NETCDF:birch_corr\s+(\S+)", corrections[0])
        if not (match):
            raise AssertionError(role)
        with Dataset(case / match[1]) as nc:
            if not (nc["pollen_corr"].units == "1"):
                raise AssertionError(role)
            if not (nc["pollen_corr"].dimensions == ("time", "lat", "lon")):
                raise AssertionError(role)
            np.testing.assert_allclose(nc["lat"][:], lat, rtol=0, atol=5e-6)
            np.testing.assert_allclose(nc["lon"][:], lon, rtol=0, atol=5e-6)
            np.testing.assert_array_equal(nc["pollen_corr"][0], expected_field)
    replay_sources[role] = (
        src.replace(mask_entries[0], "<mask>").replace(
            corrections[0], "<correction>"
        ),
        ctrl.replace(str(case), "<case>"),
    )
    frames = {}
    for path in sorted((case / "hourly").glob("*.nc4")):
        with Dataset(path) as nc:
            names = {}
            for prefix, unit in (("cnc", "number/m3"), ("emf", "number/m2s")):
                matching = [
                    name
                    for name in nc.variables
                    if name.startswith(f"{prefix}_{SPECIES}_m22")
                ]
                if not (len(matching) == 1):
                    raise AssertionError((role, path, prefix))
                if not (nc[matching[0]].units == unit):
                    raise AssertionError((role, prefix))
                names[prefix] = matching[0]
            cnc, emf = nc[names["cnc"]], nc[names["emf"]]
            if not (
                cnc.shape[1:] == (6, NY, NX) and emf.shape[1:] == (NY, NX)
            ):
                raise AssertionError(role)
            np.testing.assert_allclose(nc["lat"][:], lat, rtol=0, atol=5e-6)
            np.testing.assert_allclose(nc["lon"][:], lon, rtol=0, atol=5e-6)
            np.testing.assert_allclose(
                nc[cnc.dimensions[1]][:],
                [25, 100, 350, 1050, 2550, 5050],
                rtol=0,
                atol=5e-6,
            )
            dates = num2date(
                nc["time"][:],
                nc["time"].units,
                nc["time"].calendar,
                only_use_cftime_datetimes=False,
            )
            for index, date in enumerate(
                np.asarray(dates, dtype=object).reshape(-1)
            ):
                stamp = date.replace(tzinfo=timezone.utc)
                if not (stamp not in frames):
                    raise AssertionError((role, stamp))
                concentration = np.ma.filled(cnc[index, 0], np.nan)
                emission = np.ma.filled(emf[index], np.nan)
                if not (
                    np.isfinite(concentration).all()
                    and np.isfinite(emission).all()
                ):
                    raise AssertionError((role, stamp))
                if not (np.all(concentration >= 0) and np.all(emission >= 0)):
                    raise AssertionError((role, stamp))
                if emission[mask == 0].any():
                    raise AssertionError((role, stamp))
                frames[stamp] = concentration, emission
    if not (frames):
        raise AssertionError(role)
    stamps = sorted(frames)
    if not (stamps[0] == datetime(YEAR, 3, 1, tzinfo=timezone.utc)):
        raise AssertionError(role)
    if not (all(np.diff(stamps) == timedelta(hours=1))):
        raise AssertionError(role)
    if any(field.any() for field in frames[stamps[0]]):
        raise AssertionError(role)
    replay_series[role] = frames

for base, compare in (
    ("zero-baseline", "zero-unit"),
    ("source-baseline", "source-unit"),
    ("source-baseline", "source-scaled"),
):
    np.testing.assert_array_equal(replay_masks[base], replay_masks[compare])
    if not (replay_sources[base] == replay_sources[compare]):
        raise AssertionError(compare)
    base_frames, comparison_frames = (
        replay_series[base],
        replay_series[compare],
    )
    if not (base_frames.keys() == comparison_frames.keys()):
        raise AssertionError(compare)
    if compare.endswith("unit"):
        for stamp, fields in base_frames.items():
            for baseline, candidate in zip(
                fields, comparison_frames[stamp], strict=True
            ):
                np.testing.assert_allclose(
                    candidate,
                    baseline,
                    rtol=REPLAY_RTOL,
                    atol=REPLAY_ATOL,
                    err_msg=f"{compare} {stamp}",
                )
    else:
        cell = replay_masks[base] > 0
        baseline_total = (
            sum(
                float(frame[1][cell].sum(dtype="f8"))
                for frame in base_frames.values()
            )
            * 3600
        )
        corrected_total = (
            sum(
                float(frame[1][cell].sum(dtype="f8"))
                for frame in comparison_frames.values()
            )
            * 3600
        )
        expected_total = float(replay_masks[base][cell][0]) * 1e8
        if not (abs(baseline_total / expected_total - 1) <= RELEASE_TOL):
            raise AssertionError((base, baseline_total, expected_total))
        if not (
            abs(corrected_total / baseline_total - 1.5) <= SINGLE_CORR_TOL
        ):
            raise AssertionError((compare, corrected_total, baseline_total))
        sys.stdout.write(
            f"A16 released fraction={baseline_total / expected_total:.6f}; "
            f"single correction ratio={corrected_total / baseline_total:.6f}\n"
        )
if not (
    all(
        not field.any()
        for frames in (
            replay_series["zero-baseline"],
            replay_series["zero-unit"],
        )
        for pair in frames.values()
        for field in pair
    )
):
    message = "A16 failed: all((not field.any() for frames in (repla"
    raise AssertionError(message)
if not (
    any(pair[0].any() for pair in replay_series["source-baseline"].values())
):
    message = "A16 source case has no concentration signal"
    raise AssertionError(message)
sys.stdout.write("A16 model replay: PASS\n")
if args.stage == "replay":
    sys.exit(0)

# Recompute maps from the immutable analysis and shared ratio.
# Verify the actual EXP3 configuration and emissions.
ratio_path = runs / "calibration/bias_ratio.nc"
data = Path(os.environ["D"])
for year in (2020, 2021):
    annual_dir = runs / str(year)
    destination = evidence / str(year)
    mask_path = data / "inputs/birch" / str(year) / "mask.nc"
    command = [
        sys.executable,
        "-B",
        str(script),
        "--analysis-dir",
        str(annual_dir / "EXP2/iteration"),
        "--ratio",
        str(ratio_path),
        "--year",
        str(year),
        "--mask",
        str(mask_path),
        "--out",
        str(destination),
    ]
    subprocess.run(command, check=True)  # ruff: ignore[subprocess-without-shell-equals-true]
    for filename, output_fields in (
        ("annual_scale.nc", ("annual_scale_raw", "annual_scale_effective")),
        ("final_corr.nc", ("pollen_corr",)),
    ):
        with (
            Dataset(annual_dir / filename) as actual_nc,
            Dataset(destination / filename) as expected_nc,
        ):
            for attribute in (
                "year",
                "species",
                "analysis_sha256",
                "bias_ratio_sha256",
                "mask_sha256",
                "selected_iteration",
            ):
                if not (
                    actual_nc.getncattr(attribute)
                    == expected_nc.getncattr(attribute)
                ):
                    raise AssertionError((year, filename, attribute))
            for field_name in output_fields:
                np.testing.assert_array_equal(
                    actual_nc[field_name][:], expected_nc[field_name][:]
                )
            for coord_name in ("time", "lat", "lon"):
                np.testing.assert_array_equal(
                    actual_nc[coord_name][:], expected_nc[coord_name][:]
                )
    case = annual_dir / "EXP3"
    src = (case / "source.ini").read_text(encoding="utf-8")
    ctrl = (case / "case.ctrl").read_text(encoding="utf-8")
    corrections = re.findall(
        r"(?mi)^\s*supplementary_file\s*=\s*"
        r"(.*(?:birch_corr|pollen_corr).*?)\s*$",
        src,
    )
    if not (
        corrections == [f"NETCDF:birch_corr {annual_dir / 'final_corr.nc'}"]
    ):
        raise AssertionError((year, corrections))
    if re.search(r"(?mi)^\s*LIST\s*=\s*DATA_ASSIMILATION\s*$", ctrl):
        raise AssertionError(year)
    if not (
        re.search(rf"(?mi)^\s*start_time\s*=\s*{year} 3 1 0 0 0\.\s*$", ctrl)
    ):
        raise AssertionError(year)
    if not (
        re.search(rf"(?mi)^\s*end_time\s*=\s*{year} 7 1 0 0 0\.\s*$", ctrl)
    ):
        raise AssertionError(year)
    with Dataset(mask_path) as nc:
        active = nc["birch_fraction"][0] > 0
    season_stamps: set[datetime] = set()
    start = datetime(year, 3, 1, tzinfo=timezone.utc)
    paths = sorted((case / "hourly").glob("*.nc4"))
    expected_days = 123
    if not (len(paths) == expected_days):
        raise AssertionError((year, len(paths)))
    for path in paths:
        with Dataset(path) as nc:
            dates = num2date(
                nc["time"][:],
                nc["time"].units,
                nc["time"].calendar,
                only_use_cftime_datetimes=False,
            )
            emission_names = [
                name
                for name in nc.variables
                if name.startswith(f"emf_{SPECIES}_m22")
            ]
            if not (
                len(emission_names) == 1
                and nc[emission_names[0]].units == "number/m2s"
            ):
                raise AssertionError(path)
            emissions = np.ma.filled(nc[emission_names[0]][:], np.nan)
            if not (np.isfinite(emissions).all() and np.all(emissions >= 0)):
                raise AssertionError(path)
            if emissions[:, ~active].any():
                raise AssertionError(path)
            np.testing.assert_allclose(nc["lat"][:], lat, rtol=0, atol=5e-6)
            np.testing.assert_allclose(nc["lon"][:], lon, rtol=0, atol=5e-6)
            for index, date in enumerate(
                np.asarray(dates, dtype=object).reshape(-1)
            ):
                stamp = date.replace(tzinfo=timezone.utc)
                if not (stamp not in season_stamps):
                    raise AssertionError((year, stamp))
                if stamp == start and emissions[index].any():
                    raise AssertionError((year, stamp))
                season_stamps.add(stamp)
    if not (
        season_stamps
        == {start + timedelta(hours=hour) for hour in range(2929)}
    ):
        raise AssertionError(year)

sys.stdout.write("A16: PASS for both EXP3 years\n")
