"""Check the synthetic ERA5 conversion (A3) or the public pilot (A4)."""

import argparse
import hashlib
import json
import os
from datetime import datetime, timedelta, timezone
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import eccodes
import numpy as np
import zarr
from numcodecs import Blosc


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("acceptance", choices=("A3", "A4"))
args = parser.parse_args()

source = Path(os.environ["S"]).resolve()
data = Path(os.environ["D"]).resolve()
run = Path(os.environ["R"]).resolve()
assert Path.cwd().resolve() == source, (Path.cwd(), source)

model_fields = {
    "u_component_of_wind": (131, "m s**-1", 1.0),
    "v_component_of_wind": (132, "m s**-1", 2.0),
    "temperature": (130, "K", 265.0),
    "specific_humidity": (133, "kg kg**-1", 0.002),
    "specific_cloud_liquid_water_content": (246, "kg kg**-1", 0.0003),
    "specific_cloud_ice_water_content": (247, "kg kg**-1", 0.0001),
}
surface_fields = {
    "surface_pressure": (134, "Pa", 100000.0),
    "2m_temperature": (167, "K", 278.0),
    "2m_dewpoint_temperature": (168, "K", 275.0),
    "10m_u_component_of_wind": (165, "m s**-1", 3.0),
    "10m_v_component_of_wind": (166, "m s**-1", 2.0),
    "large_scale_precipitation": (142, "m", 0.00025),
    "convective_precipitation": (143, "m", 0.0001),
    "total_cloud_cover": (164, "(0 - 1)", 0.3),
    "forecast_surface_roughness": (244, "m", 0.1),
    "snow_depth": (141, "m of water equivalent", 0.01),
    "volumetric_soil_water_layer_1": (39, "m**3 m**-3", 0.2),
    "leaf_area_index_high_vegetation": (67, "m**2 m**-2", 1.5),
    "leaf_area_index_low_vegetation": (66, "m**2 m**-2", 1.0),
}
levels = list(range(61, 138))
constant_fields = {
    param: value
    for param, _, value in (*model_fields.values(), *surface_fields.values())
    if param not in {131, 134, 142, 143}
}
water_equivalent = {
    141: ("sd", "lwe_thickness_of_surface_snow_amount"),
    142: ("lsp", "lwe_thickness_of_stratiform_precipitation_amount"),
    143: ("cp", "lwe_thickness_of_convective_precipitation_amount"),
}
start = datetime(2020, 3, 1, tzinfo=timezone.utc)
hours = [start + timedelta(hours=hour) for hour in range(-1, 25)]
hour_labels = [stamp.strftime("%Y%m%d%H") for stamp in hours]
hour_utc = [stamp.strftime("%Y-%m-%dT%H:%M:%SZ") for stamp in hours]

check_root = run / "checks" / args.acceptance
check_root.mkdir(parents=True, exist_ok=True)
check = Path(
    tempfile.mkdtemp(
        prefix="a03_midnight-" if args.acceptance == "A3" else "a04_pilot-",
        dir=check_root,
    )
)
print(f"{args.acceptance} evidence: {check}", flush=True)

if args.acceptance == "A3":
    fixture = check / "arco"
    fixture.mkdir()
    latitude = np.arange(51.75, 46.0, -0.25, dtype=np.float32)
    longitude = np.arange(7.75, 15.5, 0.25, dtype=np.float32)
    hybrid = np.random.default_rng(37).permutation(np.arange(1, 138, dtype=np.int32))
    time = np.arange(len(hours), dtype=np.int32)
    time_units = "hours since 2020-02-29 23:00:00"
    compressor = Blosc(cname="zstd", clevel=3, shuffle=Blosc.SHUFFLE, blocksize=2048)
    for is_model, name, fields in (
        (True, "model-level-1h-0p25deg.zarr-v1", model_fields),
        (False, "full_37-1h-0p25deg-chunk-1.zarr-v3", surface_fields),
    ):
        group = zarr.open_group(str(fixture / name), mode="w")
        group.attrs.update(
            valid_time_start=hour_utc[0], valid_time_stop=hour_utc[-1]
        )
        coordinates = {"time": time, "latitude": latitude, "longitude": longitude}
        if is_model:
            coordinates["hybrid"] = hybrid
        for dim, values in coordinates.items():
            coordinate = group.create_dataset(
                dim,
                data=values,
                chunks=(len(values),),
                compressor=compressor,
                fill_value=None,
            )
            coordinate.attrs["_ARRAY_DIMENSIONS"] = [dim]
        group["time"].attrs.update(units=time_units, calendar="proleptic_gregorian")
        group["latitude"].attrs["units"] = "degrees_north"
        group["longitude"].attrs["units"] = "degrees_east"
        if is_model:
            group["hybrid"].attrs["units"] = "1"
            dimensions = ["time", "hybrid", "latitude", "longitude"]
            shape = tuple(len(coordinates[dim]) for dim in dimensions)
            chunks = (1, 18, len(latitude), len(longitude))
        else:
            dimensions = ["time", "latitude", "longitude"]
            shape = tuple(len(coordinates[dim]) for dim in dimensions)
            chunks = (1, len(latitude), len(longitude))
        for field, (param, unit, value) in fields.items():
            values = np.full(shape, value, dtype=np.float32)
            if param == 131:
                values += hybrid[None, :, None, None] / 10
                values += latitude[None, None, :, None] / 100
                values += longitude[None, None, None, :] / 1000
                values += time[:, None, None, None] / 100
            if param == 134:
                values += 10 * latitude[None, :, None] + longitude[None, None, :]
            if param in {142, 143}:
                scale = 1.0 if param == 142 else 0.2
                values[:2] = np.reshape([0.001 * scale, 0.002 * scale], (2, 1, 1))
            array = group.create_dataset(
                field, data=values, chunks=chunks, compressor=compressor
            )
            array.attrs.update(_ARRAY_DIMENSIONS=dimensions, units=unit)
        zarr.consolidate_metadata(str(fixture / name))

    data = check / "valid"
    command = [
        sys.executable,
        "-B",
        "preprocessing/01_prepare_era5.py",
        "--year",
        "2020",
        "--mode",
        "pilot",
        "--root",
        str(data),
    ]
    environment = dict(os.environ, ARCO_ROOT=str(fixture))
    result = subprocess.run(command, env=environment, capture_output=True, text=True)
    (check / "convert.log").write_text(result.stdout + result.stderr, encoding="utf-8")
    assert result.returncode == 0, result.stdout + result.stderr

era5 = data / "pilot" / "era5" / "2020"
manifest_path = era5 / "manifest.json"
assert manifest_path.is_file(), f"BLOCKED: missing {manifest_path}"
manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
assert manifest["interval_start"] == hour_utc[1], manifest["interval_start"]
assert manifest["interval_end"] == hour_utc[-1], manifest["interval_end"]
assert manifest["interval_hours"] == 24, manifest["interval_hours"]
assert manifest["interpolation_endpoints"] == [hour_utc[0], hour_utc[-1]], manifest
assert manifest["stored_times"] == hour_utc, manifest["stored_times"]
assert manifest["levels"] == levels, manifest["levels"]
assert manifest["year"] == 2020 and manifest["mode"] == "pilot"

expected_files = {f"{stamp}.{suffix}" for stamp in hour_labels for suffix in ("ml", "sfc")}
actual_files = {path.name for path in era5.iterdir() if path.suffix in {".ml", ".sfc"}}
assert expected_files == set(manifest["files"]) == actual_files, actual_files ^ expected_files
pv = None
mm = {142: [], 143: []}
for stamp, label in zip(hours, hour_labels):
    for suffix in ("ml", "sfc"):
        path = era5 / f"{label}.{suffix}"
        item = manifest["files"][path.name]
        assert path.stat().st_size == item["bytes"], path
        assert hashlib.sha256(path.read_bytes()).hexdigest() == item["sha256"], path
        grouped_levels = {}
        with path.open("rb") as stream:
            while (message := eccodes.codes_grib_new_from_file(stream)) is not None:
                try:
                    param = eccodes.codes_get(message, "paramId")
                    level = eccodes.codes_get(message, "level")
                    key = (path.name, param, level)
                    grouped_levels.setdefault(param, []).append(level)
                    assert eccodes.codes_get(message, "Ni") == 29, key
                    assert eccodes.codes_get(message, "Nj") == 21, key
                    assert eccodes.codes_get(message, "validityDate") == int(label[:8]), key
                    assert eccodes.codes_get(message, "validityTime") == int(label[8:]) * 100, key
                    assert eccodes.codes_get(message, "centre") == "ecmf", key
                    assert eccodes.codes_get(message, "numberOfMissing") == 0, key
                    assert eccodes.codes_get(message, "gridType") == "regular_ll", key
                    points = np.column_stack(
                        [
                            eccodes.codes_get_array(message, "latitudes"),
                            eccodes.codes_get_array(message, "longitudes"),
                        ]
                    )
                    np.testing.assert_array_equal(
                        points[:, 0], np.repeat(np.arange(51.5, 46.25, -0.25), 29)
                    )
                    np.testing.assert_array_equal(
                        points[:, 1], np.tile(np.arange(8.0, 15.25, 0.25), 21)
                    )
                    values = eccodes.codes_get_values(message)
                    assert values.shape == (29 * 21,) and np.isfinite(values).all(), key
                    if args.acceptance == "A3" and param in constant_fields:
                        np.testing.assert_allclose(
                            values, constant_fields[param], rtol=2e-6, atol=1e-9
                        )
                    if param in water_equivalent:
                        short_name, cf_name = water_equivalent[param]
                        assert eccodes.codes_get(message, "shortName") == short_name, key
                        assert eccodes.codes_get(message, "cfName") == cf_name, key
                        assert eccodes.codes_get(message, "units") in {"m", "m of water equivalent"}, key
                    step_type = eccodes.codes_get(message, "stepType")
                    if suffix == "ml":
                        assert eccodes.codes_get(message, "typeOfLevel") == "hybrid", key
                        coefficients = eccodes.codes_get_array(message, "pv")
                        assert len(coefficients) == 276, key
                        if pv is None:
                            pv = coefficients
                            np.testing.assert_allclose(pv[[0, 1, 137, 138, 274, 275]],
                                                       [0, 2.000365, 0, 0, 0.997630, 1],
                                                       rtol=0, atol=1e-6)
                            half_pressure = pv[:138] + 101325 * pv[138:]
                            assert np.all(np.diff(half_pressure) > 0)
                            np.testing.assert_allclose(
                                [
                                    (half_pressure[60] + half_pressure[61]) / 200,
                                    (half_pressure[136] + half_pressure[137]) / 200,
                                ],
                                [103.7100, 1012.0494],
                                rtol=0,
                                atol=0.0001,
                            )
                            assert hashlib.sha256(np.asarray(pv, dtype="<f4").tobytes()).hexdigest() == (
                                "a767c2208bf3f831f2b69ec7a2553f1cd5c918ebaa47205f44b3fd311c3e9d17"
                            ), key
                        else:
                            np.testing.assert_array_equal(coefficients, pv)
                        if args.acceptance == "A3" and param == 131:
                            elapsed = (stamp - hours[0]).total_seconds() / 3600
                            expected = (
                                1 + level / 10 + points[:, 0] / 100
                                + points[:, 1] / 1000 + elapsed / 100
                            )
                            np.testing.assert_allclose(values, expected, rtol=0, atol=3e-6)
                    elif param == 134:
                        assert eccodes.codes_get(message, "typeOfLevel") == "surface", key
                        assert np.all((values > 60000) & (values < 115000)), key
                        if args.acceptance == "A3":
                            expected = 100000 + 10 * points[:, 0] + points[:, 1]
                            np.testing.assert_allclose(values, expected, rtol=0, atol=0.01)
                    elif param in {165, 166, 167, 168}:
                        assert eccodes.codes_get(message, "typeOfLevel") == "heightAboveGround", key
                        assert level == (10 if param in {165, 166} else 2), key
                    if param in mm:
                        assert step_type == "accum", key
                        assert eccodes.codes_get(message, "startStep") == 0, key
                        assert eccodes.codes_get(message, "endStep") == 1, key
                        reference = stamp - timedelta(hours=1)
                        assert eccodes.codes_get(message, "dataDate") == int(reference.strftime("%Y%m%d")), key
                        assert eccodes.codes_get(message, "dataTime") == reference.hour * 100, key
                        if args.acceptance == "A3" and stamp in hours[:2]:
                            np.testing.assert_allclose(values, values[0], rtol=0, atol=1e-10)
                            mm[param].append(values[0] * 1000)
                    else:
                        assert step_type == "instant", key
                        assert eccodes.codes_get(message, "endStep") == 0, key
                finally:
                    eccodes.codes_release(message)
        if suffix == "ml":
            assert grouped_levels == {param: levels for param, _, _ in model_fields.values()}, path
        else:
            expected_levels = {165: 10, 166: 10, 167: 2, 168: 2}
            assert grouped_levels == {
                param: [expected_levels.get(param, 0)] for param, _, _ in surface_fields.values()
            }, path

if args.acceptance == "A3":
    assert len(mm[142]) == len(mm[143]) == 2, mm
    assert abs(mm[142][0] - 1) < 0.001 and abs(mm[142][1] - 2) < 0.001, mm
    np.testing.assert_allclose(mm[143], [0.2, 0.4], rtol=0, atol=0.001)
    with (check / "grib_ls.txt").open("w", encoding="utf-8") as log:
        subprocess.run(
            [
                "grib_ls",
                "-p",
                "shortName,paramId,typeOfLevel,level,stepType,startStep,endStep,validityDate,validityTime",
                str(era5 / "2020030100.sfc"),
            ],
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True,
        )
    before = manifest["files"]
    shutil.copy2(manifest_path, check / "manifest.before-resume.json")
    manifest_path.unlink()
    resume_file = era5 / "2020030100.sfc"
    resume_file.unlink()
    result = subprocess.run(command, env=environment, capture_output=True, text=True)
    (check / "resume.log").write_text(result.stdout + result.stderr, encoding="utf-8")
    assert result.returncode == 0, result.stdout + result.stderr
    assert json.loads(manifest_path.read_text(encoding="utf-8"))["files"] == before
    assert hashlib.sha256(resume_file.read_bytes()).hexdigest() == before[resume_file.name]["sha256"]

    missing_fixture = check / "arco_missing_70"
    shutil.copytree(fixture, missing_fixture)
    model_store = missing_fixture / "model-level-1h-0p25deg.zarr-v1"
    group = zarr.open_group(str(model_store), mode="a")
    keep = hybrid != 70
    group["hybrid"].resize(int(keep.sum()))
    group["hybrid"][:] = hybrid[keep]
    for name in model_fields:
        array = group[name]
        values = np.asarray(array)[:, keep, :, :]
        array.resize(values.shape)
        array[:] = values
    zarr.consolidate_metadata(str(model_store))
    missing_root = check / "missing_70"
    result = subprocess.run(
        [*command[:-1], str(missing_root)],
        env=dict(environment, ARCO_ROOT=str(missing_fixture)),
        capture_output=True,
        text=True,
    )
    failure = result.stdout + result.stderr
    (check / "missing_70.log").write_text(failure, encoding="utf-8")
    assert result.returncode != 0 and "70" in failure, failure
    assert not list(missing_root.rglob("*.ml")) and not list(missing_root.rglob("manifest.json"))
    broken = era5 / "2020030100.ml"
    with broken.open("r+b") as stream:
        original = stream.read(1)
        stream.seek(0)
        stream.write(b"X")
    try:
        result = subprocess.run(command, env=environment, capture_output=True, text=True)
        failure = result.stdout + result.stderr
        (check / "damaged.log").write_text(failure, encoding="utf-8")
        assert result.returncode != 0 and broken.name in failure, failure
    finally:
        with broken.open("r+b") as stream:
            stream.write(original)
else:
    assert manifest["backend"] == "public_gcs_https", manifest["backend"]
    resources = manifest["resources"]
    for key in (
        "network_response_bytes",
        "peak_disk_bytes",
        "peak_rss_bytes",
        "wall_seconds",
        "projected_two_season_network_bytes",
        "projected_two_season_disk_bytes",
        "projected_two_season_wall_seconds",
    ):
        assert resources[key] > 0, (key, resources)
    repeat = manifest["repeat"]
    assert repeat["object"] and repeat["generation"] and repeat["range"][0] <= repeat["range"][1], repeat
    assert len(repeat["sha256"]) == 2 and repeat["sha256"][0] == repeat["sha256"][1], repeat
    assert len(repeat["sha256"][0]) == 64, repeat
    byte_count = 0
    repeats = []
    chunk_count = 0
    object_ranges = {}
    receipts = era5 / manifest["range_log"]
    assert receipts.is_file(), f"BLOCKED: missing {receipts}"
    with receipts.open("rb") as stream:
        assert hashlib.file_digest(stream, "sha256").hexdigest() == manifest["range_log_sha256"]
    with receipts.open(encoding="utf-8") as stream:
        for line in stream:
            receipt = json.loads(line)
            byte_count += receipt["bytes"]
            if receipt["kind"] == "data":
                chunk_count += 1
                start_byte, end_byte = receipt["range"]
                assert receipt["status"] == 206 and receipt["generation"], receipt
                object_bytes = receipt["object_bytes"]
                assert 0 <= start_byte <= end_byte < object_bytes, receipt
                assert receipt["bytes"] == end_byte - start_byte + 1 < object_bytes, receipt
                assert receipt["content_range"] == f"bytes {start_byte}-{end_byte}/{object_bytes}", receipt
                object_key = (receipt["object"], receipt["generation"], object_bytes)
                object_ranges.setdefault(object_key, []).append((start_byte, end_byte))
                if (
                    receipt["object"] == repeat["object"]
                    and receipt["generation"] == repeat["generation"]
                    and receipt["range"] == repeat["range"]
                ):
                    repeats.append(receipt["sha256"])
    assert chunk_count > 0 and len(repeats) == 2 and repeats == repeat["sha256"], repeats
    assert byte_count == resources["network_response_bytes"], (byte_count, resources)
    total_hours = 3072 + 3048 + 4
    projection = total_hours / len(hours)
    assert resources["projected_two_season_network_bytes"] == round(byte_count * projection)
    assert resources["projected_two_season_disk_bytes"] == round(resources["peak_disk_bytes"] * projection)
    assert abs(resources["projected_two_season_wall_seconds"] - resources["wall_seconds"] * projection) < 0.001
    for object_key, ranges in object_ranges.items():
        end = -1
        covered = 0
        for first, last in sorted(ranges):
            covered += max(0, last - max(first - 1, end))
            end = max(end, last)
        assert covered < object_key[2], (object_key, covered)
    print(json.dumps(resources, sort_keys=True))

summary = {
    "id": args.acceptance,
    "status": "PASS",
    "interval_hours": 24,
    "interpolation_endpoints": manifest["interpolation_endpoints"],
    "files": len(expected_files),
    "model_fields_per_hour": 6 * len(levels),
    "surface_fields_per_hour": len(surface_fields),
    "grid": [29, 21],
    "manifest_sha256": hashlib.sha256(manifest_path.read_bytes()).hexdigest(),
}
if args.acceptance == "A3":
    summary["precipitation_mm"] = mm
else:
    summary.update(resources=resources, repeat=repeat)
(check / "result.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
print(json.dumps(summary, sort_keys=True))
