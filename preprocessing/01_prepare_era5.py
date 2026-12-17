"""Prepare hourly regional ERA5 GRIB files from the public Google ARCO store."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
from email.utils import parsedate_to_datetime
import fcntl
import hashlib
from itertools import product
import json
import os
from pathlib import Path
import re
import resource
import struct
import tempfile
import time
from urllib.parse import quote
from urllib.request import getproxies, proxy_bypass

import eccodes
from numcodecs import Blosc, get_codec
import numpy as np
import urllib3
from urllib3.exceptions import ProtocolError, ReadTimeoutError
from urllib3.util import Retry
import zarr


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--year", type=int, required=True, choices=(2020, 2021))
parser.add_argument("--mode", choices=("pilot", "season"), required=True)
parser.add_argument("--root", type=Path, required=True)
args = parser.parse_args()
began = time.monotonic()
attempt_id = str(time.time_ns())
converter_sha256 = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()

one_hour = timedelta(hours=1)
if args.mode == "pilot":
    start = datetime(args.year, 3, 1)
    stop = start + timedelta(days=1)
    output = args.root / "pilot" / "era5" / str(args.year)
else:
    start = datetime(args.year, 2, 27)
    stop = datetime(args.year, 7, 4)
    output = args.root / "inputs" / "era5" / str(args.year)
interval_hours = (stop - start) // one_hour
stamps = [start + hour * one_hour for hour in range(-1, interval_hours + 1)]
iso_times = [stamp.strftime("%Y-%m-%dT%H:%M:%SZ") for stamp in stamps]
labels = [stamp.strftime("%Y%m%d%H") for stamp in stamps]
latitudes = np.arange(51.5, 46.25, -0.25)
longitudes = np.arange(8.0, 15.25, 0.25)
levels = np.arange(61, 138)

model_fields = {
    "u_component_of_wind": (131, "m s**-1"),
    "v_component_of_wind": (132, "m s**-1"),
    "temperature": (130, "K"),
    "specific_humidity": (133, "kg kg**-1"),
    "specific_cloud_liquid_water_content": (246, "kg kg**-1"),
    "specific_cloud_ice_water_content": (247, "kg kg**-1"),
}
surface_fields = {
    "surface_pressure": (134, "Pa"),
    "2m_temperature": (167, "K"),
    "2m_dewpoint_temperature": (168, "K"),
    "10m_u_component_of_wind": (165, "m s**-1"),
    "10m_v_component_of_wind": (166, "m s**-1"),
    "large_scale_precipitation": (142, "m"),
    "convective_precipitation": (143, "m"),
    "total_cloud_cover": (164, "(0 - 1)"),
    "forecast_surface_roughness": (244, "m"),
    "snow_depth": (141, "m of water equivalent"),
    "volumetric_soil_water_layer_1": (39, "m**3 m**-3"),
    "leaf_area_index_high_vegetation": (67, "m**2 m**-2"),
    "leaf_area_index_low_vegetation": (66, "m**2 m**-2"),
}
stores = {
    "ml": ("model-level-1h-0p25deg.zarr-v1", model_fields),
    "sfc": ("full_37-1h-0p25deg-chunk-1.zarr-v3", surface_fields),
}

# Exact float32 source coefficients, for an offline Zarr fixture without GRIB_pv.
# The first 138 are A in Pa and the next 138 are B as defined by ECMWF L137.
# https://confluence.ecmwf.int/spaces/UDOC/pages/108117123/L137+model+level+definitions
pv_sha256 = "a767c2208bf3f831f2b69ec7a2553f1cd5c918ebaa47205f44b3fd311c3e9d17"
fixture_pv = np.fromstring(
    """
    0 2.00036502 3.10224104 4.66608381 6.82797718 9.74696636 13.6054239 18.6089306
    24.9857178 32.9857101 42.8792419 54.9554634 69.5205765 86.8958817 107.415741 131.425507
    159.279404 191.338562 227.968948 269.539581 316.420746 368.982361 427.592499 492.616028
    564.413452 643.339905 729.744141 823.967834 926.34491 1037.20117 1156.85364 1285.61035
    1423.77014 1571.62292 1729.44897 1897.51929 2076.09595 2265.43164 2465.77051 2677.34814
    2900.39136 3135.11938 3381.74365 3640.46826 3911.49048 4194.93066 4490.81738 4799.14941
    5119.89502 5452.99072 5798.34473 6156.07422 6526.94678 6911.87061 7311.86914 7727.41211
    8159.354 8608.52539 9076.40039 9562.68262 10065.9785 10584.6318 11116.6621 11660.0674
    12211.5479 12766.873 13324.6689 13881.3311 14432.1396 14975.6152 15508.2568 16026.1152
    16527.3223 17008.7891 17467.6133 17901.6211 18308.4336 18685.7188 19031.2891 19343.5117
    19620.043 19859.3906 20059.9316 20219.6641 20337.8633 20412.3086 20442.0781 20425.7188
    20361.8164 20249.5117 20087.0859 19874.0254 19608.5723 19290.2266 18917.4609 18489.707
    18006.9258 17471.8398 16888.6875 16262.0469 15596.6953 14898.4531 14173.3242 13427.7695
    12668.2578 11901.3398 11133.3047 10370.1758 9617.51562 8880.45312 8163.375 7470.34375
    6804.42188 6168.53125 5564.38281 4993.79688 4457.375 3955.96094 3489.23438 3057.26562
    2659.14062 2294.24219 1961.5 1659.47656 1387.54688 1143.25 926.507812 734.992188
    568.0625 424.414062 302.476562 202.484375 122.101562 62.78125 22.8359375 3.75781298
    0 0
    0 0 0 0 0 0 0 0
    0 0 0 0 0 0 0 0
    0 0 0 0 0 0 0 0
    0 0 0 0 0 0 0 0
    0 0 0 0 0 0 0 0
    0 0 0 0 0 0 0 0
    0 0 0 0 0 0 3.81999996e-08 6.76070022e-06
    2.43480008e-05 5.89219999e-05 0.000111914298 0.0001985774 0.000340379687 0.000561555324 0.000889697927 0.00135280553
    0.00199183798 0.0028571242 0.00397095364 0.00537781464 0.00713337678 0.00926146004 0.0118060224 0.0148156285
    0.0183184519 0.022354845 0.0269635208 0.032176096 0.0380263999 0.0445479602 0.0517730154 0.0597284138
    0.068448253 0.0779583082 0.0882857367 0.0994616672 0.111504652 0.124448128 0.138312891 0.153125033
    0.168910414 0.185689449 0.203491211 0.222332865 0.242244005 0.263241887 0.285354018 0.308598459
    0.332939088 0.358254194 0.384363323 0.411124766 0.438391209 0.466003299 0.493800312 0.521619201
    0.549301147 0.576692164 0.603648067 0.630035818 0.65573597 0.680643022 0.704668999 0.727738738
    0.749796569 0.770797551 0.790716767 0.80953604 0.827256083 0.84388113 0.859431803 0.873929262
    0.887407541 0.899900496 0.911448181 0.922095656 0.931880772 0.940859556 0.949064434 0.956549525
    0.963351727 0.969513416 0.975078404 0.980071604 0.984541893 0.988499522 0.99198401 0.995002508
    0.997630119 1
    """,
    dtype="<f4",
    sep=" ",
)

local_root = os.environ.get("ARCO_ROOT")
backend = "local_zarr" if local_root else "public_gcs_https"
arco_url = "https://storage.googleapis.com/gcp-public-data-arco-era5/ar/"
source_root = str(Path(local_root).resolve()) if local_root else arco_url
manifest_path = output / "manifest.json"
expected = {f"{hour}.{suffix}" for hour in labels for suffix in stores}

output.mkdir(parents=True, exist_ok=True)
lock = (output / ".prepare.lock").open("a", encoding="utf-8")
try:
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
except BlockingIOError:
    raise SystemExit(f"{args.year}: another process is preparing {output}")
if manifest_path.exists():
    old = json.loads(manifest_path.read_text(encoding="utf-8"))
    if (
        old["year"] != args.year
        or old["mode"] != args.mode
        or old["source_root"] != source_root
        or old["stored_times"] != iso_times
        or old.get("converter_sha256") != converter_sha256
        or set(old["files"]) != expected
    ):
        raise SystemExit(f"{args.year}: incompatible ERA5 manifest {manifest_path}")
    with (output / old["range_log"]).open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != old["range_log_sha256"]:
            raise SystemExit(f"{args.year}: damaged range ledger in {output}")
    for filename, record in old["files"].items():
        path = output / filename
        if not path.is_file() or path.stat().st_size != record["bytes"]:
            raise SystemExit(f"{args.year}: missing or damaged {filename}")
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if digest != record["sha256"]:
            raise SystemExit(f"{args.year}: checksum mismatch in {filename}")
    print(f"{args.year}: verified {len(expected)} existing files in {output}")
    raise SystemExit(0)

checkpoint = output / ".hours"
checkpoint.mkdir(exist_ok=True)
preflight_receipts = []
source_metadata = {}
metadata_sha256 = {}
indexes = {}
groups = {}
coefficients = None
workers = 12
if not local_root:
    options = dict(
        maxsize=workers,
        block=True,
        timeout=urllib3.Timeout(connect=12, read=30),
        retries=Retry(
            total=2, connect=2, read=0, redirect=0, status=0, other=0,
            respect_retry_after_header=False,
        ),
    )
    gcs_proxy = None if proxy_bypass("storage.googleapis.com") else getproxies().get("https")
    http = (
        urllib3.ProxyManager(gcs_proxy, **options)
        if gcs_proxy
        else urllib3.PoolManager(**options)
    )

# Coordinate chunks are small. Only the time chunks needed to locate and
# verify the requested timestamps are read. Weather chunks are handled below.
for suffix, (store, fields) in stores.items():
    if local_root:
        path = Path(source_root) / store
        metadata_raw = (path / ".zmetadata").read_bytes()
        groups[suffix] = zarr.open_consolidated(str(path), mode="r")
    else:
        object_name = f"{store}/.zmetadata"
        with http.request(
            "GET",
            arco_url + quote(object_name, safe="/"),
            headers={"Accept-Encoding": "identity"},
            preload_content=False,
        ) as response:
            if response.status != 200 or not response.headers.get("x-goog-generation"):
                raise SystemExit(f"{args.year}: metadata {object_name} HTTP {response.status}")
            metadata_raw = response.read(2_000_001)
            if len(metadata_raw) > 2_000_000:
                raise SystemExit(f"{args.year}: oversized metadata {object_name}")
            preflight_receipts.append(
                {
                    "kind": "metadata",
                    "object": object_name,
                    "status": response.status,
                    "generation": response.headers["x-goog-generation"],
                    "bytes": len(metadata_raw),
                    "sha256": hashlib.sha256(metadata_raw).hexdigest(),
                }
            )
    metadata = json.loads(metadata_raw)["metadata"]
    source_metadata[suffix] = metadata
    metadata_sha256[suffix] = hashlib.sha256(metadata_raw).hexdigest()
    valid = metadata[".zattrs"]
    try:
        first = datetime.fromisoformat(valid["valid_time_start"].removesuffix("Z"))
        last = datetime.fromisoformat(valid["valid_time_stop"].removesuffix("Z"))
    except (KeyError, ValueError) as exc:
        raise SystemExit(f"{args.year}: missing or invalid {store} validity metadata: {exc}")
    if len(valid["valid_time_stop"]) == 10:
        last += timedelta(hours=23)
    if stamps[0] < first or stamps[-1] > last:
        raise SystemExit(f"{args.year}: {store} validity {first} to {last} excludes requested UTC times")
    if suffix == "ml":
        for name in model_fields:
            attributes = metadata.get(f"{name}/.zattrs", {})
            if "GRIB_pv" in attributes:
                candidate = np.asarray(attributes["GRIB_pv"], dtype="<f4")
                if candidate.shape != (276,) or hashlib.sha256(candidate.tobytes()).hexdigest() != pv_sha256:
                    raise SystemExit(f"{args.year}: {name} differs from verified ECMWF L137 coefficients")
                coefficients = candidate
        if coefficients is None and local_root:
            coefficients = fixture_pv
        if coefficients is None or hashlib.sha256(coefficients.tobytes()).hexdigest() != pv_sha256:
            raise SystemExit(f"{args.year}: {store} lacks verified ECMWF L137 coefficients")

    wanted = {"latitude": latitudes, "longitude": longitudes, "time": None}
    if suffix == "ml":
        wanted["hybrid"] = levels
    indexes[suffix] = {}
    for dimension, target in wanted.items():
        geometry = metadata[f"{dimension}/.zarray"]
        attributes = metadata[f"{dimension}/.zattrs"]
        dtype = np.dtype(geometry["dtype"])
        length = geometry["shape"][0]
        chunk_length = geometry["chunks"][0]
        if attributes["_ARRAY_DIMENSIONS"] != [dimension] or dtype.kind not in "iuf":
            raise SystemExit(f"{args.year}: unexpected {store}/{dimension} coordinate metadata")
        if dimension == "time":
            time_unit = re.fullmatch(r"(seconds|minutes|hours|days) since (.+)", attributes.get("units", ""))
            if time_unit is None or attributes.get("calendar", "standard") not in {
                "standard", "gregorian", "proleptic_gregorian",
            }:
                raise SystemExit(f"{args.year}: unsupported {store}/time units or calendar")
            seconds_per_unit = {"seconds": 1, "minutes": 60, "hours": 3600, "days": 86400}
            unit_seconds = seconds_per_unit[time_unit[1]]
            epoch = datetime.fromisoformat(time_unit[2].removesuffix("Z"))
            target = np.array([(stamp - epoch).total_seconds() / unit_seconds for stamp in stamps])
            coord_chunks = [0]
        else:
            coord_chunks = list(range((length + chunk_length - 1) // chunk_length))
        coordinate_parts = {}
        for chunk in coord_chunks:
            offset = chunk * chunk_length
            if local_root:
                values = np.asarray(groups[suffix][dimension][offset : offset + chunk_length])
            else:
                object_name = f"{store}/{dimension}/{chunk}"
                with http.request(
                    "GET",
                    arco_url + quote(object_name, safe="/"),
                    headers={"Accept-Encoding": "identity"},
                    preload_content=False,
                ) as response:
                    if response.status != 200 or not response.headers.get("x-goog-generation"):
                        raise SystemExit(f"{args.year}: coordinate {object_name} HTTP {response.status}")
                    payload = response.read(chunk_length * dtype.itemsize + 257)
                    if len(payload) > chunk_length * dtype.itemsize + 256:
                        raise SystemExit(f"{args.year}: oversized coordinate {object_name}")
                    preflight_receipts.append(
                        {
                            "kind": "coordinate",
                            "object": object_name,
                            "status": response.status,
                            "generation": response.headers["x-goog-generation"],
                            "bytes": len(payload),
                            "sha256": hashlib.sha256(payload).hexdigest(),
                        }
                    )
                codec = geometry.get("compressor")
                raw_values = get_codec(codec).decode(payload) if codec else payload
                values = np.frombuffer(raw_values, dtype=dtype)[: length - offset]
            if values.size != min(chunk_length, length - offset):
                raise SystemExit(f"{args.year}: wrong {store}/{dimension} chunk size at {chunk}")
            coordinate_parts[chunk] = values
            if dimension == "time" and chunk == 0:
                target_indices = (target - values[0]) * unit_seconds / 3600
                if (
                    np.any(target_indices != np.round(target_indices))
                    or np.any(target_indices < 0)
                    or np.any(target_indices >= length)
                ):
                    raise SystemExit(f"{args.year}: {store}/time does not cover requested hourly slots")
                target_indices = target_indices.astype(np.int64)
                coord_chunks.extend(slot for slot in np.unique(target_indices // chunk_length) if slot != 0)
        if dimension == "time":
            sampled = [
                coordinate_parts[index // chunk_length][index % chunk_length]
                for index in target_indices
            ]
            if not np.array_equal(sampled, target):
                raise SystemExit(f"{args.year}: {store}/time contains a missing or mislabelled UTC hour")
            indexes[suffix][dimension] = target_indices
        else:
            axis = np.concatenate(list(coordinate_parts.values()))
            if dimension == "longitude":
                axis = axis % 360
            selected = [np.flatnonzero(axis == value) for value in target]
            missing = [float(value) for value, positions in zip(target, selected) if len(positions) != 1]
            if missing:
                raise SystemExit(f"{args.year}: {store}/{dimension} missing or repeated values {missing}")
            if dimension == "hybrid" and not local_root and set(axis) != set(range(1, 138)):
                raise SystemExit(f"{args.year}: {store} does not expose all 137 native model levels")
            indexes[suffix][dimension] = np.array([positions[0] for positions in selected])

    dimensions = ["time", "hybrid", "latitude", "longitude"] if suffix == "ml" else [
        "time", "latitude", "longitude",
    ]
    for name, (_, unit) in fields.items():
        geometry = metadata.get(f"{name}/.zarray", {})
        attributes = metadata.get(f"{name}/.zattrs", {})
        if attributes.get("_ARRAY_DIMENSIONS") != dimensions:
            raise SystemExit(f"{args.year}: {store}/{name} is missing or has unexpected axes")
        if attributes.get("units") != unit:
            raise SystemExit(f"{args.year}: {store}/{name} units {attributes.get('units')!r}, expected {unit!r}")
        if (
            geometry["shape"] != [metadata[f"{axis}/.zarray"]["shape"][0] for axis in dimensions]
            or np.dtype(geometry["dtype"]).kind != "f"
        ):
            raise SystemExit(f"{args.year}: {store}/{name} shape or dtype does not match its coordinates")
        if not local_root and (
            geometry["zarr_format"] != 2
            or geometry["order"] != "C"
            or (geometry.get("compressor") or {}).get("id") != "blosc"
            or geometry.get("filters")
        ):
            raise SystemExit(f"{args.year}: {store}/{name} cannot be safely read by subchunk ranges")

source_contract = {
    "root": source_root,
    "converter_sha256": converter_sha256,
    "l137_float32_sha256": pv_sha256,
    "stored_times": iso_times,
    "selection": {
        suffix: {axis: index.tolist() for axis, index in coords.items()}
        for suffix, coords in indexes.items()
    },
    "array_metadata": {
        suffix: {
            name: [
                source_metadata[suffix][f"{name}/.zarray"],
                source_metadata[suffix][f"{name}/.zattrs"].get("units"),
            ]
            for name in (*fields, *indexes[suffix])
        }
        for suffix, (_, fields) in stores.items()
    },
}
source_fingerprint = hashlib.sha256(
    json.dumps(source_contract, sort_keys=True, separators=(",", ":")).encode("utf-8")
).hexdigest()
for path in checkpoint.glob("[0-9]*/record.json"):
    record = json.loads(path.read_text(encoding="utf-8"))
    if record.get("source_fingerprint") != source_fingerprint:
        raise SystemExit(f"{args.year}: source coordinates, arrays or converter changed since {path}")

with tempfile.NamedTemporaryFile(
    dir=checkpoint, prefix="preflight-", suffix=".jsonl", delete=False, mode="w", encoding="utf-8"
) as preflight:
    for receipt in preflight_receipts:
        preflight.write(json.dumps(receipt, separators=(",", ":")) + "\n")
    preflight.write(
        json.dumps(dict(kind="attempt", attempt=attempt_id, bytes=0, elapsed=time.monotonic() - began))
        + "\n"
    )

grid = {
    "Ni": len(longitudes),
    "Nj": len(latitudes),
    "latitudeOfFirstGridPointInDegrees": float(latitudes[0]),
    "latitudeOfLastGridPointInDegrees": float(latitudes[-1]),
    "longitudeOfFirstGridPointInDegrees": float(longitudes[0]),
    "longitudeOfLastGridPointInDegrees": float(longitudes[-1]),
    "iDirectionIncrementInDegrees": 0.25,
    "jDirectionIncrementInDegrees": 0.25,
    "iScansNegatively": 0,
    "jScansPositively": 0,
    "jPointsAreConsecutive": 0,
}
templates = {}
for suffix, (_, fields) in stores.items():
    edition = 2 if suffix == "ml" else 1
    for name, (parameter, _) in fields.items():
        message = eccodes.codes_grib_new_from_samples(f"regular_ll_sfc_grib{edition}")
        eccodes.codes_set(message, "centre", "ecmf")
        eccodes.codes_set(message, "subCentre", 0)
        eccodes.codes_set(message, "generatingProcessIdentifier", 5)
        if edition == 1:
            eccodes.codes_set(message, "table2Version", 128)
        eccodes.codes_set(message, "paramId", parameter)
        if suffix == "ml":
            eccodes.codes_set(message, "typeOfLevel", "hybrid")
            eccodes.codes_set(message, "PVPresent", 1)
            eccodes.codes_set_array(message, "pv", coefficients)
        elif parameter in {165, 166, 167, 168}:
            eccodes.codes_set(message, "typeOfLevel", "heightAboveGround")
            eccodes.codes_set(message, "level", 10 if parameter in {165, 166} else 2)
        if parameter in {142, 143}:
            eccodes.codes_set(message, "stepType", "accum")
            eccodes.codes_set(message, "endStep", 1)
        else:
            eccodes.codes_set(message, "stepType", "instant")
            eccodes.codes_set(message, "endStep", 0)
        for key, value in grid.items():
            eccodes.codes_set(message, key, value)
        eccodes.codes_set(message, "bitmapPresent", 0)
        eccodes.codes_set(message, "bitsPerValue", 24)
        templates[name] = message

files = {}
receipt_paths = []
repeat = None
attempt_elapsed = {}
with ThreadPoolExecutor(max_workers=workers) as executor:
    for hour_index, (stamp, label) in enumerate(zip(stamps, labels)):
        saved = checkpoint / label
        if not saved.is_dir():
            staged = Path(tempfile.mkdtemp(prefix=f".stage-{label}-", dir=checkpoint))
            arrays = {}
            tiles = []
            for suffix, (store, fields) in stores.items():
                selection = indexes[suffix]
                for name in fields:
                    metadata = source_metadata[suffix]
                    geometry = metadata[f"{name}/.zarray"]
                    dims = metadata[f"{name}/.zattrs"]["_ARRAY_DIMENSIONS"]
                    indices = [
                        selection[axis][hour_index : hour_index + 1] if axis == "time" else selection[axis]
                        for axis in dims
                    ]
                    if local_root:
                        arrays[name] = groups[suffix][name].oindex[tuple(indices)]
                        continue
                    dtype = np.dtype(geometry["dtype"])
                    chunks = tuple(geometry["chunks"])
                    arrays[name] = np.empty(tuple(map(len, indices)), dtype=dtype)
                    chunk_indices = [index // size for index, size in zip(indices, chunks)]
                    for key in product(*(np.unique(index) for index in chunk_indices)):
                        output_positions = [
                            np.flatnonzero(chunk == i) for chunk, i in zip(chunk_indices, key)
                        ]
                        local_positions = [
                            index[position] % size
                            for index, position, size in zip(indices, output_positions, chunks)
                        ]
                        linear = np.ravel_multi_index(np.ix_(*local_positions), chunks)
                        separator = geometry.get("dimension_separator", ".")
                        object_name = f"{store}/{name}/{separator.join(map(str, key))}"
                        tiles.append(
                            {
                                "name": name,
                                "object": object_name,
                                "url": arco_url + quote(object_name, safe="/"),
                                "dtype": dtype,
                                "size": int(np.prod(chunks)) * dtype.itemsize,
                                "linear": linear,
                                "positions": output_positions,
                                "values": np.empty(linear.shape, dtype=dtype),
                            }
                        )

            hour_repeat = None
            repeat_receipts = []
            repeat_request = None
            with (staged / "ranges.jsonl").open("w", encoding="utf-8", buffering=1) as ledger:
                for phase in ("header", "index", "blocks"):
                    requests = []
                    for tile in tiles:
                        if phase == "header":
                            requests.append((tile, 0, 15, ()))
                            continue
                        version, codec, flags, item_size, total, block_size, compressed = tile["header"]
                        nblocks = (total + block_size - 1) // block_size
                        if phase == "index":
                            if not flags & 2:
                                requests.append((tile, 16, 15 + 4 * nblocks, ()))
                            continue

                        # Blosc stores a directory of logical block offsets. Physical
                        # order may differ if the compressor used multiple threads.
                        if flags & 2:
                            offsets = np.arange(nblocks) * block_size + 16
                            index_bytes = 0
                        else:
                            offsets = tile.pop("offsets")
                            index_bytes = 4 * nblocks
                        physical = np.sort(offsets)
                        if (
                            len(physical) != nblocks
                            or physical[0] != 16 + index_bytes
                            or np.any(np.diff(physical) <= 0)
                            or physical[-1] >= compressed
                        ):
                            raise SystemExit(f"{label}: invalid Blosc directory in {tile['object']}")
                        next_offset = dict(zip(physical, np.r_[physical[1:], compressed]))
                        items_per_block = block_size // item_size
                        required = np.unique(tile["linear"] // items_per_block)
                        selected_blocks = sorted(
                            (int(offsets[index]), int(next_offset[offsets[index]] - 1), int(index))
                            for index in required
                        )
                        fetched_size = 16 + index_bytes + sum(
                            last - first + 1 for first, last, _ in selected_blocks
                        )
                        if fetched_size >= compressed:
                            raise SystemExit(f"{label}: regional read would fetch all of {tile['object']}")
                        # Merge physically adjacent blocks into one exact range.
                        tile_requests = []
                        for first, last, index in selected_blocks:
                            if tile_requests and tile_requests[-1][2] + 1 == first:
                                _, begin, _, blocks = tile_requests[-1]
                                tile_requests[-1] = (tile, begin, last, (*blocks, (first, last, index)))
                            else:
                                tile_requests.append((tile, first, last, ((first, last, index),)))
                        if args.mode == "pilot" and repeat is None and repeat_request is None:
                            repeat_request = tile_requests[0]
                            tile_requests.append(repeat_request)
                        requests.extend(tile_requests)

                    for start_index in range(0, len(requests), workers):
                        batch = requests[start_index : start_index + workers]
                        futures = []
                        http_requests = []
                        for tile, first, last, _ in batch:
                            generation = tile.get("generation")
                            url = tile["url"] if generation is None else f"{tile['url']}?generation={generation}"
                            parameters = dict(
                                method="GET",
                                url=url,
                                headers={"Range": f"bytes={first}-{last}", "Accept-Encoding": "identity"},
                                preload_content=False,
                            )
                            http_requests.append(parameters)
                            futures.append(executor.submit(http.request, **parameters))
                        for request, future, parameters in zip(batch, futures, http_requests):
                            tile, first, last, blocks = request
                            object_name = tile["object"]
                            response = future.result()
                            for attempt in range(3):
                                payload = None
                                with response:
                                    content_range = response.headers.get("Content-Range", "")
                                    response_generation = response.headers.get("x-goog-generation")
                                    retry_after = response.headers.get("Retry-After", "")
                                    retry_status = response.status in {408, 429, 500, 502, 503, 504}
                                    if not retry_status:
                                        match = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", content_range)
                                        if (
                                            response.status != 206
                                            or match is None
                                            or (int(match[1]), int(match[2])) != (first, last)
                                            or last >= int(match[3])
                                            or response.headers.get("Content-Encoding", "identity") != "identity"
                                            or not response_generation
                                        ):
                                            raise SystemExit(
                                                f"{label}: invalid range response for {object_name} "
                                                f"bytes={first}-{last}: HTTP {response.status}, "
                                                f"Content-Range={content_range!r}"
                                            )
                                        object_size = int(match[3])
                                        if (
                                            tile.get("generation", response_generation) != response_generation
                                            or tile.get("object_size", object_size) != object_size
                                        ):
                                            raise SystemExit(f"{label}: {object_name} changed during regional read")
                                    limit = 65536 if retry_status else last - first + 2
                                    try:
                                        body = response.read(limit, decode_content=False)
                                    except (ReadTimeoutError, ProtocolError):
                                        body = b""
                                    if not retry_status and len(body) == last - first + 1:
                                        payload = body
                                        receipt = {
                                            "kind": "data",
                                            "object": object_name,
                                            "generation": response_generation,
                                            "status": response.status,
                                            "range": [first, last],
                                            "content_range": content_range,
                                            "object_bytes": object_size,
                                            "bytes": len(payload),
                                            "sha256": hashlib.sha256(payload).hexdigest(),
                                        }
                                    else:
                                        receipt = {
                                            "kind": "failed_range",
                                            "object": object_name,
                                            "generation": response_generation,
                                            "status": response.status,
                                            "range": [first, last],
                                            "content_range": content_range,
                                            "bytes": max(len(body), response.tell()),
                                        }
                                    receipt.update(attempt=attempt_id, elapsed=time.monotonic() - began)
                                    ledger.write(json.dumps(receipt, separators=(",", ":")) + "\n")
                                response.release_conn()
                                if payload is not None:
                                    break
                                if attempt == 2:
                                    raise SystemExit(
                                        f"{label}: {object_name} bytes={first}-{last} failed after three HTTP responses"
                                    )
                                delay = 0
                                if retry_after.isdecimal():
                                    delay = int(retry_after)
                                elif retry_after:
                                    try:
                                        delay = parsedate_to_datetime(retry_after).timestamp() - time.time()
                                    except (TypeError, ValueError, OverflowError):
                                        raise SystemExit(f"{label}: invalid Retry-After for {object_name}")
                                if delay > 60:
                                    raise SystemExit(
                                        f"{label}: {object_name} requested Retry-After={retry_after}; "
                                        "resume after that interval"
                                    )
                                time.sleep(max(2 ** attempt, delay))
                                response = http.request(**parameters)
                            if phase == "header":
                                header = struct.unpack("<4B3I", payload)
                                version, _, flags, item_size, total, block_size, compressed = header
                                if (
                                    version != 2
                                    or item_size != tile["dtype"].itemsize
                                    or total != tile["size"]
                                    or not 0 < block_size <= total
                                    or block_size % item_size
                                    or compressed != object_size
                                    or (flags & 2 and compressed != 16 + total)
                                ):
                                    raise SystemExit(f"{label}: unsupported Blosc header in {object_name}")
                                tile.update(header=header, generation=response_generation, object_size=object_size)
                            elif phase == "index":
                                tile["offsets"] = np.frombuffer(payload, dtype="<u4").astype(np.int64)
                            else:
                                version, codec, flags, item_size, total, block_size, _ = tile["header"]
                                items_per_block = block_size // item_size
                                for block_first, block_last, index in blocks:
                                    block = payload[block_first - first : block_last - first + 1]
                                    block_len = min(block_size, total - index * block_size)
                                    if flags & 2:
                                        raw = block
                                    else:
                                        # A final short Blosc1 block is unsplit. Set the
                                        # no-split bit when presenting it as a single block.
                                        block_flags = flags | 16 if block_len < block_size else flags
                                        small_buffer = struct.pack(
                                            "<4B4I",
                                            version, codec, block_flags, item_size,
                                            block_len, block_len, 20 + len(block), 20,
                                        ) + block
                                        raw = Blosc().decode(small_buffer)
                                    if len(raw) != block_len:
                                        raise SystemExit(f"{label}: bad Blosc block {index} in {object_name}")
                                    values = np.frombuffer(raw, dtype=tile["dtype"])
                                    take = tile["linear"] // items_per_block == index
                                    tile["values"][take] = values[tile["linear"][take] % items_per_block]
                                if request is repeat_request:
                                    repeat_receipts.append(receipt)

            if repeat_request is not None:
                digests = [item["sha256"] for item in repeat_receipts]
                if len(digests) != 2 or digests[0] != digests[1]:
                    raise SystemExit(f"{label}: repeated GCS byte range changed")
                original = repeat_receipts[0]
                hour_repeat = {
                    "object": original["object"],
                    "generation": original["generation"],
                    "range": original["range"],
                    "sha256": digests,
                }
            for tile in tiles:
                arrays[tile["name"]][np.ix_(*tile["positions"])] = tile["values"]

            hour_files = {}
            for suffix, (_, fields) in stores.items():
                filename = f"{label}.{suffix}"
                path = staged / filename
                with path.open("wb") as stream:
                    for name, (parameter, _) in fields.items():
                        values = arrays[name][0]
                        if not np.isfinite(values).all():
                            raise SystemExit(f"{label}: {name} has missing or non-finite values in the region")
                        message = templates[name]
                        reference = stamp - one_hour if parameter in {142, 143} else stamp
                        eccodes.codes_set(message, "dataDate", int(reference.strftime("%Y%m%d")))
                        eccodes.codes_set(message, "dataTime", reference.hour * 100)
                        if suffix == "ml":
                            for level, layer in zip(levels, values):
                                eccodes.codes_set(message, "level", int(level))
                                eccodes.codes_set_values(message, layer.ravel())
                                eccodes.codes_write(message, stream)
                        else:
                            eccodes.codes_set_values(message, values.ravel())
                            eccodes.codes_write(message, stream)
                with path.open("rb") as stream:
                    digest = hashlib.file_digest(stream, "sha256").hexdigest()
                hour_files[filename] = {"bytes": path.stat().st_size, "sha256": digest}
            with (staged / "ranges.jsonl").open("rb") as stream:
                receipt_sha256 = hashlib.file_digest(stream, "sha256").hexdigest()
            (staged / "record.json").write_text(
                json.dumps(
                    dict(
                        source_fingerprint=source_fingerprint,
                        metadata_sha256=metadata_sha256,
                        range_log_sha256=receipt_sha256,
                        attempt=attempt_id,
                        elapsed=time.monotonic() - began,
                        hour=label,
                        files=hour_files,
                        repeat=hour_repeat,
                    )
                ) + "\n",
                encoding="utf-8",
            )
            staged.rename(saved)
            print(f"{args.year}: prepared {label}", flush=True)

        record = json.loads((saved / "record.json").read_text(encoding="utf-8"))
        if (
            record["source_fingerprint"] != source_fingerprint
            or record["hour"] != label
            or set(record["files"]) != {f"{label}.{suffix}" for suffix in stores}
        ):
            raise SystemExit(f"{label}: incompatible checkpoint {saved}")
        receipt_path = saved / "ranges.jsonl"
        with receipt_path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != record["range_log_sha256"]:
                raise SystemExit(f"{label}: checkpoint range ledger checksum mismatch")
        for filename, item in record["files"].items():
            prepared = saved / filename
            published = output / filename
            if not prepared.is_file() or prepared.stat().st_size != item["bytes"]:
                raise SystemExit(f"{label}: checkpoint missing or damaged {filename}")
            with prepared.open("rb") as stream:
                if hashlib.file_digest(stream, "sha256").hexdigest() != item["sha256"]:
                    raise SystemExit(f"{label}: checkpoint checksum mismatch in {filename}")
            if published.exists():
                if not prepared.samefile(published):
                    raise SystemExit(f"{label}: unexpected existing file {published}")
            else:
                os.link(prepared, published)
            files[filename] = item
        if record["repeat"] is not None:
            repeat = record["repeat"]
        attempt_elapsed[record["attempt"]] = max(
            attempt_elapsed.get(record["attempt"], 0), record["elapsed"]
        )
        receipt_paths.append(receipt_path)

for message in templates.values():
    eccodes.codes_release(message)

if not local_root and args.mode == "pilot" and repeat is None:
    raise SystemExit(f"{args.year}: missing pilot byte-range repetition")
if {path.name for path in output.iterdir() if path.suffix in {".ml", ".sfc"}} != expected:
    raise SystemExit(f"{args.year}: published ERA5 filenames differ from the requested hours")

network_bytes = 0
network_bytes_is_lower_bound = False
range_log = "ranges.jsonl"
with tempfile.NamedTemporaryFile(
    dir=output, prefix=".ranges-", delete=False, mode="w", encoding="utf-8"
) as log:
    for path in [
        *sorted(checkpoint.glob("preflight-*.jsonl")),
        *sorted(checkpoint.glob(".stage-*/ranges.jsonl")),
        *receipt_paths,
    ]:
        with path.open(encoding="utf-8") as records:
            for line in records:
                receipt = json.loads(line)
                network_bytes += receipt["bytes"]
                if "attempt" in receipt:
                    identity = receipt["attempt"]
                    attempt_elapsed[identity] = max(
                        attempt_elapsed.get(identity, 0), receipt["elapsed"]
                    )
                if path.parent.name.startswith(".stage-"):
                    receipt["kind"] = "abandoned_" + receipt["kind"]
                if receipt["kind"].startswith("abandoned_") or receipt["kind"] == "failed_range":
                    network_bytes_is_lower_bound = True
                log.write(json.dumps(receipt, separators=(",", ":")) + "\n")
Path(log.name).replace(output / range_log)
with (output / range_log).open("rb") as log:
    range_log_sha256 = hashlib.file_digest(log, "sha256").hexdigest()

allocated_bytes = 0
inodes = set()
for directory, _, names in os.walk(output):
    for path in [Path(directory), *(Path(directory) / name for name in names)]:
        info = path.stat()
        inode = (info.st_dev, info.st_ino)
        if inode not in inodes:
            inodes.add(inode)
            allocated_bytes += info.st_blocks * 512
attempt_elapsed[attempt_id] = time.monotonic() - began
wall_seconds = sum(attempt_elapsed.values())
two_season_times = sum(
    (datetime(year, 7, 4) - datetime(year, 2, 27)) // one_hour + 2 for year in (2020, 2021)
)
projection = two_season_times / len(stamps)
manifest = {
    "year": args.year,
    "mode": args.mode,
    "interval_start": iso_times[1],
    "interval_end": iso_times[-1],
    "interval_hours": interval_hours,
    "interpolation_endpoints": [iso_times[0], iso_times[-1]],
    "stored_times": iso_times,
    "levels": levels.tolist(),
    "grid": grid,
    "model_fields": list(model_fields),
    "surface_fields": list(surface_fields),
    "l137_float32_sha256": pv_sha256,
    "converter_sha256": converter_sha256,
    "source_fingerprint": source_fingerprint,
    "metadata_sha256": metadata_sha256,
    "backend": backend,
    "source_root": source_root,
    "range_log": range_log,
    "range_log_sha256": range_log_sha256,
    "repeat": repeat,
    "files": files,
    "resources": {
        "network_response_bytes": network_bytes,
        "network_response_bytes_is_lower_bound": network_bytes_is_lower_bound,
        "peak_disk_bytes": allocated_bytes,
        "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
        "wall_seconds": wall_seconds,
        "attempt_wall_seconds": attempt_elapsed,
        "wall_seconds_is_lower_bound": len(attempt_elapsed) > 1,
        "projected_two_season_network_bytes": round(network_bytes * projection),
        "projected_two_season_disk_bytes": round(allocated_bytes * projection),
        "projected_two_season_wall_seconds": wall_seconds * projection,
    },
}
with tempfile.NamedTemporaryFile(
    dir=output, prefix=".manifest-", delete=False, mode="w", encoding="utf-8"
) as summary:
    json.dump(manifest, summary, indent=2, sort_keys=True)
    summary.write("\n")
Path(summary.name).replace(manifest_path)
print(f"{args.year}: prepared {len(files)} files in {output}")
