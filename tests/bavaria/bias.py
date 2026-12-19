"""Check the shared EXP2 bias ratio against paired station integrals."""
# The CLI and independent acceptance fixture share fixed input schemas.
# pylint: disable=duplicate-code

import argparse
import csv
import hashlib
import json
import logging
import os
from pathlib import Path
import subprocess  # ruff: ignore[suspicious-subprocess-import]
import sys
import tempfile

import geopandas
from netCDF4 import Dataset
import numpy as np
from pyproj import Transformer
from shapely.geometry import box

MIN_DAYS = 30
TOLERANCE = 1e-6
SMOOTHING = 10
YEARS = (2020, 2021)
HOLDOUTS = {"DEBAMB", "DEMIND"}
CANDIDATES = (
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
)
station_ids = sorted(set(CANDIDATES) | HOLDOUTS)
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("acceptance", choices=("A15",))
parser.parse_args()
source = Path(os.environ["S"]).resolve()
run = Path(os.environ["R"]).resolve()
static = Path(os.environ["D"]).resolve() / "inputs/static"
assert Path.cwd().resolve() == source, f"Run A15 from {source}"
implementation = Path("postprocessing/06_calculate_bias_map.py")
assert implementation.is_file(), f"Missing CLI: {implementation}"

logging.basicConfig(level=logging.INFO, format="%(message)s")
logger = logging.getLogger(__name__)
checks = run / "checks/A15"
checks.mkdir(exist_ok=True, parents=True)
fixture = Path(tempfile.mkdtemp(prefix="a15_ratio-", dir=checks))
logger.info("A15 evidence: %s", fixture)

lon = 8.525 + 0.05 * np.arange(120)
lat = 47.025 + 0.05 * np.arange(80)
grid_lon, grid_lat = np.meshgrid(lon, lat)
transformer = Transformer.from_crs(4326, 3035, always_xy=True)
grid_xy = (
    np.column_stack(transformer.transform(grid_lon.ravel(), grid_lat.ravel()))
    / 1000
)

fixture_static = fixture / "static"
fixture_static.mkdir()
west, south = transformer.transform(9.0, 47.5)
east, north = transformer.transform(14.0, 50.5)
geopandas.GeoDataFrame(
    {"state_code": ["09"], "name": ["Bayern"]},
    geometry=[box(west, south, east, north)],
    crs=3035,
).to_file(fixture_static / "bayern.gpkg", layer="bayern", driver="GPKG")

locations = {
    station: (48.0 + 0.5 * (index % 3), 10.0 + 0.6 * (index // 3))
    for index, station in enumerate(station_ids)
}
# n_days, spin_obs, spin_mdl for each included or excluded station year.
fixture_records = {
    "DEALTO": ((30, 100, 80), (113, 200, 240)),
    "DEBIED": ((31, 100, 135), (29, 200, 600)),
    "DEFEUC": ((29, 500, 800), (30, 100, 160)),
    "DEGARM": ((31, 200, 280), (30, 100, 140)),
}
expected_fixture = {
    "DEALTO": ("2020,2021", 143, 300, 320),
    "DEBIED": ("2020", 31, 100, 135),
    "DEFEUC": ("2021", 30, 100, 160),
    "DEGARM": ("2020,2021", 61, 300, 420),
}
cases: dict[str, str | None] = {
    "baseline": None,
    "holdout_changed": None,
    "constant": None,
    "single_zero_model": None,
    "zero_denominator": "zero observation",
    "empty_network": "no eligible",
    "wrong_experiment": "experiment",
    "duplicate_station": "duplicate",
    "missing_station": "missing",
    "nonfinite_spin": "spin",
}

for scenario, expected_error in cases.items():
    root = fixture / scenario
    for year_index, year in enumerate(YEARS):
        obs_dir = root / str(year) / "obs"
        case_dir = root / str(year) / "EXP2"
        obs_dir.mkdir(parents=True)
        case_dir.mkdir(parents=True)
        with (obs_dir / "station_metadata.csv").open(
            "w", encoding="utf-8", newline=""
        ) as handle:
            writer = csv.writer(handle)
            writer.writerow(
                (
                    "id",
                    "location",
                    "lat",
                    "lon",
                    "loc_column_5",
                    "population_coverage",
                    "silam_ix",
                    "silam_iy",
                    "concentration_unit",
                )
            )
            for station, (station_lat, station_lon) in locations.items():
                ix = int(
                    np.floor(
                        (np.float32(station_lon) - np.float32(8.525))
                        / np.float32(0.05)
                        + 1
                    )
                )
                iy = int(
                    np.floor(
                        (np.float32(station_lat) - np.float32(47.025))
                        / np.float32(0.05)
                        + 1
                    )
                )
                writer.writerow(
                    (
                        station,
                        station,
                        station_lat,
                        station_lon,
                        "fixture",
                        1,
                        ix,
                        iy,
                        "number/m3",
                    )
                )
        # Deliberately low r and no eligible assimilation station.
        # Bias calibration must independently apply the 30-day rule.
        with (obs_dir / "selection.csv").open(
            "w", encoding="utf-8", newline=""
        ) as handle:
            writer = csv.writer(handle)
            writer.writerow(
                (
                    "id",
                    "year",
                    "n_days",
                    "n_positive",
                    "n_pairs",
                    "r",
                    "eligible",
                    "reason",
                )
            )
            for station in CANDIDATES:
                writer.writerow((station, year, 30, 5, 10, 0.1, False, "r"))
        with (case_dir / "station_spin.csv").open(
            "w", encoding="utf-8", newline=""
        ) as handle:
            writer = csv.writer(handle)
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
            for station in station_ids:
                year_records = fixture_records.get(
                    station, ((29, 10, 10),) * 2
                )
                n_days, observed, modeled = year_records[year_index]
                group = "candidate"
                if station in HOLDOUTS:
                    group = "holdout"
                    n_days, observed, modeled = 113, 80, 120
                    if scenario == "holdout_changed":
                        observed *= 100
                if scenario == "constant":
                    modeled = 2 * observed
                if scenario == "empty_network":
                    n_days = 29
                if scenario == "single_zero_model":
                    if station == "DEALTO":
                        modeled = 0
                    elif station in CANDIDATES:
                        n_days = 29
                if scenario == "zero_denominator" and station == "DEALTO":
                    observed = 0
                spin_value: float | str = float(modeled)
                if scenario == "nonfinite_spin" and station == "DEALTO":
                    spin_value = "nan"
                experiment = (
                    "EXP1" if scenario == "wrong_experiment" else "EXP2"
                )
                if scenario == "missing_station" and station == "DEUFS":
                    continue
                spin_obs_value: float | str = float(observed)
                if station == "DEHOF":
                    n_days, spin_obs_value, spin_value = 0, "", ""
                fixture_row = (
                    year,
                    experiment,
                    station,
                    group,
                    n_days,
                    spin_obs_value,
                    spin_value,
                )
                writer.writerow(fixture_row)
                if scenario == "duplicate_station" and station == "DEALTO":
                    writer.writerow(fixture_row)
    command = [
        sys.executable,
        "-B",
        str(implementation),
        "--runs",
        str(root),
        "--static",
        str(fixture_static),
    ]
    result = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true]
        command,
        check=False,
        capture_output=True,
        text=True,
    )
    (root / "command.log").write_text(
        f"command={command}\nreturncode={result.returncode}\n"
        f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}",
        encoding="utf-8",
    )
    product = root / "calibration"
    if expected_error is not None:
        assert result.returncode != 0, scenario
        assert expected_error in result.stderr.lower(), result.stderr
        assert not product.exists(), (
            f"{scenario}: published partial calibration"
        )
        continue
    assert result.returncode == 0, (scenario, result.stdout, result.stderr)

# Test the same numerical contract on synthetic and real products.
for root, static_root in (
    (fixture / "baseline", fixture_static),
    (fixture / "holdout_changed", fixture_static),
    (fixture / "constant", fixture_static),
    (fixture / "single_zero_model", fixture_static),
    (run, static),
):
    product = root / "calibration"
    required = [product / "station_ratios.csv", product / "bias_ratio.nc"]
    station_paths = [
        root / str(year) / "obs/station_metadata.csv" for year in YEARS
    ]
    spin_paths = [root / str(year) / "EXP2/station_spin.csv" for year in YEARS]
    required.extend([*station_paths, *spin_paths, static_root / "bayern.gpkg"])
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        sys.exit(f"BLOCKED A15: missing {missing}")

    annual_spins: dict[int, dict[str, dict[str, str]]] = {}
    annual_locations: dict[int, dict[str, tuple[float, float]]] = {}
    for year, spin_path, station_path in zip(
        YEARS, spin_paths, station_paths, strict=True
    ):
        with spin_path.open(encoding="utf-8", newline="") as handle:
            records = list(csv.DictReader(handle))
        assert len(records) == len(station_ids), spin_path
        annual_spins[year] = {row["id"]: row for row in records}
        assert set(annual_spins[year]) == set(station_ids), spin_path
        with station_path.open(encoding="utf-8", newline="") as handle:
            annual_locations[year] = {
                row["id"]: (float(row["lat"]), float(row["lon"]))
                for row in csv.DictReader(handle)
            }

    expected: dict[str, tuple[str, int, float, float]] = {}
    for station in CANDIDATES:
        rows = [
            annual_spins[year][station]
            for year in YEARS
            if int(annual_spins[year][station]["n_days"]) >= MIN_DAYS
        ]
        if rows:
            expected[station] = (
                ",".join(row["year"] for row in rows),
                sum(int(row["n_days"]) for row in rows),
                sum(float(row["spin_obs"]) for row in rows),
                sum(float(row["spin_mdl"]) for row in rows),
            )
    if root == fixture / "baseline":
        assert expected == expected_fixture, expected

    with required[0].open(encoding="utf-8", newline="") as handle:
        ratios = list(csv.DictReader(handle))
    assert len(ratios) == len(expected) > 0, product
    assert {row["id"] for row in ratios} == set(expected), product
    coordinates = []
    values = []
    for row in ratios:
        station = row["id"]
        years, n_days, spin_obs, spin_mdl = expected[station]
        assert row["years"] == years, row
        assert int(row["n_days"]) == n_days, row
        np.testing.assert_allclose(
            np.array(
                [
                    float(row["spin_obs"]),
                    float(row["spin_mdl"]),
                    float(row["ratio"]),
                ]
            ),
            np.array([spin_obs, spin_mdl, spin_mdl / spin_obs]),
            rtol=0,
            atol=TOLERANCE,
        )
        station_lat, station_lon = annual_locations[int(years[:4])][station]
        x, y = transformer.transform(station_lon, station_lat)
        coordinates.append([x / 1000, y / 1000])
        values.append(spin_mdl / spin_obs)
    locations_xy = np.array(coordinates)
    count = len(values)
    # Independent linear RBF solve: K_ij = -||x_i-x_j||, plus smoothing
    # on the diagonal and a constant polynomial with zero-sum weights.
    distances = np.linalg.norm(
        locations_xy[:, None, :] - locations_xy[None, :, :],
        axis=2,
    )
    system = np.ones((count + 1, count + 1))
    system[:count, :count] = -distances + SMOOTHING * np.eye(count)
    system[-1, -1] = 0
    weights = np.linalg.solve(system, [*values, 0])
    reference = (
        -np.linalg.norm(grid_xy[:, None, :] - locations_xy[None, :, :], axis=2)
        @ weights[:-1]
        + weights[-1]
    ).reshape(grid_lon.shape)

    with Dataset(required[1]) as nc:
        field = nc["bias_ratio"]
        assert field.dimensions == ("lat", "lon"), product
        assert field.units == "1", product
        np.testing.assert_allclose(nc["lat"][:], lat, rtol=0, atol=TOLERANCE)
        np.testing.assert_allclose(nc["lon"][:], lon, rtol=0, atol=TOLERANCE)
        assert nc.kernel == "linear", product
        assert nc.smoothing == SMOOTHING, product
        assert nc.degree == 0, product
        assert nc.distance_crs == "EPSG:3035", product
        assert nc.distance_units == "km", product
        assert nc.source_experiment == "EXP2", product
        assert nc.source_years == "2020,2021", product
        assert nc.species == "POLLEN_BIRCH", product
        hashes = json.loads(nc.source_sha256_json)
        for path in [*spin_paths, *station_paths]:
            assert (
                hashes[str(path.relative_to(root))]
                == hashlib.sha256(path.read_bytes()).hexdigest()
            ), path
        assert (
            hashes["static/bayern.gpkg"]
            == hashlib.sha256(
                (static_root / "bayern.gpkg").read_bytes()
            ).hexdigest()
        ), product
        assert not np.ma.getmaskarray(field[:]).any(), product
        actual = np.asarray(field[:])
        np.testing.assert_allclose(actual, reference, rtol=0, atol=TOLERANCE)
    if root == fixture / "baseline":
        baseline = actual
        assert (
            abs(
                values[[row["id"] for row in ratios].index("DEALTO")]
                - 320 / 300
            )
            < TOLERANCE
        ), values
    elif root == fixture / "holdout_changed":
        np.testing.assert_array_equal(actual, baseline)
    elif root == fixture / "constant":
        np.testing.assert_allclose(actual, 2, rtol=0, atol=TOLERANCE)
    elif root == fixture / "single_zero_model":
        assert len(values) == 1, values
        np.testing.assert_allclose(actual, 0, rtol=0, atol=TOLERANCE)

    logger.info(
        "%s: %d station ratios, max grid absolute error %.8g",
        root,
        len(values),
        np.max(np.abs(actual - reference)),
    )

logger.info("PASS A15: synthetic scenarios and real two-year EXP2 products")
