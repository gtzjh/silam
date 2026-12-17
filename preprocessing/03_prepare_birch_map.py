"""Map annual Betula area."""  # pylint: disable=invalid-name
# pylint: enable=invalid-name

import argparse
import csv
import hashlib
import json
import logging
import math
from pathlib import Path
import sys
import tempfile

import geopandas
from netCDF4 import Dataset
import numpy as np
from pyproj import Transformer
import rasterio
from rasterio.enums import Resampling
from rasterio.features import shapes
from rasterio.io import DatasetReader
from rasterio.vrt import WarpedVRT
from rasterio.warp import transform_bounds
from rasterio.windows import bounds as window_bounds
from rasterio.windows import from_bounds
import shapely
from shapely.geometry import box
from shapely.geometry import shape

AREA_CRS = 3035
CLASS_BAND = 6
BIRCH_CLASS = 2
PREDICTION_NODATA = -32768
LULC_NODATA = -128
AREA_TOLERANCE_M2 = 0.01
AFFINE_TOLERANCE = 1e-8

logging.basicConfig(
    format="%(message)s", level=logging.INFO, stream=sys.stdout
)
logger = logging.getLogger(__name__)

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--year", type=int, choices=(2020, 2021), required=True)
parser.add_argument("--images", type=Path, required=True)
parser.add_argument("--root", type=Path, required=True)
args = parser.parse_args()

year = args.year
images = args.images.resolve()
mapping = images.parent.parent
state_path = args.root / "inputs" / "static" / "bayern.gpkg"
index_path = mapping / "analysis" / f"tile_label_counts_{year}.shp"
output = args.root / "inputs" / "birch" / str(year)
if output.exists():
    parser.exit(1, f"{year}: output already exists: {output}\n")
for path in (images / str(year), state_path, index_path):
    if not path.exists():
        parser.exit(1, f"{year}: required input is missing: {path}\n")

state_frame = geopandas.read_file(state_path)
has_state_crs = (
    state_frame.crs is not None and state_frame.crs.to_epsg() == AREA_CRS
)
has_state_geometry = (
    not state_frame.empty
    and not state_frame.geometry.is_empty.any()
    and state_frame.geometry.is_valid.all()
    and state_frame.geom_type.isin(("Polygon", "MultiPolygon")).all()
)
if not (has_state_crs and has_state_geometry):
    parser.exit(
        1,
        f"{year}: expected valid Bavarian polygons in EPSG:{AREA_CRS}: "
        f"{state_path}\n",
    )

lon_edges = 8.5 + 0.05 * np.arange(121)
lat_edges = 47.0 + 0.05 * np.arange(81)
west, south = np.meshgrid(lon_edges[:-1], lat_edges[:-1])
east, north = np.meshgrid(lon_edges[1:], lat_edges[1:])
to_area = Transformer.from_crs(4326, AREA_CRS, always_xy=True)
grid = shapely.transform(
    shapely.segmentize(shapely.box(west, south, east, north), 0.0025),
    to_area.transform,
    interleaved=False,
).ravel()
cell_areas = shapely.area(grid)
domain = shapely.union_all(grid)
state = shapely.union_all(state_frame.geometry.to_numpy()).intersection(domain)
if state.is_empty or state.area <= 0:
    parser.exit(
        1, f"{year}: Bavarian boundary has no area in the model domain\n"
    )
state_areas = shapely.area(shapely.intersection(grid, state))
cell_tree = shapely.STRtree(grid)

# Split pixel polygons at the meridian in equal-area coordinates.
west_zone = shapely.transform(
    shapely.segmentize(box(8.0, 46.5, 12.0, 51.5), 0.0025),
    to_area.transform,
    interleaved=False,
)
zone_areas = {
    "32N": state.intersection(west_zone),
    "33N": state.difference(west_zone),
}

annual = geopandas.read_file(index_path)
if annual.crs is None or not {"TILE", "YEAR", "UTM"} <= set(annual.columns):
    parser.exit(1, f"{year}: malformed tile index: {index_path}\n")
if (
    annual.empty
    or annual.geometry.is_empty.any()
    or not annual.geometry.is_valid.all()
):
    parser.exit(1, f"{year}: missing or invalid footprints in {index_path}\n")

# Use the index to select candidates and GeoTIFFs for exact footprints.
state_bbox = transform_bounds(
    "EPSG:3035", "EPSG:4326", *state.bounds, densify_pts=101
)
index_geographic = annual.to_crs(4326)
candidate = box(
    state_bbox[0] - 0.01,
    state_bbox[1] - 0.01,
    state_bbox[2] + 0.01,
    state_bbox[3] + 0.01,
)
nearby = index_geographic[index_geographic.intersects(candidate)].sort_values(
    ["UTM", "TILE"]
)
tiles = []
indexed_paths = set()

for entry in nearby.itertuples(index=False):
    if str(entry.YEAR) != str(year):
        parser.exit(
            1,
            f"{year}: tile index YEAR {entry.YEAR} does not match requested "
            f"year: {entry.TILE}\n",
        )
    if (
        entry.UTM not in zone_areas
        or not isinstance(entry.TILE, str)
        or Path(entry.TILE).name != entry.TILE
    ):
        parser.exit(
            1,
            f"{year}: invalid index tile or zone: {entry.TILE}, {entry.UTM}\n",
        )
    relative = Path(str(year), entry.UTM, entry.TILE)
    if relative in indexed_paths:
        continue
    indexed_paths.add(relative)
    path = images / relative
    if not path.is_file() or getattr(entry, "ERR", 0) != 0:
        parser.exit(
            1, f"{year}: missing or failed prediction tile: {relative}\n"
        )

    with rasterio.open(path) as raster:
        epsg = 32600 + int(entry.UTM[:2])
        affine = raster.transform
        tags = raster.tags()
        valid_grid = (
            raster.crs is not None
            and raster.crs.to_epsg() == epsg
            and (affine.a, affine.b, affine.d, affine.e) == (10, 0, 0, -10)
            and np.isfinite(affine).all()
        )
        valid_bands = (
            raster.count == CLASS_BAND
            and raster.dtypes == ("int16",) * CLASS_BAND
            and raster.nodatavals[CLASS_BAND - 1] == PREDICTION_NODATA
            and raster.descriptions[CLASS_BAND - 1] == "predicted_class"
        )
        valid_identity = (
            tags.get("model_group") == "tree"
            and tags.get("source_tile_path") == relative.as_posix()
        )
        if not (valid_grid and valid_bands and valid_identity):
            parser.exit(
                1,
                f"{year}: inconsistent CRS, 10 m grid, year or band 6 "
                f"metadata: {relative}\n",
            )
        bounds = raster.bounds
        transform = Transformer.from_crs(epsg, AREA_CRS, always_xy=True)
        projected = shapely.transform(
            shapely.segmentize(box(*bounds), 100),
            transform.transform,
            interleaved=False,
        )
        footprint = projected.intersection(state)
        if footprint.area <= 0:
            continue
        geographic_bounds = transform_bounds(
            raster.crs, "EPSG:4326", *bounds, densify_pts=101
        )

    tiles.append(
        {
            "relative": relative,
            "path": path,
            "zone": entry.UTM,
            "epsg": epsg,
            "bounds": bounds,
            "geographic_bounds": geographic_bounds,
            "transformer": transform,
            "footprint": footprint,
            "native": footprint.intersection(zone_areas[entry.UTM]),
        }
    )

if not tiles:
    parser.exit(1, f"{year}: no indexed prediction tile intersects Bavaria\n")

# Use an adjacent band only outside native-band footprints.
uncovered_by_native = state.difference(
    shapely.union_all([tile["native"] for tile in tiles])
)
assigned = shapely.GeometryCollection()
for tile in tiles:
    eligible = tile["native"].union(
        tile["footprint"].intersection(uncovered_by_native)
    )
    tile["eligible"] = eligible
    tile["owned"] = eligible.difference(assigned)
    assigned = assigned.union(eligible)
uncovered_area = state.difference(assigned).area

# The 65-band input kept trees and rangeland where AEF was valid.
# The tree predictor accepted only code 2. Reproduce the producer's
# sorted, nearest-neighbor mosaic from raw LULC.
# https://docs.impactobservatory.com/lulc-maps/maps-for-good.html
known_nonforest = (1, 4, 5, 7, 8, 9, 11)
lulc_sources = []
for path in sorted((mapping / "LULC").glob(f"*_{year}.tif")):
    with rasterio.open(path) as raster:
        if raster.crs is None:
            parser.exit(1, f"{year}: missing original LULC CRS: {path.name}\n")
        bounds = transform_bounds(
            raster.crs, "EPSG:4326", *raster.bounds, densify_pts=101
        )
        if not box(*bounds).intersects(candidate):
            continue
        if (
            raster.count != 1
            or raster.nodata != 0
            or raster.dtypes[0] != "uint8"
        ):
            parser.exit(
                1, f"{year}: invalid original LULC metadata: {path.name}\n"
            )
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    lulc_sources.append((path, box(*bounds), digest))

output.parent.mkdir(parents=True, exist_ok=True)
staging = Path(tempfile.mkdtemp(prefix=f".{year}-", dir=output.parent))
logger.info(
    "%s: %s candidate tiles, evidence in %s", year, len(tiles), staging
)
logger.info(
    "%s: state outside prediction footprints = %.6f m²", year, uncovered_area
)

birch = np.zeros(grid.size, dtype=np.float64)
rows = []
for number, tile in enumerate(tiles, start=1):
    path = tile["path"]
    relative = tile["relative"]
    transform = tile["transformer"]
    owned = tile["owned"]
    overlaps = []
    for previous in tiles[: number - 1]:
        if previous["zone"] != tile["zone"]:
            continue
        overlap = previous["eligible"].intersection(tile["eligible"])
        if overlap.area > 0:
            overlaps.append((previous, overlap))

    selected_lulc = [
        (lulc, digest)
        for lulc, footprint, digest in lulc_sources
        if footprint.intersects(box(*tile["geographic_bounds"]))
    ]
    with path.open("rb") as stream:
        tile_digest = hashlib.file_digest(stream, "sha256").hexdigest()
    totals = np.zeros(4, dtype=np.float64)
    raster = rasterio.open(path)
    opened_rasters: list[DatasetReader | WarpedVRT] = [raster]
    comparison = []
    vrt = []
    # Keep sources open across windows and close them on every exit.
    try:  # pylint: disable=too-many-try-statements
        for other, overlap in overlaps:
            neighbor = rasterio.open(other["path"])
            opened_rasters.append(neighbor)
            comparison.append((neighbor, overlap))
        for lulc, _ in selected_lulc:
            raw_lulc = rasterio.open(lulc)
            opened_rasters.append(raw_lulc)
            layer = WarpedVRT(
                raw_lulc,
                crs=raster.crs,
                width=raster.width,
                height=raster.height,
                transform=raster.transform,
                resampling=Resampling.nearest,
                src_nodata=0,
                nodata=LULC_NODATA,
                dtype="int16",
            )
            opened_rasters.append(layer)
            vrt.append(layer)
        for _, window in raster.block_windows(CLASS_BAND):
            bounds = window_bounds(window, raster.transform)
            block = shapely.transform(
                shapely.segmentize(box(*bounds), 100),
                transform.transform,
                interleaved=False,
            )
            clip = block.intersection(owned)
            compare_here = [
                (other, overlap.intersection(block))
                for other, overlap in comparison
            ]
            if clip.area <= 0 and not any(
                overlap.area > 0 for _, overlap in compare_here
            ):
                continue

            labels = raster.read(
                CLASS_BAND, window=window, masked=True
            ).filled(PREDICTION_NODATA)
            for other, overlap in compare_here:
                if overlap.area <= 0:
                    continue
                left = max(bounds[0], other.bounds.left)
                bottom = max(bounds[1], other.bounds.bottom)
                right = min(bounds[2], other.bounds.right)
                top = min(bounds[3], other.bounds.top)
                if left >= right or bottom >= top:
                    continue
                offsets = (
                    (other.transform.c - raster.transform.c) / 10,
                    (other.transform.f - raster.transform.f) / 10,
                )
                if any(
                    abs(offset - round(offset)) > AFFINE_TOLERANCE
                    for offset in offsets
                ):
                    parser.exit(
                        1,
                        f"{year}: same UTM priority grid conflict: {relative} "
                        f"and {Path(other.name).name}\n",
                    )
                shared = (left, bottom, right, top)
                own_window = (
                    from_bounds(*shared, raster.transform)
                    .round_offsets()
                    .round_lengths()
                )
                other_window = (
                    from_bounds(*shared, other.transform)
                    .round_offsets()
                    .round_lengths()
                )
                own = raster.read(
                    CLASS_BAND, window=own_window, masked=True
                ).filled(PREDICTION_NODATA)
                other_labels = other.read(
                    CLASS_BAND, window=other_window, masked=True
                ).filled(PREDICTION_NODATA)
                differing = own != other_labels
                if not differing.any():
                    continue
                differences = [
                    shape(geometry)
                    for geometry, _ in shapes(
                        differing.astype("uint8"),
                        mask=differing,
                        transform=raster.window_transform(own_window),
                    )
                ]
                differences = shapely.transform(
                    shapely.segmentize(differences, 100),
                    transform.transform,
                    interleaved=False,
                )
                if np.any(
                    shapely.area(
                        shapely.intersection(
                            shapely.make_valid(differences), overlap
                        )
                    )
                    > 0
                ):
                    parser.exit(
                        1,
                        f"{year}: same UTM priority conflict: {relative} "
                        f"and {Path(other.name).name}\n",
                    )

            if clip.area <= 0:
                continue
            if not np.isin(labels, (PREDICTION_NODATA, 0, 1, 2, 3, 4)).all():
                parser.exit(
                    1,
                    f"{year}: unknown band 6 classification in "
                    f"{relative}, window {window}\n",
                )
            missing = labels == PREDICTION_NODATA
            kinds = np.zeros(labels.shape, dtype=np.uint8)
            kinds[labels == BIRCH_CLASS] = 1
            if missing.any():
                lulc_codes = np.full(labels.shape, LULC_NODATA, dtype=np.int16)
                for layer in vrt:
                    codes = layer.read(1, window=window)
                    np.copyto(lulc_codes, codes, where=codes != LULC_NODATA)
                kinds[missing] = 3
                kinds[missing & np.isin(lulc_codes, known_nonforest)] = 2

            geometry = []
            categories = []
            for polygon, category in shapes(
                kinds,
                mask=kinds != 0,
                transform=raster.window_transform(window),
            ):
                geometry.append(shape(polygon))
                categories.append(int(category))
            if not geometry:
                continue
            polygons = shapely.transform(
                shapely.segmentize(geometry, 100),
                transform.transform,
                interleaved=False,
            )
            invalid = ~shapely.is_valid(polygons)
            polygons[invalid] = shapely.make_valid(polygons[invalid])
            # Measure the clipped area before intersecting grid cells.
            clipped = shapely.intersection(polygons, clip)
            areas = shapely.area(clipped)
            category_codes = np.asarray(categories)
            totals += np.bincount(category_codes, weights=areas, minlength=4)
            birch_parts = clipped[(category_codes == 1) & (areas > 0)]
            pairs = cell_tree.query(birch_parts, predicate="intersects")
            if pairs.size:
                part, cell = pairs
                weights = shapely.area(
                    shapely.intersection(birch_parts[part], grid[cell])
                )
                birch += np.bincount(
                    cell, weights=weights, minlength=grid.size
                )
    finally:
        for reader in reversed(opened_rasters):
            reader.close()

    rows.append(
        {
            "year": year,
            "tile": relative.as_posix(),
            "utm": tile["zone"],
            "epsg": tile["epsg"],
            "west": tile["bounds"].left,
            "south": tile["bounds"].bottom,
            "east": tile["bounds"].right,
            "north": tile["bounds"].top,
            "sha256": tile_digest,
            "assigned_area_m2": owned.area,
            "birch_area_m2": totals[1],
            "known_nodata_area_m2": totals[2],
            "unknown_nodata_area_m2": totals[3],
            "lulc_sha256": json.dumps(
                {lulc.name: digest for lulc, digest in selected_lulc},
                sort_keys=True,
            ),
        }
    )
    logger.info(
        "%s: %s/%s %s, birch=%.3f m², known NoData=%.3f m², "
        "unknown NoData=%.6f m²",
        year,
        number,
        len(tiles),
        relative,
        totals[1],
        totals[2],
        totals[3],
    )

with (staging / "tiles.csv").open("w", encoding="utf-8", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)

unknown_area = math.fsum(row["unknown_nodata_area_m2"] for row in rows)
unknown_fraction = unknown_area / state.area
if uncovered_area > AREA_TOLERANCE_M2:
    parser.exit(
        1,
        f"{year}: {uncovered_area:.6f} m² outside prediction footprints; "
        f"see {staging / 'tiles.csv'}\n",
    )
if unknown_area > 0:
    logger.warning(
        "%s: omitted unknown NoData over %.6f m² (%.8f%% of state area)",
        year,
        unknown_area,
        100 * unknown_fraction,
    )

source_area = math.fsum(row["birch_area_m2"] for row in rows)
state_fraction = np.minimum(state_areas / cell_areas, 1).astype("float32")
if np.any(birch > state_areas + AREA_TOLERANCE_M2):
    parser.exit(
        1, f"{year}: class-2 area exceeds state area within a model cell\n"
    )
# Count confirmed birch against the full cell area.
birch_fraction = np.minimum(
    (birch / cell_areas).astype("float32"), state_fraction
)
grid_area = math.fsum(birch_fraction.astype(np.float64) * cell_areas)
if abs(grid_area - source_area) > 0.001 * source_area:
    parser.exit(
        1,
        f"{year}: class-2 area closure failed: source {source_area}, "
        f"grid {grid_area} m²\n",
    )

with state_path.open("rb") as stream:
    state_sha256 = hashlib.file_digest(stream, "sha256").hexdigest()
index_sha256 = {}
for suffix in (".shp", ".shx", ".dbf", ".prj", ".cpg"):
    sidecar = index_path.with_suffix(suffix)
    if sidecar.is_file():
        with sidecar.open("rb") as stream:
            index_sha256[sidecar.name] = hashlib.file_digest(
                stream, "sha256"
            ).hexdigest()

with Dataset(staging / "mask.nc", "w", format="NETCDF4") as nc:
    nc.Conventions = "CF-1.10"
    nc.title = "birch_mask"
    nc.year = year
    nc.species = "POLLEN_BIRCH"
    nc.area_crs = "EPSG:3035"
    nc.state_sha256 = state_sha256
    nc.index_sha256 = json.dumps(index_sha256, sort_keys=True)
    nc.source_birch_area_m2 = source_area
    nc.grid_birch_area_m2 = grid_area
    nc.uncovered_state_area_m2 = uncovered_area
    nc.unknown_nodata_area_m2 = unknown_area
    nc.unknown_nodata_fraction_of_state = unknown_fraction
    for name, values, units, axis in (
        ("time", [0.0], f"seconds since {year}-03-01 00:00:00 UTC", "T"),
        ("lat", (lat_edges[1:] + lat_edges[:-1]) / 2, "degrees_north", "Y"),
        ("lon", (lon_edges[1:] + lon_edges[:-1]) / 2, "degrees_east", "X"),
    ):
        nc.createDimension(name, len(values))
        coordinate = nc.createVariable(name, "f8", (name,), fill_value=False)
        coordinate.units = units
        coordinate.axis = axis
        coordinate.standard_name = {
            "time": "time",
            "lon": "longitude",
            "lat": "latitude",
        }[name]
        if name == "time":
            coordinate.calendar = "standard"
        coordinate[:] = values
    for name, values, description in (
        (
            "birch_fraction",
            birch_fraction,
            "Bavarian class-2 birch area divided by whole grid cell area",
        ),
        (
            "state_fraction",
            state_fraction,
            "Bavarian state area divided by whole grid cell area",
        ),
    ):
        variable = nc.createVariable(
            name, "f4", ("time", "lat", "lon"), fill_value=False
        )
        variable.units = "1"
        variable.long_name = description
        variable[0] = values.reshape(80, 120)

if output.exists():
    parser.exit(1, f"{year}: concurrent output already exists: {output}\n")
staging.rename(output)
logger.info(
    "%s: published %s; source=%.3f m², grid=%.3f m²",
    year,
    output,
    source_area,
    grid_area,
)
