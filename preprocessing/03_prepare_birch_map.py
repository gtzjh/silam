"""Aggregate the annual Betula classification over Bavarian SILAM grid cells."""

import argparse
from contextlib import ExitStack
import csv
import hashlib
import json
import math
from pathlib import Path
import tempfile

import geopandas as gpd
from netCDF4 import Dataset
import numpy as np
from pyproj import Transformer
import rasterio
from rasterio.enums import Resampling
from rasterio.features import shapes
from rasterio.vrt import WarpedVRT
from rasterio.warp import transform_bounds
from rasterio.windows import bounds as window_bounds, from_bounds
import shapely
from shapely.geometry import box, shape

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
    raise SystemExit(f"{year}: output already exists: {output}")
for path in (images / str(year), state_path, index_path):
    if not path.exists():
        raise SystemExit(f"{year}: required input is missing: {path}")

state_frame = gpd.read_file(state_path)
if (
    state_frame.crs is None or state_frame.crs.to_epsg() != 3035
    or state_frame.empty or state_frame.geometry.is_empty.any()
    or not state_frame.geometry.is_valid.all()
    or not state_frame.geom_type.isin(("Polygon", "MultiPolygon")).all()
):
    raise SystemExit(f"{year}: Bavarian boundary must contain valid EPSG:3035 polygons: {state_path}")

lon_edges = 8.5 + 0.05 * np.arange(121)
lat_edges = 47.0 + 0.05 * np.arange(81)
west, south = np.meshgrid(lon_edges[:-1], lat_edges[:-1])
east, north = np.meshgrid(lon_edges[1:], lat_edges[1:])
to_area = Transformer.from_crs(4326, 3035, always_xy=True)
grid = shapely.transform(
    shapely.segmentize(shapely.box(west, south, east, north), 0.0025),
    to_area.transform, interleaved=False,
).ravel()
cell_areas = shapely.area(grid)
domain = shapely.union_all(grid)
state = shapely.union_all(state_frame.geometry.to_numpy()).intersection(domain)
if state.is_empty or state.area <= 0:
    raise SystemExit(f"{year}: Bavarian boundary has no area in the model domain")
state_areas = shapely.area(shapely.intersection(grid, state))
cell_tree = shapely.STRtree(grid)

# Split pixel polygons at the meridian in equal-area coordinates.
west_zone = shapely.transform(
    shapely.segmentize(box(8.0, 46.5, 12.0, 51.5), 0.0025),
    to_area.transform, interleaved=False,
)
zone_areas = {"32N": state.intersection(west_zone), "33N": state.difference(west_zone)}

annual = gpd.read_file(index_path)
if annual.crs is None or not {"TILE", "YEAR", "UTM"} <= set(annual.columns):
    raise SystemExit(f"{year}: malformed tile index: {index_path}")
if annual.empty or annual.geometry.is_empty.any() or not annual.geometry.is_valid.all():
    raise SystemExit(f"{year}: missing or invalid footprints in {index_path}")

# The index selects candidates. Exact footprints come from the GeoTIFF transform.
state_bbox = transform_bounds("EPSG:3035", "EPSG:4326", *state.bounds, densify_pts=101)
index_geographic = annual.to_crs(4326)
candidate = box(state_bbox[0] - 0.01, state_bbox[1] - 0.01, state_bbox[2] + 0.01, state_bbox[3] + 0.01)
nearby = index_geographic[index_geographic.intersects(candidate)].sort_values(["UTM", "TILE"])
tiles = []
indexed_paths = set()

for entry in nearby.itertuples(index=False):
    if str(entry.YEAR) != str(year):
        raise SystemExit(f"{year}: tile index YEAR {entry.YEAR} does not match requested year: {entry.TILE}")
    if entry.UTM not in zone_areas or not isinstance(entry.TILE, str) or Path(entry.TILE).name != entry.TILE:
        raise SystemExit(f"{year}: invalid tile name or UTM zone in index: {entry.TILE}, {entry.UTM}")
    relative = Path(str(year), entry.UTM, entry.TILE)
    if relative in indexed_paths:
        continue
    indexed_paths.add(relative)
    path = images / relative
    if not path.is_file() or getattr(entry, "ERR", 0) != 0:
        raise SystemExit(f"{year}: missing or failed prediction tile: {relative}")

    with rasterio.open(path) as raster:
        epsg = 32600 + int(entry.UTM[:2])
        affine = raster.transform
        tags = raster.tags()
        if (
            raster.crs is None or raster.crs.to_epsg() != epsg
            or (affine.a, affine.b, affine.d, affine.e) != (10, 0, 0, -10)
            or not np.isfinite(affine).all()
            or raster.count != 6 or raster.dtypes != ("int16",) * 6
            or raster.nodatavals[5] != -32768 or raster.descriptions[5] != "predicted_class"
            or tags.get("model_group") != "tree"
            or tags.get("source_tile_path") != relative.as_posix()
        ):
            raise SystemExit(f"{year}: inconsistent CRS, 10 m grid, year or band 6 metadata: {relative}")
        bounds = raster.bounds
        transform = Transformer.from_crs(epsg, 3035, always_xy=True)
        projected = shapely.transform(
            shapely.segmentize(box(*bounds), 100), transform.transform, interleaved=False
        )
        footprint = projected.intersection(state)
        if footprint.area <= 0:
            continue
        geographic_bounds = transform_bounds(raster.crs, "EPSG:4326", *bounds, densify_pts=101)

    tiles.append({
        "relative": relative, "path": path, "zone": entry.UTM, "epsg": epsg,
        "bounds": bounds, "geographic_bounds": geographic_bounds, "transformer": transform,
        "footprint": footprint, "native": footprint.intersection(zone_areas[entry.UTM]),
    })

if not tiles:
    raise SystemExit(f"{year}: no indexed prediction tile intersects Bavaria")

# Fill space outside native-band footprints with an intersecting adjacent-band tile.
# The native band retains priority wherever it has a footprint.
uncovered_by_native = state.difference(shapely.union_all([tile["native"] for tile in tiles]))
assigned = shapely.GeometryCollection()
for tile in tiles:
    eligible = tile["native"].union(tile["footprint"].intersection(uncovered_by_native))
    tile["eligible"] = eligible
    tile["owned"] = eligible.difference(assigned)
    assigned = assigned.union(eligible)
uncovered_area = state.difference(assigned).area

# The shared 65-band input retained trees (2) and rangeland (11) only where
# the AEF features were valid. The tree predictor then accepted only code 2.
# Reproduce the producer's sorted, nearest-neighbor mosaic using raw LULC.
# https://docs.impactobservatory.com/lulc-maps/maps-for-good.html
known_nonforest = (1, 4, 5, 7, 8, 9, 11)
lulc_sources = []
for path in sorted((mapping / "LULC").glob(f"*_{year}.tif")):
    with rasterio.open(path) as raster:
        if raster.crs is None:
            raise SystemExit(f"{year}: missing original LULC CRS: {path.name}")
        bounds = transform_bounds(raster.crs, "EPSG:4326", *raster.bounds, densify_pts=101)
        if not box(*bounds).intersects(candidate):
            continue
        if raster.count != 1 or raster.nodata != 0 or raster.dtypes[0] != "uint8":
            raise SystemExit(f"{year}: invalid original LULC metadata: {path.name}")
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    lulc_sources.append((path, box(*bounds), digest))

output.parent.mkdir(parents=True, exist_ok=True)
staging = Path(tempfile.mkdtemp(prefix=f".{year}-", dir=output.parent))
print(f"{year}: {len(tiles)} candidate tiles, evidence in {staging}", flush=True)
print(f"{year}: state outside prediction footprints = {uncovered_area:.6f} m²", flush=True)

birch = np.zeros(grid.size, dtype=np.float64)
rows = []
for number, tile in enumerate(tiles, start=1):
    path = tile["path"]
    relative = tile["relative"]
    transform = tile["transformer"]
    owned = tile["owned"]
    overlaps = []
    for previous in tiles[:number - 1]:
        if previous["zone"] != tile["zone"]:
            continue
        overlap = previous["eligible"].intersection(tile["eligible"])
        if overlap.area > 0:
            overlaps.append((previous, overlap))

    selected_lulc = [
        (lulc, digest) for lulc, footprint, digest in lulc_sources
        if footprint.intersects(box(*tile["geographic_bounds"]))
    ]
    with path.open("rb") as stream:
        tile_digest = hashlib.file_digest(stream, "sha256").hexdigest()
    totals = np.zeros(4, dtype=np.float64)
    with ExitStack() as stack:
        raster = stack.enter_context(rasterio.open(path))
        comparison = [
            (stack.enter_context(rasterio.open(other["path"])), overlap)
            for other, overlap in overlaps
        ]
        vrt = [
            stack.enter_context(WarpedVRT(
                stack.enter_context(rasterio.open(lulc)),
                crs=raster.crs, width=raster.width, height=raster.height,
                transform=raster.transform, resampling=Resampling.nearest,
                src_nodata=0, nodata=-128, dtype="int16",
            ))
            for lulc, _ in selected_lulc
        ]
        for _, window in raster.block_windows(6):
            bounds = window_bounds(window, raster.transform)
            block = shapely.transform(
                shapely.segmentize(box(*bounds), 100), transform.transform, interleaved=False
            )
            clip = block.intersection(owned)
            compare_here = [(other, overlap.intersection(block)) for other, overlap in comparison]
            if clip.area <= 0 and not any(overlap.area > 0 for _, overlap in compare_here):
                continue

            labels = raster.read(6, window=window, masked=True).filled(-32768)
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
                if any(abs(offset - round(offset)) > 1e-8 for offset in offsets):
                    raise SystemExit(f"{year}: same UTM priority grid conflict: {relative} and {Path(other.name).name}")
                shared = (left, bottom, right, top)
                own_window = from_bounds(*shared, raster.transform).round_offsets().round_lengths()
                other_window = from_bounds(*shared, other.transform).round_offsets().round_lengths()
                own = raster.read(6, window=own_window, masked=True).filled(-32768)
                other_labels = other.read(6, window=other_window, masked=True).filled(-32768)
                differing = own != other_labels
                if not differing.any():
                    continue
                differences = [
                    shape(geometry) for geometry, _ in shapes(
                        differing.astype("uint8"), mask=differing,
                        transform=raster.window_transform(own_window),
                    )
                ]
                differences = shapely.transform(
                    shapely.segmentize(differences, 100), transform.transform, interleaved=False
                )
                if np.any(shapely.area(shapely.intersection(shapely.make_valid(differences), overlap)) > 0):
                    raise SystemExit(f"{year}: same UTM priority conflict: {relative} and {Path(other.name).name}")

            if clip.area <= 0:
                continue
            if not np.isin(labels, (-32768, 0, 1, 2, 3, 4)).all():
                raise SystemExit(f"{year}: unknown band 6 classification in {relative}, window {window}")
            missing = labels == -32768
            kinds = np.zeros(labels.shape, dtype=np.uint8)
            kinds[labels == 2] = 1
            if missing.any():
                lulc_codes = np.full(labels.shape, -128, dtype=np.int16)
                for layer in vrt:
                    codes = layer.read(1, window=window)
                    np.copyto(lulc_codes, codes, where=codes != -128)
                kinds[missing] = 3
                kinds[missing & np.isin(lulc_codes, known_nonforest)] = 2

            geometry = []
            categories = []
            for polygon, category in shapes(kinds, mask=kinds != 0, transform=raster.window_transform(window)):
                geometry.append(shape(polygon))
                categories.append(int(category))
            if not geometry:
                continue
            polygons = shapely.transform(
                shapely.segmentize(geometry, 100), transform.transform, interleaved=False
            )
            invalid = ~shapely.is_valid(polygons)
            polygons[invalid] = shapely.make_valid(polygons[invalid])
            # Clip geometries against the assigned state/UTM footprint. The
            # pre-grid area total is measured directly from these polygons.
            clipped = shapely.intersection(polygons, clip)
            areas = shapely.area(clipped)
            categories = np.asarray(categories)
            totals += np.bincount(categories, weights=areas, minlength=4)
            birch_parts = clipped[(categories == 1) & (areas > 0)]
            pairs = cell_tree.query(birch_parts, predicate="intersects")
            if pairs.size:
                part, cell = pairs
                weights = shapely.area(shapely.intersection(birch_parts[part], grid[cell]))
                birch += np.bincount(cell, weights=weights, minlength=grid.size)

    rows.append({
        "year": year, "tile": relative.as_posix(), "utm": tile["zone"], "epsg": tile["epsg"],
        "west": tile["bounds"].left, "south": tile["bounds"].bottom,
        "east": tile["bounds"].right, "north": tile["bounds"].top,
        "sha256": tile_digest, "assigned_area_m2": owned.area,
        "birch_area_m2": totals[1], "known_nodata_area_m2": totals[2],
        "unknown_nodata_area_m2": totals[3],
        "lulc_sha256": json.dumps({lulc.name: digest for lulc, digest in selected_lulc}, sort_keys=True),
    })
    print(
        f"{year}: {number}/{len(tiles)} {relative}, birch={totals[1]:.3f} m², "
        f"known NoData={totals[2]:.3f} m², unknown NoData={totals[3]:.6f} m²",
        flush=True,
    )

with (staging / "tiles.csv").open("w", encoding="utf-8", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)

unknown_area = math.fsum(row["unknown_nodata_area_m2"] for row in rows)
if unknown_area > 0 or uncovered_area > 0.01:
    raise SystemExit(
        f"{year}: unresolved NoData: {unknown_area:.6f} m² inside prediction tiles, "
        f"{uncovered_area:.6f} m² outside their footprints; see {staging / 'tiles.csv'}"
    )

source_area = math.fsum(row["birch_area_m2"] for row in rows)
state_fraction = np.minimum(state_areas / cell_areas, 1).astype("float32")
if np.any(birch > state_areas + 0.01):
    raise SystemExit(f"{year}: class-2 area exceeds state area within a model cell")
birch_fraction = np.minimum((birch / cell_areas).astype("float32"), state_fraction)
grid_area = math.fsum(birch_fraction.astype(np.float64) * cell_areas)
if abs(grid_area - source_area) > 0.001 * source_area:
    raise SystemExit(f"{year}: class-2 area closure failed: source {source_area}, grid {grid_area} m²")

with state_path.open("rb") as stream:
    state_sha256 = hashlib.file_digest(stream, "sha256").hexdigest()
index_sha256 = {}
for suffix in (".shp", ".shx", ".dbf", ".prj", ".cpg"):
    sidecar = index_path.with_suffix(suffix)
    if sidecar.is_file():
        with sidecar.open("rb") as stream:
            index_sha256[sidecar.name] = hashlib.file_digest(stream, "sha256").hexdigest()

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
    for name, values, units, axis in (
        ("time", [0.0], f"seconds since {year}-03-01 00:00:00 UTC", "T"),
        ("lat", (lat_edges[1:] + lat_edges[:-1]) / 2, "degrees_north", "Y"),
        ("lon", (lon_edges[1:] + lon_edges[:-1]) / 2, "degrees_east", "X"),
    ):
        nc.createDimension(name, len(values))
        coordinate = nc.createVariable(name, "f8", (name,), fill_value=False)
        coordinate.units = units
        coordinate.axis = axis
        coordinate.standard_name = {"time": "time", "lon": "longitude", "lat": "latitude"}[name]
        if name == "time":
            coordinate.calendar = "standard"
        coordinate[:] = values
    for name, values, description in (
        ("birch_fraction", birch_fraction, "Bavarian class-2 birch area divided by whole grid cell area"),
        ("state_fraction", state_fraction, "Bavarian state area divided by whole grid cell area"),
    ):
        variable = nc.createVariable(name, "f4", ("time", "lat", "lon"), fill_value=False)
        variable.units = "1"
        variable.long_name = description
        variable[0] = values.reshape(80, 120)

if output.exists():
    raise SystemExit(f"{year}: concurrent output already exists: {output}")
staging.rename(output)
print(f"{year}: published {output}; source={source_area:.3f} m², grid={grid_area:.3f} m²")
