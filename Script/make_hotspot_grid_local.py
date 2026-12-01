#!/usr/bin/env python3
"""
Build the Edo hotspot grid LOCALLY from the loss-year GeoTIFF you already downloaded
(edo_hansen_lossyear.tif). No Earth Engine task needed.

Setup (once, inside your .venv):
    python -m pip install tifffile

Run (from the Script folder):
    python make_hotspot_grid_local.py

Optional:
    python make_hotspot_grid_local.py --tif "C:\\path\\to\\edo_hansen_lossyear.tif" --grid-deg 0.02 --recent-start 2018

What it does
  * Reads the 30 m raster (value = loss year code, 1-25 = 2001-2025, 0 = no loss; forest in 2000 only)
  * Keeps pixels lost in the recent period (default 2018 onwards)
  * Converts each pixel to hectares (latitude-corrected) and sums them into a square grid
  * Writes data/hotspot_grid.geojson (properties: loss_ha, cx, cy)
  * Cross-checks the grid total against data/lga_summary.csv (loss_recent_ha)
"""
import argparse
import glob
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

try:
    import tifffile
except ImportError:
    sys.exit("Missing package. Run:  python -m pip install tifffile")

M_PER_DEG = 111319.49  # metres per degree of latitude (spherical approximation)


def find_tifs(user_pattern):
    if user_pattern:
        files = sorted(glob.glob(user_pattern))
    else:
        files = []
        for folder in ["data", ".", str(Path.home() / "Downloads")]:
            files += glob.glob(str(Path(folder) / "edo_hansen_lossyear*.tif"))
        files = sorted(set(files))
    if not files:
        sys.exit(
            "Could not find edo_hansen_lossyear*.tif. Put it in the Script folder (or Script\\data) "
            "or pass --tif \"full\\path\\to\\file.tif\"."
        )
    return files


def _raw_tag(page, code):
    tag = page.tags.get(code)
    return None if tag is None else tag.value


def read_geotiff(path):
    """Return (array, x0, y0, dx, dy): top-left corner of the raster and pixel size in degrees."""
    with tifffile.TiffFile(path) as tif:
        page = tif.pages[0]
        arr = page.asarray()
        scale = _raw_tag(page, 33550)  # ModelPixelScaleTag
        tie = _raw_tag(page, 33922)    # ModelTiepointTag
        trans = _raw_tag(page, 34264)  # ModelTransformationTag
    if arr.ndim == 3:
        arr = arr[..., 0] if arr.shape[-1] <= 4 else arr[0]
    if scale is not None and tie is not None:
        sx, sy = float(scale[0]), float(scale[1])
        i, j, _, x, y, _ = [float(v) for v in tie[:6]]
        return arr, x - i * sx, y + j * sy, sx, sy
    if trans is not None:
        m = [float(v) for v in trans]
        return arr, m[3], m[7], m[0], -m[5]
    sys.exit(f"{path}: no GeoTIFF georeferencing found. Was it exported in EPSG:4326 from Earth Engine?")


def aggregate_file(path, recent_code, step, origin):
    arr, x0, y0, dx, dy = read_geotiff(path)
    mask = (arr >= recent_code) & (arr > 0)
    rows, cols = np.nonzero(mask)
    if rows.size == 0:
        return pd.DataFrame(columns=["ix", "iy", "loss_ha"])
    lon = x0 + (cols + 0.5) * dx
    lat = y0 - (rows + 0.5) * dy
    area_ha = (dx * M_PER_DEG * np.cos(np.radians(lat))) * (dy * M_PER_DEG) / 1e4
    ix = np.floor((lon - origin[0]) / step).astype(np.int64)
    iy = np.floor((lat - origin[1]) / step).astype(np.int64)
    df = pd.DataFrame({"ix": ix, "iy": iy, "loss_ha": area_ha})
    return df.groupby(["ix", "iy"], as_index=False)["loss_ha"].sum()


def main():
    p = argparse.ArgumentParser(description="Hotspot grid from the downloaded loss-year raster")
    p.add_argument("--tif", default=None, help="Path or glob of the loss-year GeoTIFF(s)")
    p.add_argument("--grid-deg", type=float, default=0.02, help="Cell size in degrees (~2.2 km)")
    p.add_argument("--recent-start", type=int, default=2018, help="First year counted as recent loss")
    p.add_argument("--out", default="data/hotspot_grid.geojson")
    a = p.parse_args()

    files = find_tifs(a.tif)
    print("Using:", *files, sep="\n  ")
    recent_code = a.recent_start - 2000

    # Fixed grid origin so that results do not depend on tile order (snapped to the step)
    origin = (math.floor(2.0 / a.grid_deg) * a.grid_deg, math.floor(4.0 / a.grid_deg) * a.grid_deg)

    parts = [aggregate_file(f, recent_code, a.grid_deg, origin) for f in files]
    cells = pd.concat(parts).groupby(["ix", "iy"], as_index=False)["loss_ha"].sum()
    cells = cells[cells["loss_ha"] > 0]
    if cells.empty:
        sys.exit("No recent-loss pixels found. Check the file and --recent-start.")

    features = []
    for ix, iy, ha in cells.itertuples(index=False):
        x0 = origin[0] + ix * a.grid_deg
        y0 = origin[1] + iy * a.grid_deg
        x1, y1 = x0 + a.grid_deg, y0 + a.grid_deg
        features.append({
            "type": "Feature",
            "properties": {"loss_ha": round(float(ha), 2), "cx": round(x0 + a.grid_deg / 2, 5),
                           "cy": round(y0 + a.grid_deg / 2, 5)},
            "geometry": {"type": "Polygon", "coordinates": [[[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]]]},
        })

    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"type": "FeatureCollection", "features": features}))

    grid_sum = float(cells["loss_ha"].sum())
    print(f"\nWrote {len(features):,} cells to {out}")
    print(f"Total recent loss in grid ({a.recent_start}+): {grid_sum:,.0f} ha")
    print(f"Largest cell: {cells['loss_ha'].max():,.1f} ha")

    lga_csv = Path("data/lga_summary.csv")
    if lga_csv.exists():
        lga_sum = float(pd.read_csv(lga_csv)["loss_recent_ha"].sum())
        print(f"LGA table total (loss_recent_ha): {lga_sum:,.0f} ha  ->  difference {100 * (grid_sum / lga_sum - 1):+.2f}%")
        print("A difference within about +/-1% is expected (pixel-area approximation and LGA edges).")
    else:
        print("data/lga_summary.csv not found, so the cross-check was skipped.")


if __name__ == "__main__":
    main()