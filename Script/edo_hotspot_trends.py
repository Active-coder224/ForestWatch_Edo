#!/usr/bin/env python3
"""
ForestWatch Edo - hotspot trends, hotspot statistics and forest status (runs locally, no Earth Engine)
====================================================================================================
Inputs (./data, produced by edo_forest_analysis.py and edo_story_layers.py)
    edo_hansen_lossyear.tif   30 m loss year (1-25 = 2001-2025, 0 = no loss or not forest)
    forest2000_mask.npy       30 m forest mask for 2000 on the same grid (1 = forest)
    lga_summary.geojson       LGA polygons
    protected_areas.geojson   WDPA polygons (optional)

What it does
    1. Forest status raster: remaining forest 2025 / lost 2001-2017 / lost 2018-2025  (GeoTIFF for QGIS)
    2. Full 0.02 deg grid over Edo (ALL cells, not just cells with loss) with, per cell:
         forest2000_ha, forest2025_ha, loss_2018_21_ha, loss_2022_25_ha, loss_recent_ha,
         intensity_pct  (= recent loss as % of the cell's year-2000 forest)
    3. Getis-Ord Gi* on recent loss (queen neighbourhood incl. the cell itself) -> z-score, p-value,
       ArcGIS-style confidence bins and a Benjamini-Hochberg FDR flag (controls false discoveries
       across ~5,000 simultaneous tests)
    4. Trend class comparing two equal 4-year periods (2018-21 vs 2022-25):
         New, Intensifying, Persistent, Diminishing, Low / no loss
    5. Priority tier: 1 = significant hotspot that is New or Intensifying (act now)
                      2 = significant hotspot, Persistent or Diminishing (sustained pressure)
                      3 = not significant but losing > 20 % of its 2000 forest (watch list)
    6. LGA and protected-area totals (protected areas merged first so overlaps are not double counted)

Run (inside .venv, from the Script folder):
    python edo_hotspot_trends.py
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from PIL import Image, ImageDraw

from make_hotspot_grid_local import M_PER_DEG, read_geotiff

EARLY = (18, 21)   # loss-year codes 2018-2021
LATE = (22, 25)    # loss-year codes 2022-2025
TREND_ORDER = ["New", "Intensifying", "Persistent", "Diminishing", "Low / no loss"]


# ----------------------------------------------------------------------------- helpers
def rasterize(features, shape, x0, y0, dx, dy, values=None) -> np.ndarray:
    """Burn polygons into a uint8/uint16 array on the raster grid (PIL, no GDAL needed). Holes are respected."""
    h, w = shape
    img = Image.new("I", (w, h), 0)
    draw = ImageDraw.Draw(img)

    def to_px(ring):
        return [((x - x0) / dx, (y0 - y) / dy) for x, y in ring]

    for i, f in enumerate(features):
        val = values[i] if values is not None else 1
        g = f["geometry"]
        polys = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]] if g["type"] == "Polygon" else []
        if g["type"] == "GeometryCollection":
            polys = [gg["coordinates"] for gg in g["geometries"] if gg["type"] == "Polygon"]
            polys += [p for gg in g["geometries"] if gg["type"] == "MultiPolygon" for p in gg["coordinates"]]
        for poly in polys:
            draw.polygon(to_px(poly[0]), fill=int(val))
            for hole in poly[1:]:
                draw.polygon(to_px(hole), fill=0)
    return np.array(img, dtype=np.int32)


def pixel_area_ha(y0, dy, dx, h) -> np.ndarray:
    lat = y0 - (np.arange(h) + 0.5) * dy
    return (dx * M_PER_DEG * np.cos(np.radians(lat))) * (dy * M_PER_DEG) / 1e4  # one value per row


def write_geotiff(path: Path, arr: np.ndarray, x0, y0, dx, dy):
    """Minimal EPSG:4326 GeoTIFF writer (tifffile + GeoKeys)."""
    geokeys = [1, 1, 0, 3,  1024, 0, 1, 2,  1025, 0, 1, 1,  2048, 0, 1, 4326]
    tifffile.imwrite(
        path, arr, compression="zlib", photometric="minisblack",
        extratags=[
            (33550, "d", 3, (dx, dy, 0.0), False),
            (33922, "d", 6, (0.0, 0.0, 0.0, x0, y0, 0.0), False),
            (34735, "H", len(geokeys), geokeys, False),
            (42113, "s", 0, "0", False),  # GDAL nodata = 0
        ],
    )


def block_sum(values: np.ndarray, iy: np.ndarray, ix: np.ndarray, ny: int, nx: int) -> np.ndarray:
    out = np.zeros((ny, nx))
    np.add.at(out, (iy, ix), values)
    return out


def getis_ord_gi_star(x: np.ndarray, valid: np.ndarray):
    """Gi* with binary queen weights (3x3 including self), restricted to valid study-area cells."""
    xv = np.where(valid, x, 0.0)
    n = int(valid.sum())
    mean = xv[valid].mean()
    s = math.sqrt((xv[valid] ** 2).mean() - mean ** 2)
    pad_x = np.pad(xv, 1)
    pad_v = np.pad(valid.astype(float), 1)
    sum_wx = np.zeros_like(xv)
    sum_w = np.zeros_like(xv)
    for oy in (-1, 0, 1):
        for ox in (-1, 0, 1):
            sl = (slice(1 + oy, 1 + oy + x.shape[0]), slice(1 + ox, 1 + ox + x.shape[1]))
            sum_wx += pad_x[sl]
            sum_w += pad_v[sl]
    # binary weights -> sum(w^2) == sum(w)
    denom = s * np.sqrt((n * sum_w - sum_w ** 2) / (n - 1))
    z = np.where(valid & (denom > 0), (sum_wx - mean * sum_w) / np.where(denom > 0, denom, 1), np.nan)
    p = np.vectorize(lambda v: math.erfc(abs(v) / math.sqrt(2)) if not np.isnan(v) else np.nan)(z)
    return z, p


def bh_fdr(p: np.ndarray, alpha: float = 0.05) -> np.ndarray:
    flat = p[~np.isnan(p)]
    order = np.sort(flat)
    m = len(order)
    thresh = order[order <= alpha * np.arange(1, m + 1) / m]
    cut = thresh.max() if thresh.size else -1
    return (~np.isnan(p)) & (p <= cut)


def gi_bin(z: float) -> int:
    if np.isnan(z):
        return 0
    for k, lim in ((3, 2.576), (2, 1.960), (1, 1.645)):
        if abs(z) >= lim:
            return int(math.copysign(k, z))
    return 0


def trend_class(e: float, l: float) -> str:
    if e < 1 and l >= 5:
        return "New"
    if l >= 10 and l >= 1.5 * e:
        return "Intensifying"
    if e >= 10 and l < 0.67 * e:
        return "Diminishing"
    if e >= 10 and l >= 10:
        return "Persistent"
    return "Low / no loss"


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description="Hotspot trends and statistics for Edo")
    ap.add_argument("--data", default="data")
    ap.add_argument("--grid-deg", type=float, default=0.02)
    ap.add_argument("--min-forest-ha", type=float, default=10, help="Cells with less 2000 forest are not classified")
    a = ap.parse_args()
    D = Path(a.data)

    loss, x0, y0, dx, dy = read_geotiff(D / "edo_hansen_lossyear.tif")
    forest = np.load(D / "forest2000_mask.npy").astype(bool)
    assert forest.shape == loss.shape, "forest mask and loss raster grids differ - re-run edo_story_layers.py"
    h, w = loss.shape
    print(f"Grid {w} x {h} px, pixel {dx:.8f} deg")

    lga_geo = json.loads((D / "lga_summary.geojson").read_text())
    lga_names = [f["properties"]["lga"] for f in lga_geo["features"]]
    lga_id = rasterize(lga_geo["features"], loss.shape, x0, y0, dx, dy, values=list(range(1, len(lga_names) + 1)))
    edo = lga_id > 0
    forest &= edo
    print(f"Edo pixels: {int(edo.sum()):,}; forest-2000 pixels in Edo: {int(forest.sum()):,}")

    pa_path = D / "protected_areas.geojson"
    pa = None
    if pa_path.exists():
        pa_geo = json.loads(pa_path.read_text())
        pa = rasterize(pa_geo["features"], loss.shape, x0, y0, dx, dy) > 0  # union of all areas
        pa &= edo

    row_ha = pixel_area_ha(y0, dy, dx, h)[:, None]
    area = np.broadcast_to(row_ha, loss.shape)

    lost = forest & (loss > 0)
    early = forest & (loss >= EARLY[0]) & (loss <= EARLY[1])
    late = forest & (loss >= LATE[0]) & (loss <= LATE[1])
    recent = early | late

    # 1. forest status raster -------------------------------------------------------------
    status = np.zeros(loss.shape, np.uint8)
    status[forest & ~lost] = 1                     # remaining forest (no loss recorded 2001-2025)
    status[forest & lost & ~recent] = 2            # lost 2001-2017
    status[recent] = 3                             # lost 2018-2025
    write_geotiff(D / "edo_forest_status.tif", status, x0, y0, dx, dy)
    print("Wrote edo_forest_status.tif (1 remaining, 2 lost 2001-17, 3 lost 2018-25)")

    # 2. grid statistics --------------------------------------------------------------------
    step = a.grid_deg
    ox = math.floor(2.0 / step) * step
    oy = math.floor(4.0 / step) * step
    cols = np.arange(w)
    rows = np.arange(h)
    ixp = np.floor((x0 + (cols + 0.5) * dx - ox) / step).astype(int)
    iyp = np.floor((y0 - (rows + 0.5) * dy - oy) / step).astype(int)
    ix0, iy0 = ixp.min(), iyp.min()
    nx, ny = ixp.max() - ix0 + 1, iyp.max() - iy0 + 1
    IX = np.broadcast_to((ixp - ix0)[None, :], loss.shape)
    IY = np.broadcast_to((iyp - iy0)[:, None], loss.shape)

    def gsum(mask):
        return block_sum(area[mask], IY[mask], IX[mask], ny, nx)

    g = {
        "edo_ha": gsum(edo), "forest2000_ha": gsum(forest), "loss_total_ha": gsum(lost),
        "loss_2018_21_ha": gsum(early), "loss_2022_25_ha": gsum(late),
    }
    g["loss_recent_ha"] = g["loss_2018_21_ha"] + g["loss_2022_25_ha"]
    g["forest2025_ha"] = g["forest2000_ha"] - g["loss_total_ha"]
    cell_ha = block_sum(area.ravel(), IY.ravel(), IX.ravel(), ny, nx)
    valid = g["edo_ha"] > 0.25 * cell_ha  # cell must be at least a quarter inside Edo

    # 3. Gi* --------------------------------------------------------------------------------
    z, p = getis_ord_gi_star(g["loss_recent_ha"], valid)
    fdr = bh_fdr(np.where(valid, p, np.nan))

    # 4/5. trend + priority and features ----------------------------------------------------
    feats = []
    for j in range(ny):
        for i in range(nx):
            if not valid[j, i]:
                continue
            f2000 = g["forest2000_ha"][j, i]
            e, l = g["loss_2018_21_ha"][j, i], g["loss_2022_25_ha"][j, i]
            rec = e + l
            inten = 100 * rec / f2000 if f2000 > 0 else 0.0
            classified = f2000 >= a.min_forest_ha
            tr = trend_class(e, l) if classified else "Low / no loss"
            zb = gi_bin(z[j, i])
            hot = bool(fdr[j, i] and z[j, i] > 0)
            if hot and tr in ("New", "Intensifying"):
                tier = 1
            elif hot:
                tier = 2
            elif classified and inten > 20:
                tier = 3
            else:
                tier = 0
            xa = ox + (ix0 + i) * step
            ya = oy + (iy0 + j) * step
            feats.append({
                "type": "Feature",
                "properties": {
                    "cell_id": f"E{ix0 + i}N{iy0 + j}",
                    "cx": round(xa + step / 2, 4), "cy": round(ya + step / 2, 4),
                    "forest2000_ha": round(f2000, 1), "forest2025_ha": round(g["forest2025_ha"][j, i], 1),
                    "loss_total_ha": round(g["loss_total_ha"][j, i], 1),
                    "loss_2018_21_ha": round(e, 1), "loss_2022_25_ha": round(l, 1), "loss_recent_ha": round(rec, 1),
                    "intensity_pct": round(inten, 1),
                    "gi_z": None if np.isnan(z[j, i]) else round(float(z[j, i]), 2),
                    "gi_p": None if np.isnan(p[j, i]) else float(f"{p[j, i]:.3g}"),
                    "gi_bin": zb, "gi_fdr_hot": hot, "trend": tr, "priority": tier,
                },
                "geometry": {"type": "Polygon", "coordinates": [[
                    [round(xa, 5), round(ya, 5)], [round(xa + step, 5), round(ya, 5)],
                    [round(xa + step, 5), round(ya + step, 5)], [round(xa, 5), round(ya + step, 5)],
                    [round(xa, 5), round(ya, 5)]]]},
            })
    (D / "hotspot_cells.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": feats}))
    cells = pd.DataFrame([f["properties"] for f in feats])
    print(f"Wrote hotspot_cells.geojson: {len(cells):,} cells")

    # 6. summaries --------------------------------------------------------------------------
    def tot(mask):
        return float(area[mask].sum())

    lga_rows = []
    for k, name in enumerate(lga_names, 1):
        m = lga_id == k
        f2000 = tot(forest & m)
        lga_rows.append({
            "lga": name, "forest2000_ha": f2000, "forest2025_ha": f2000 - tot(lost & m),
            "loss_2018_21_ha": tot(early & m), "loss_2022_25_ha": tot(late & m),
        })
    lga_df = pd.DataFrame(lga_rows)
    lga_df["forest_remaining_pct"] = 100 * lga_df["forest2025_ha"] / lga_df["forest2000_ha"]
    lga_df["change_late_vs_early_pct"] = 100 * (lga_df["loss_2022_25_ha"] / lga_df["loss_2018_21_ha"] - 1)
    lga_df.round(1).to_csv(D / "lga_trends.csv", index=False)

    trend_tab = (cells.groupby("trend").agg(cells=("cell_id", "size"), loss_recent_ha=("loss_recent_ha", "sum"),
                                             loss_2022_25_ha=("loss_2022_25_ha", "sum"))
                 .reindex(TREND_ORDER).fillna(0))
    tier_tab = cells.groupby("priority").agg(cells=("cell_id", "size"), loss_recent_ha=("loss_recent_ha", "sum"))
    pri_lga = None

    summary = {
        "edo_area_ha": tot(edo),
        "forest2000_ha": tot(forest), "forest2025_ha": tot(forest & ~lost),
        "loss_total_ha": tot(lost), "loss_2018_21_ha": tot(early), "loss_2022_25_ha": tot(late),
        "cells": int(len(cells)),
        "gi_hot_fdr_cells": int(cells["gi_fdr_hot"].sum()),
        "gi_hot_fdr_loss_recent_ha": float(cells.loc[cells.gi_fdr_hot, "loss_recent_ha"].sum()),
        "trend": trend_tab.round(1).reset_index().to_dict(orient="records"),
        "priority": tier_tab.round(1).reset_index().to_dict(orient="records"),
    }
    if pa is not None:
        summary.update({
            "pa_area_ha": tot(pa), "pa_forest2000_ha": tot(forest & pa), "pa_forest2025_ha": tot(forest & pa & ~lost),
            "pa_loss_total_ha": tot(lost & pa), "pa_loss_recent_ha": tot(recent & pa),
            "pa_share_of_recent_loss_pct": 100 * tot(recent & pa) / tot(recent),
            "pa_share_of_edo_area_pct": 100 * tot(pa) / tot(edo),
        })
    (D / "hotspot_trends_summary.json").write_text(json.dumps(summary, indent=2, default=float))

    # console report
    print("\n=== Edo summary ===")
    print(f"Forest 2000: {summary['forest2000_ha']:,.0f} ha -> remaining 2025: {summary['forest2025_ha']:,.0f} ha "
          f"({100 * summary['forest2025_ha'] / summary['forest2000_ha']:.1f}%)")
    print(f"Loss 2018-21: {summary['loss_2018_21_ha']:,.0f} ha | 2022-25: {summary['loss_2022_25_ha']:,.0f} ha")
    print(f"Gi* hotspots (FDR 5%): {summary['gi_hot_fdr_cells']} cells holding "
          f"{summary['gi_hot_fdr_loss_recent_ha']:,.0f} ha of recent loss")
    print("\nTrend classes:\n", trend_tab.round(0).to_string())
    print("\nPriority tiers:\n", tier_tab.round(0).to_string())
    if pa is not None:
        print(f"\nProtected areas: {summary['pa_share_of_edo_area_pct']:.1f}% of Edo, "
              f"{summary['pa_share_of_recent_loss_pct']:.1f}% of 2018-25 loss "
              f"({summary['pa_loss_recent_ha']:,.0f} ha); forest left inside: "
              f"{summary['pa_forest2025_ha']:,.0f} of {summary['pa_forest2000_ha']:,.0f} ha")
    print("\nLGAs by forest remaining:\n",
          lga_df.sort_values("forest_remaining_pct")[["lga", "forest_remaining_pct", "loss_2018_21_ha",
                                                      "loss_2022_25_ha", "change_late_vs_early_pct"]]
          .round(1).to_string(index=False))


if __name__ == "__main__":
    main()
