#!/usr/bin/env python3
"""
ForestWatch Edo - extra Earth Engine layers for the story map
=============================================================
Adds the context that the first pipeline (edo_forest_analysis.py) does not produce:

  1. Forest mask for the year 2000 on EXACTLY the same 30 m grid as data/edo_hansen_lossyear.tif
     -> lets us separate "intact forest" from "never forest" (both are 0 in the loss raster)
  2. Protected areas (WDPA: forest reserves, national park) inside Edo, with loss statistics per area
  3. Recent RADD radar alerts (last N days before the newest alert) as point features

Run (from the Script folder, inside .venv):
    python edo_story_layers.py --project YOUR_GCP_PROJECT_ID

Outputs (./data)
    forest2000_mask.npy           uint8 array (1 = forest in 2000), same shape as the loss-year GeoTIFF
    protected_areas.geojson       WDPA polygons + loss statistics
    protected_area_stats.csv      same statistics as a table
    radd_recent_alerts.geojson    one point per alert patch (area, date, confidence)
    story_layers_metadata.json    parameters and dataset versions used
"""
from __future__ import annotations

import argparse
import io
import json
from datetime import date, datetime, timedelta, timezone
from pathlib import Path

import ee
import numpy as np
import pandas as pd

from edo_forest_analysis import (
    HANSEN_ID, LGA_FIELD, RADD_ID, get_edo, hansen_layers, init_ee,
)
from make_hotspot_grid_local import read_geotiff

WDPA_ID = "WCMC/WDPA/current/polygons"


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--project", required=True)
    p.add_argument("--out", default="data")
    p.add_argument("--tree-cover", type=int, default=30)
    p.add_argument("--recent-start", type=int, default=2018)
    p.add_argument("--alert-days", type=int, default=180, help="Alerts from the last N days before the newest alert")
    p.add_argument("--tiles", type=int, default=4, help="Row blocks for the forest-mask download (keeps requests small)")
    return p.parse_args()


# ----------------------------------------------------------------------------- 1. forest mask
def download_forest_mask(forest2000, lossyear_tif: Path, n_tiles: int) -> np.ndarray:
    """Pull the forest-2000 mask with computePixels on the loss raster's own grid (pixel-perfect alignment)."""
    arr, x0, y0, dx, dy = read_geotiff(lossyear_tif)
    h, w = arr.shape
    rows = np.linspace(0, h, n_tiles + 1).astype(int)
    img = forest2000.unmask(0).toByte().rename("f")
    parts = []
    for i in range(n_tiles):
        r0, r1 = rows[i], rows[i + 1]
        req = {
            "expression": img,
            "fileFormat": "NUMPY_NDARRAY",
            "grid": {
                "dimensions": {"width": int(w), "height": int(r1 - r0)},
                "affineTransform": {
                    "scaleX": dx, "shearX": 0, "translateX": x0,
                    "shearY": 0, "scaleY": -dy, "translateY": y0 - r0 * dy,
                },
                "crsCode": "EPSG:4326",
            },
        }
        block = ee.data.computePixels(req)
        parts.append(np.asarray(block["f"], dtype=np.uint8))
        print(f"  forest mask block {i + 1}/{n_tiles}: rows {r0}-{r1}")
    mask = np.vstack(parts)
    # sanity check: every loss pixel must be forest in 2000 (the loss raster was masked to forest2000)
    lost = arr > 0
    mismatch = int((lost & (mask == 0)).sum())
    print(f"  loss pixels outside forest mask: {mismatch:,} of {int(lost.sum()):,} (should be ~0)")
    return mask


# ----------------------------------------------------------------------------- 2. protected areas
def protected_areas(edo_geom, lgas, h, forest2000, recent_start: int, radd_any):
    wdpa = (
        ee.FeatureCollection(WDPA_ID)
        .filter(ee.Filter.eq("ISO3", "NGA"))
        .filterBounds(edo_geom)
        .filter(ee.Filter.neq("STATUS", "Proposed"))
    )
    # clip to Edo so that reserves crossing the state line are only counted inside Edo
    wdpa = wdpa.map(lambda f: f.intersection(edo_geom, ee.ErrorMargin(30)))

    lossyear = h.select("lossyear")
    area = ee.Image.pixelArea().divide(1e4)
    stack = ee.Image.cat([
        area.updateMask(forest2000).rename("forest2000_ha"),
        area.updateMask(forest2000.And(lossyear.gt(0))).rename("loss_total_ha"),
        area.updateMask(forest2000.And(lossyear.gte(recent_start - 2000))).rename("loss_recent_ha"),
        area.updateMask(forest2000.And(lossyear.gte(2022 - 2000))).rename("loss_2022_25_ha"),
        area.rename("area_ha"),
    ])
    if radd_any is not None:
        stack = stack.addBands(area.updateMask(radd_any).rename("radd_recent_ha"))
    stats = stack.reduceRegions(collection=wdpa, reducer=ee.Reducer.sum(), scale=30, tileScale=8)
    stats = stats.map(lambda f: f.simplify(60))
    keep = ["NAME", "DESIG_ENG", "IUCN_CAT", "STATUS_YR", "WDPAID", "forest2000_ha", "loss_total_ha",
            "loss_recent_ha", "loss_2022_25_ha", "area_ha"] + (["radd_recent_ha"] if radd_any is not None else [])
    geo = stats.select(keep).getInfo()

    feats = []
    for f in geo["features"]:
        p = f["properties"]
        if (p.get("area_ha") or 0) < 50:  # slivers from boundary mismatch
            continue
        f2000 = p.get("forest2000_ha") or 0.0
        p["forest2025_ha"] = round(f2000 - (p.get("loss_total_ha") or 0.0), 1)
        p["loss_pct"] = round(100 * (p.get("loss_total_ha") or 0) / f2000, 1) if f2000 else None
        p["loss_recent_pct"] = round(100 * (p.get("loss_recent_ha") or 0) / f2000, 1) if f2000 else None
        for k in list(p):
            if isinstance(p[k], float):
                p[k] = round(p[k], 1)
        f.pop("id", None)
        feats.append(f)
    return {"type": "FeatureCollection", "features": feats}


# ----------------------------------------------------------------------------- 3. RADD alerts
def radd_latest():
    col = (ee.ImageCollection(RADD_ID)
           .filter(ee.Filter.stringContains("layer", "alert"))
           .filter(ee.Filter.eq("geography", "africa")))
    return ee.Image(col.sort("system:time_end", False).first())


def yydoy_to_date(code: int) -> date:
    yy, doy = divmod(int(code), 1000)
    return date(2000 + yy, 1, 1) + timedelta(days=doy - 1)


def date_to_yydoy(d: date) -> int:
    return (d.year - 2000) * 1000 + d.timetuple().tm_yday


def radd_recent_points(latest, edo_geom, days: int):
    alert, adate = latest.select("Alert"), latest.select("Date")
    newest = int(adate.updateMask(alert.gte(2)).reduceRegion(
        ee.Reducer.max(), edo_geom, 30, maxPixels=1e10, tileScale=8).get("Date").getInfo() or 0)
    if newest == 0:
        return None, None, None
    newest_d = yydoy_to_date(newest)
    since_d = newest_d - timedelta(days=days)
    since = date_to_yydoy(since_d)
    recent = alert.gte(2).And(adate.gte(since)).clip(edo_geom)

    area = ee.Image.pixelArea().divide(1e4)
    # Two steps: vectorise connected alert patches, then summarise area / latest date / confidence per patch
    patches = recent.selfMask().reduceToVectors(
        geometry=edo_geom, scale=30, geometryType="polygon", eightConnected=True,
        labelProperty="alert", maxPixels=1e10, tileScale=8,
    )
    summary = ee.Image.cat([area.rename("area_ha"), adate.rename("date_max"), alert.rename("conf_max")])
    patches = summary.reduceRegions(
        collection=patches,
        reducer=ee.Reducer.sum().forEach(["area_ha"]).combine(
            ee.Reducer.max().forEach(["date_max", "conf_max"]), sharedInputs=False),
        scale=30, tileScale=8,
    )
    pts = patches.map(lambda f: ee.Feature(f.geometry().centroid(10), f.toDictionary(["area_ha", "date_max", "conf_max"])))
    geo = pts.getInfo()
    for f in geo["features"]:
        p = f["properties"]
        d = int(p.pop("date_max", 0) or 0)
        p["date"] = yydoy_to_date(d).isoformat() if d else None
        p["confidence"] = "high" if int(p.pop("conf_max", 2) or 2) == 3 else "low"
        p["area_ha"] = round(float(p.get("area_ha") or 0), 2)
        f.pop("id", None)
    return geo, newest_d, since_d


# ----------------------------------------------------------------------------- main
def main():
    a = parse_args()
    out = Path(a.out)
    out.mkdir(exist_ok=True)
    init_ee(a.project)
    state, lgas = get_edo()
    edo = state.geometry()
    h, forest2000 = hansen_layers(a.tree_cover)

    print("1/3 Forest-2000 mask on the loss-raster grid ...")
    mask = download_forest_mask(forest2000, out / "edo_hansen_lossyear.tif", a.tiles)
    np.save(out / "forest2000_mask.npy", mask)
    print(f"  forest pixels: {int(mask.sum()):,}")

    print("2/3 RADD recent alerts ...")
    latest = radd_latest()
    radd_geo, newest_d, since_d = radd_recent_points(latest, edo, a.alert_days)
    radd_any = None
    if radd_geo is not None:
        (out / "radd_recent_alerts.geojson").write_text(json.dumps(radd_geo))
        n = len(radd_geo["features"])
        ha = sum(f["properties"]["area_ha"] for f in radd_geo["features"])
        print(f"  {n:,} alert patches, {ha:,.1f} ha, {since_d} to {newest_d}")
        adate = latest.select("Date")
        radd_any = latest.select("Alert").gte(2).And(adate.gte(date_to_yydoy(since_d)))
    else:
        print("  [warn] no RADD alerts over Edo")

    print("3/3 Protected areas (WDPA) ...")
    pa = protected_areas(edo, lgas, h, forest2000, a.recent_start, radd_any)
    (out / "protected_areas.geojson").write_text(json.dumps(pa))
    df = pd.DataFrame([f["properties"] for f in pa["features"]])
    if not df.empty:
        df = df.sort_values("loss_recent_ha", ascending=False)
    df.to_csv(out / "protected_area_stats.csv", index=False)
    print(df[["NAME", "DESIG_ENG", "forest2000_ha", "loss_total_ha", "loss_recent_ha", "loss_pct"]]
          .head(15).to_string(index=False) if not df.empty else "  no protected areas found")

    meta = {
        "run_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "hansen_asset": HANSEN_ID, "wdpa_asset": WDPA_ID, "radd_asset": RADD_ID,
        "radd_window": [str(since_d), str(newest_d)] if radd_geo else None,
        "parameters": {k: v for k, v in vars(a).items() if k != "project"},
    }
    (out / "story_layers_metadata.json").write_text(json.dumps(meta, indent=2))
    print("Done.")


if __name__ == "__main__":
    main()
