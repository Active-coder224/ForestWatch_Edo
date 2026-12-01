#!/usr/bin/env python3
"""
ForestWatch Edo - Earth Engine analysis pipeline
================================================
Wale Lab Climate & Sustainability Innovation Hackathon 2026
Challenge: ForestWatch Nigeria - early detection of forest-cover loss using satellite data

What this script does (Edo State, Nigeria)
  1. Historical loss   : Hansen Global Forest Change -> loss per LGA per year (2001-2025)
  2. Recent change     : Sentinel-2 (Cloud Score+) dry-season composites, baseline vs recent,
                         dNBR / NDVI change inside the forest baseline
  3. Early detection   : RADD radar alerts (Sentinel-1) summarised per LGA
  4. Hotspots          : loss per ~2 km grid cell (exported to Drive for QGIS)
  5. Validation        : stratified random sample points to label in Google Earth
  6. Local outputs     : CSV + GeoJSON that the Streamlit app reads (./data)

Run
  pip install earthengine-api pandas
  earthengine authenticate            # once
  python edo_forest_analysis.py --project YOUR_GCP_PROJECT_ID
  python edo_forest_analysis.py --project YOUR_GCP_PROJECT_ID --export   # also start Drive exports

Notes / known limitations (state these in your report)
  * Hansen "tree cover loss" is not the same as deforestation: it includes plantation harvest and
    fire. Say so, and validate (step 5).
  * RADD covers PRIMARY humid tropical forest only, so alert counts in Edo will be modest.
  * FAO GAUL 2015 boundaries are used for LGAs. Swap in your preferred LGA layer if you have one.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import ee
import pandas as pd

# --------------------------------------------------------------------------------------
# Constants
# --------------------------------------------------------------------------------------
HANSEN_ID = "UMD/hansen/global_forest_change_2025_v1_13"  # data through 2025 (2011-2025 use an updated method)
S2_ID = "COPERNICUS/S2_SR_HARMONIZED"
CSP_ID = "GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED"
RADD_ID = "projects/radar-wur/raddalert/v1"
GAUL1 = "FAO/GAUL/2015/level1"
GAUL2 = "FAO/GAUL/2015/level2"
STATE_NAME = "Edo"
LGA_FIELD = "ADM2_NAME"
EXPECTED_LGAS = 18
DRIVE_FOLDER = "ForestWatch_Edo"


# --------------------------------------------------------------------------------------
# Setup helpers
# --------------------------------------------------------------------------------------
def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="ForestWatch Edo - Earth Engine pipeline")
    p.add_argument("--project", required=True, help="Google Cloud project ID registered for Earth Engine")
    p.add_argument("--out", default="data", help="Local output folder (read by the Streamlit app)")
    p.add_argument("--tree-cover", type=int, default=30, help="Min %% canopy cover in 2000 to count as forest")
    p.add_argument("--recent-start", type=int, default=2018, help="First year counted as 'recent' loss")
    p.add_argument("--base-start", default="2019-11-01", help="Baseline composite start (dry season)")
    p.add_argument("--base-end", default="2020-03-31", help="Baseline composite end")
    p.add_argument("--recent-start-date", default="2024-11-01", help="Recent composite start (dry season)")
    p.add_argument("--recent-end-date", default="2025-03-31", help="Recent composite end")
    p.add_argument("--dnbr", type=float, default=0.20, help="dNBR threshold for change")
    p.add_argument("--ndvi-forest", type=float, default=0.60, help="Baseline NDVI must exceed this (forest-like)")
    p.add_argument("--ndvi-loss", type=float, default=0.50, help="Recent NDVI must fall below this")
    p.add_argument("--cs-thresh", type=float, default=0.60, help="Cloud Score+ cs_cdf threshold (higher = stricter)")
    p.add_argument("--grid-deg", type=float, default=0.02, help="Hotspot grid cell size in degrees (~2.2 km)")
    p.add_argument("--s2-scale", type=int, default=30, help="Scale (m) for Sentinel-2 area stats and exports")
    p.add_argument("--n-samples", type=int, default=100, help="Validation points per class")
    p.add_argument("--skip-s2", action="store_true", help="Skip the Sentinel-2 step (debugging)")
    p.add_argument("--skip-radd", action="store_true", help="Skip the RADD step (debugging)")
    p.add_argument("--export", action="store_true", help="Start Earth Engine export tasks to Google Drive")
    return p.parse_args()


def init_ee(project: str) -> None:
    """Earth Engine now requires a Cloud project. Authenticate on first use."""
    try:
        ee.Initialize(project=project)
    except Exception as exc:
        msg = str(exc).lower()
        # Only re-authenticate for credential problems; a wrong project ID should fail with its real message
        if "credential" not in msg and "authenticate" not in msg and "token" not in msg:
            sys.exit(f"Earth Engine init failed for project '{project}': {exc}")
        ee.Authenticate()
        ee.Initialize(project=project)


def get_edo():
    """Return (state FeatureCollection, LGA FeatureCollection). Fails loudly with useful hints."""
    nigeria1 = ee.FeatureCollection(GAUL1).filter(ee.Filter.eq("ADM0_NAME", "Nigeria"))
    state = nigeria1.filter(ee.Filter.eq("ADM1_NAME", STATE_NAME))
    if state.size().getInfo() != 1:
        names = sorted(nigeria1.aggregate_array("ADM1_NAME").getInfo())
        sys.exit(f"Could not find state '{STATE_NAME}' in GAUL. Available names: {names}")

    lgas = (
        ee.FeatureCollection(GAUL2)
        .filter(ee.Filter.eq("ADM0_NAME", "Nigeria"))
        .filter(ee.Filter.eq("ADM1_NAME", STATE_NAME))
    )
    n = lgas.size().getInfo()
    if n == 0:
        sys.exit("No LGAs returned for Edo. Check the GAUL level-2 asset and field names.")
    if n != EXPECTED_LGAS:
        print(f"[warn] GAUL returned {n} LGAs for Edo (expected {EXPECTED_LGAS}). "
              "Check boundary vintage and mention it in your methods.")
    return state, lgas


def hansen_layers(tree_cover: int):
    """Hansen image and the year-2000 forest mask (canopy >= threshold, land only)."""
    h = ee.Image(HANSEN_ID)
    # Make sure "no loss" pixels (0) are not masked, otherwise they drop out of the statistics
    h = h.addBands(h.select("lossyear").unmask(0), overwrite=True)
    forest2000 = h.select("treecover2000").gte(tree_cover).And(h.select("datamask").eq(1))
    return h, forest2000


# --------------------------------------------------------------------------------------
# 1. Historical loss per LGA per year (Hansen)
# --------------------------------------------------------------------------------------
def hansen_loss_tables(lgas, h, forest2000, recent_start: int):
    area_ha = ee.Image.pixelArea().divide(1e4).rename("ha")
    img = area_ha.updateMask(forest2000).addBands(h.select("lossyear"))
    reducer = ee.Reducer.sum().group(groupField=1, groupName="lossyear")
    fc = img.reduceRegions(collection=lgas, reducer=reducer, scale=30, tileScale=4)
    info = fc.select([LGA_FIELD, "groups"], retainGeometry=False).getInfo()

    rows = []
    for f in info["features"]:
        p = f["properties"]
        for g in p.get("groups", []):
            rows.append({"lga": p[LGA_FIELD], "lossyear": int(g["lossyear"]), "ha": float(g["sum"])})
    if not rows:
        sys.exit("Hansen reduction returned no data. Check the Hansen asset ID and the region.")

    df = pd.DataFrame(rows)
    max_year_code = int(df["lossyear"].max())

    remaining = (df[df.lossyear == 0].groupby("lga")["ha"].sum().rename("forest_remaining_ha"))
    yearly = df[df.lossyear > 0].copy()
    yearly["year"] = 2000 + yearly["lossyear"]
    yearly = yearly.rename(columns={"ha": "loss_ha"})[["lga", "year", "loss_ha"]]

    # fill missing LGA-year combinations with 0 so charts are continuous
    all_lga = sorted(df["lga"].unique())
    years = list(range(2001, 2000 + max_year_code + 1))
    full = pd.MultiIndex.from_product([all_lga, years], names=["lga", "year"]).to_frame(index=False)
    yearly = full.merge(yearly, on=["lga", "year"], how="left").fillna({"loss_ha": 0.0})

    total = yearly.groupby("lga")["loss_ha"].sum().rename("loss_total_ha")
    recent = (yearly[yearly.year >= recent_start].groupby("lga")["loss_ha"].sum().rename("loss_recent_ha"))
    summary = pd.concat([remaining, total, recent], axis=1).fillna(0.0).reset_index()
    summary["forest_2000_ha"] = summary["forest_remaining_ha"] + summary["loss_total_ha"]
    summary["loss_pct"] = (100 * summary["loss_total_ha"] / summary["forest_2000_ha"].where(summary["forest_2000_ha"] > 0))
    summary["loss_pct"] = summary["loss_pct"].fillna(0.0)
    return yearly, summary


# --------------------------------------------------------------------------------------
# 2. Sentinel-2 change detection
# --------------------------------------------------------------------------------------
def s2_composite(region, start: str, end: str, cs_thresh: float):
    """Cloud Score+ masked median composite with NDVI / NBR. Pixels with < 2 clear obs are masked."""
    s2 = ee.ImageCollection(S2_ID).filterBounds(region).filterDate(start, end)
    csp = ee.ImageCollection(CSP_ID).filterBounds(region).filterDate(start, end)
    linked = s2.linkCollection(csp, ["cs_cdf"])

    def prep(img):
        img = ee.Image(img)
        clear = img.select("cs_cdf").gte(cs_thresh)
        sr = img.select(["B2", "B3", "B4", "B8", "B11", "B12"]).divide(10000)
        ndvi = sr.normalizedDifference(["B8", "B4"]).rename("NDVI")
        nbr = sr.normalizedDifference(["B8", "B12"]).rename("NBR")
        return sr.addBands([ndvi, nbr]).updateMask(clear)

    coll = linked.map(prep)
    n_obs = coll.select("NDVI").count().rename("n_obs")
    comp = coll.median().updateMask(n_obs.gte(2)).addBands(n_obs)
    return comp


def s2_change(edo_geom, h, forest2000, args):
    """Return (change image 1/masked, composites tuple)."""
    base = s2_composite(edo_geom, args.base_start, args.base_end, args.cs_thresh)
    rec = s2_composite(edo_geom, args.recent_start_date, args.recent_end_date, args.cs_thresh)

    # Forest baseline at the start of the baseline period: forest in 2000 and not already lost
    base_year_code = int(args.base_end[:4]) - 2000
    lossyear = h.select("lossyear")
    forest_base = forest2000.And(lossyear.eq(0).Or(lossyear.gt(base_year_code)))

    dnbr = base.select("NBR").subtract(rec.select("NBR")).rename("dNBR")
    change = (
        dnbr.gt(args.dnbr)
        .And(base.select("NDVI").gt(args.ndvi_forest))
        .And(rec.select("NDVI").lt(args.ndvi_loss))
        .And(forest_base)
        .selfMask()
        .rename("change")
    )
    # Remove speckle: keep patches of >= 10 connected pixels
    patch = change.connectedPixelCount(maxSize=25, eightConnected=True)
    change = change.updateMask(patch.gte(10)).clip(edo_geom)
    return change, forest_base, base, rec, dnbr


def area_by_lga_loop(build_mask, lgas, name: str, scale: int, tile_scale: int = 16, retries: int = 2) -> pd.DataFrame:
    """
    Area (ha) of a mask inside each LGA, ONE small request per LGA.
    A single request for the whole state times out for Sentinel-2, so we loop and retry.
    """
    names = sorted(lgas.aggregate_array(LGA_FIELD).getInfo())
    rows = []
    for i, lga in enumerate(names, 1):
        region = lgas.filter(ee.Filter.eq(LGA_FIELD, lga)).geometry()
        val = None
        for attempt in range(retries + 1):
            try:
                mask = build_mask(region)
                ha = ee.Image.pixelArea().divide(1e4).updateMask(mask).rename(name)
                res = ha.reduceRegion(
                    reducer=ee.Reducer.sum(), geometry=region, scale=scale,
                    maxPixels=1e13, tileScale=tile_scale,
                ).getInfo()
                val = float(res.get(name) or 0.0)
                break
            except Exception as exc:  # keep going, report at the end
                print(f"    [{i}/{len(names)}] {lga}: attempt {attempt + 1} failed ({str(exc)[:90]})")
                time.sleep(5)
        shown = "n/a (failed)" if val is None else f"{val:,.1f} ha"
        print(f"  [{i}/{len(names)}] {lga}: {shown}")
        rows.append({"lga": lga, name: val})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------------------
# 3. RADD alerts (early detection)
# --------------------------------------------------------------------------------------
def radd_masks(since_year: int):
    """
    Latest cumulative RADD alert image for Africa.
    Encoding (verify on the catalog page before final submission):
      Alert: 2 = low-confidence, 3 = high-confidence (confirmed)
      Date : YYDDD (e.g. 24123 = day 123 of 2024)
    """
    col = (
        ee.ImageCollection(RADD_ID)
        .filter(ee.Filter.stringContains("layer", "alert"))  # filterMetadata() is deprecated
        .filter(ee.Filter.eq("geography", "africa"))
    )
    if col.size().getInfo() == 0:
        return None, None
    latest = ee.Image(col.sort("system:time_end", False).first())
    alert, date = latest.select("Alert"), latest.select("Date")
    since_code = (since_year - 2000) * 1000
    recent = date.gte(since_code)
    return alert.gte(2).And(recent), alert.eq(3).And(recent)


# --------------------------------------------------------------------------------------
# 4. Hotspot grid
# --------------------------------------------------------------------------------------
def make_grid(edo_geom, step: float):
    ring = edo_geom.bounds().getInfo()["coordinates"][0]
    xs = [c[0] for c in ring]
    ys = [c[1] for c in ring]
    xmin, xmax, ymin, ymax = min(xs), max(xs), min(ys), max(ys)
    nx, ny = math.ceil((xmax - xmin) / step), math.ceil((ymax - ymin) / step)
    x_list = ee.List.sequence(xmin, xmin + (nx - 1) * step, step)
    y_list = ee.List.sequence(ymin, ymin + (ny - 1) * step, step)

    def col(x):
        x = ee.Number(x)
        return y_list.map(
            lambda y: ee.Feature(
                ee.Geometry.Rectangle([x, ee.Number(y), x.add(step), ee.Number(y).add(step)], None, False)
            ).set({"cx": x.add(step / 2), "cy": ee.Number(y).add(step / 2)})
        )

    cells = ee.FeatureCollection(x_list.map(col).flatten())
    return cells.filterBounds(edo_geom)


def hotspot_grid(edo_geom, h, forest2000, recent_start: int, step: float):
    grid = make_grid(edo_geom, step)
    recent_loss = (
        h.select("lossyear").gte(recent_start - 2000).And(h.select("lossyear").gt(0)).And(forest2000)
    )
    ha = ee.Image.pixelArea().divide(1e4).updateMask(recent_loss).rename("loss_ha")
    out = ha.reduceRegions(
        collection=grid, reducer=ee.Reducer.sum().setOutputs(["loss_ha"]), scale=30, tileScale=8
    )
    return out.filter(ee.Filter.gt("loss_ha", 0))


# --------------------------------------------------------------------------------------
# 5. Exports and validation sample
# --------------------------------------------------------------------------------------
def start_image_export(img, name, region, scale):
    task = ee.batch.Export.image.toDrive(
        image=img, description=name, folder=DRIVE_FOLDER, fileNamePrefix=name,
        region=region, scale=scale, crs="EPSG:4326", maxPixels=1e10, fileFormat="GeoTIFF",
    )
    task.start()
    print(f"  started export: {name}")


def start_table_export(fc, name, fmt="GeoJSON"):
    task = ee.batch.Export.table.toDrive(
        collection=fc, description=name, folder=DRIVE_FOLDER, fileNamePrefix=name, fileFormat=fmt,
    )
    task.start()
    print(f"  started export: {name}")


def validation_points(change, forest_base, dnbr, edo_geom, n_per_class: int, scale: int):
    """Stratified random sample: mapped change (1) vs mapped stable forest (0), inside forest baseline.

    Only pixels with valid Sentinel-2 data in BOTH composites are sampled. Without this, cloud-gap
    pixels (no observation) would be unmasked to 0 and wrongly sampled as 'stable forest'.
    """
    valid = dnbr.mask().reduce(ee.Reducer.min()).gt(0)
    cls = (
        change.unmask(0).toByte().rename("map_class")
        .updateMask(forest_base).updateMask(valid).clip(edo_geom)
    )
    return cls.stratifiedSample(
        numPoints=0, classBand="map_class", region=edo_geom, scale=scale,
        classValues=[1, 0], classPoints=[n_per_class, n_per_class], seed=42, geometries=True,
    )


# --------------------------------------------------------------------------------------
# Local GeoJSON for the dashboard
# --------------------------------------------------------------------------------------
def write_lga_geojson(lgas, summary: pd.DataFrame, path: Path) -> None:
    simple = lgas.map(lambda f: ee.Feature(f).simplify(100)).select([LGA_FIELD])
    geo = simple.getInfo()
    lookup = summary.set_index("lga").to_dict(orient="index")
    for feat in geo["features"]:
        name = feat["properties"][LGA_FIELD]
        props = {"lga": name}
        for k, v in lookup.get(name, {}).items():
            props[k] = None if pd.isna(v) else round(float(v), 3)
        feat["properties"] = props
        feat.pop("id", None)
    path.write_text(json.dumps(geo))


# --------------------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------------------
def main() -> None:
    args = parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    print("Initialising Earth Engine ...")
    init_ee(args.project)

    print("Loading Edo State and LGA boundaries ...")
    state, lgas = get_edo()
    edo_geom = state.geometry()

    h, forest2000 = hansen_layers(args.tree_cover)

    print("1/5 Hansen loss per LGA per year ...")
    yearly, summary = hansen_loss_tables(lgas, h, forest2000, args.recent_start)
    yearly.to_csv(out / "loss_by_year.csv", index=False)

    change = forest_base = None
    if not args.skip_s2:
        print("2/5 Sentinel-2 change detection (this can take a few minutes) ...")
        s2_df = area_by_lga_loop(
            lambda region: s2_change(region, h, forest2000, args)[0], lgas, "s2_change_ha", args.s2_scale
        )
        summary = summary.merge(s2_df, on="lga", how="left")
        # Whole-state layers are only used for the Drive exports (lazy: nothing is computed here)
        change, forest_base, base, rec, dnbr = s2_change(edo_geom, h, forest2000, args)

    if not args.skip_radd:
        print("3/5 RADD alerts ...")
        any_alert, conf_alert = radd_masks(args.recent_start)
        if any_alert is None:
            print("  [warn] No RADD images found - skipping alerts.")
        else:
            a_df = area_by_lga_loop(lambda region: any_alert, lgas, "radd_alert_ha", 10)
            c_df = area_by_lga_loop(lambda region: conf_alert, lgas, "radd_confirmed_ha", 10)
            summary = summary.merge(a_df, on="lga", how="left").merge(c_df, on="lga", how="left")

    summary = summary.sort_values("loss_total_ha", ascending=False).reset_index(drop=True)
    summary.to_csv(out / "lga_summary.csv", index=False)

    print("4/5 Writing LGA GeoJSON for the dashboard ...")
    write_lga_geojson(lgas, summary, out / "lga_summary.geojson")

    meta = {
        "run_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "hansen_asset": HANSEN_ID,
        "parameters": {k: v for k, v in vars(args).items() if k != "project"},
    }
    (out / "run_metadata.json").write_text(json.dumps(meta, indent=2))

    if args.export:
        print("5/5 Starting Drive exports (monitor them in the Earth Engine Tasks tab) ...")
        grid = hotspot_grid(edo_geom, h, forest2000, args.recent_start, args.grid_deg)
        start_table_export(grid, "edo_hotspot_grid")
        start_image_export(
            h.select("lossyear").updateMask(forest2000).unmask(0).toByte().clip(edo_geom),
            "edo_hansen_lossyear", edo_geom.bounds(), 30,
        )
        if change is not None:
            start_image_export(change.unmask(0).toByte(), "edo_s2_change", edo_geom.bounds(), args.s2_scale)
            start_table_export(
                validation_points(change, forest_base, dnbr, edo_geom, args.n_samples, args.s2_scale),
                "edo_validation_points", fmt="CSV",
            )
            start_image_export(
                base.select(["B4", "B3", "B2"]).multiply(10000).toInt16().clip(edo_geom),
                "edo_s2_baseline_rgb", edo_geom.bounds(), args.s2_scale,
            )
            start_image_export(
                rec.select(["B4", "B3", "B2"]).multiply(10000).toInt16().clip(edo_geom),
                "edo_s2_recent_rgb", edo_geom.bounds(), args.s2_scale,
            )
        print("  When the tasks finish, download edo_hotspot_grid.geojson into ./data as hotspot_grid.geojson.")
    else:
        print("5/5 Exports skipped (use --export to start the Drive tasks).")

    print(f"\nDone. Local outputs written to: {out.resolve()}")
    print(summary.head(8).round(1).to_string(index=False))


if __name__ == "__main__":
    main()