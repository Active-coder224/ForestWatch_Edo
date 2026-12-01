#!/usr/bin/env python3
"""
Re-run ONLY the hotspot grid export (lighter version that avoids the 'out of memory' error).

Put this file in the same folder as edo_forest_analysis.py, then run:
    python export_hotspot_grid.py --project YOUR_PROJECT_ID

Result: a GeoJSON called edo_hotspot_grid_v2 in your Google Drive folder ForestWatch_Edo.
Download it and save it as  data/hotspot_grid.geojson  (the dashboard reads that name).
"""
import argparse

import ee

from edo_forest_analysis import get_edo, hansen_layers, init_ee, make_grid, start_table_export


def main() -> None:
    p = argparse.ArgumentParser(description="Export the Edo hotspot grid only")
    p.add_argument("--project", required=True)
    p.add_argument("--recent-start", type=int, default=2018, help="First year counted as recent loss")
    p.add_argument("--tree-cover", type=int, default=30)
    p.add_argument("--grid-deg", type=float, default=0.02, help="Cell size in degrees (use 0.03 if it still fails)")
    a = p.parse_args()

    init_ee(a.project)
    state, lgas = get_edo()

    # 1. A simplified outline is enough to select grid cells (the full outline is heavy)
    edo_simple = state.geometry().simplify(maxError=1000)

    # 2. Rasterised "inside Edo" mask (cheap) so loss outside the state is not counted
    inside = ee.Image(0).byte().paint(lgas, 1).eq(1)

    h, forest2000 = hansen_layers(a.tree_cover)
    lossyear = h.select("lossyear")
    recent_loss = (
        lossyear.gte(a.recent_start - 2000).And(lossyear.gt(0)).And(forest2000).And(inside)
    )
    loss_ha = ee.Image.pixelArea().divide(1e4).updateMask(recent_loss).rename("loss_ha")

    grid = make_grid(edo_simple, a.grid_deg)
    stats = loss_ha.reduceRegions(
        collection=grid,
        reducer=ee.Reducer.sum().setOutputs(["loss_ha"]),
        scale=30,
        tileScale=16,
    )
    stats = stats.filter(ee.Filter.gt("loss_ha", 0)).select(["loss_ha", "cx", "cy"])

    start_table_export(stats, "edo_hotspot_grid_v2")
    print("Export started. Watch it in the Earth Engine Tasks tab (code.earthengine.google.com).")


if __name__ == "__main__":
    main()