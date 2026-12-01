#!/usr/bin/env python3
"""
ForestWatch Edo - accuracy assessment of the Sentinel-2 change map
==================================================================
Step A (once): build the labelling layer from the Earth Engine sample
    python accuracy_assessment.py --prepare
    -> validation/edo_validation_points.geojson  (open in QGIS, field ref_class is empty)

Step B: label every point in QGIS (the project has a 'Validation' group with before/after imagery
    and a form). ref_class: 1 = forest loss happened between the two dates, 0 = no loss, 9 = cannot tell.
    Save edits.

Step C: compute the statistics
    python accuracy_assessment.py
    -> validation/accuracy_report.json + printed report

Method: Olofsson et al. (2014) "Good practices for estimating area and assessing accuracy of land
change", Remote Sensing of Environment 148: 42-57. Stratified estimators with the mapped classes as
strata: overall / user's / producer's accuracy with 95 % confidence intervals and an
error-adjusted estimate of the loss area. Points labelled 9 are excluded and reported.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

D = Path("data")
V = Path("validation")
POINTS = V / "edo_validation_points.geojson"


def prepare():
    V.mkdir(exist_ok=True)
    if POINTS.exists():
        raise SystemExit(f"{POINTS} already exists - delete it first if you really want to start over.")
    df = pd.read_csv(D / "edo_validation_points.csv")
    feats = []
    for i, r in enumerate(df.itertuples(index=False), 1):
        g = json.loads(r[2]) if isinstance(r[2], str) else json.loads(getattr(r, "_2"))
        feats.append({
            "type": "Feature",
            "properties": {"point_id": i, "map_class": int(r.map_class), "ref_class": None,
                           "confidence": None, "notes": None, "interpreter": None},
            "geometry": {"type": "Point", "coordinates": g["coordinates"]},
        })
    rng = np.random.default_rng(7)  # shuffle so the interpreter cannot guess the mapped class from the order
    rng.shuffle(feats)
    for k, f in enumerate(feats, 1):
        f["properties"]["point_id"] = k
    POINTS.write_text(json.dumps({"type": "FeatureCollection", "features": feats}))
    print(f"Wrote {POINTS} with {len(feats)} points. Label ref_class in QGIS (map_class is hidden in the form).")


def strata_areas() -> dict:
    """Mapped area (ha) of each stratum: 1 = mapped change, 0 = mapped stable forest (baseline forest)."""
    s = pd.read_csv(D / "lga_summary.csv")
    change_ha = float(s["s2_change_ha"].sum())
    meta = json.loads((D / "run_metadata.json").read_text())
    base_code = int(meta["parameters"]["base_end"][:4]) - 2000
    from make_hotspot_grid_local import M_PER_DEG, read_geotiff
    loss, x0, y0, dx, dy = read_geotiff(D / "edo_hansen_lossyear.tif")
    forest = np.load(D / "forest2000_mask.npy").astype(bool)
    inside = loss >= 0  # raster already clipped to Edo; forest mask is not, so use the loss raster footprint
    lat = y0 - (np.arange(loss.shape[0]) + 0.5) * dy
    row_ha = (dx * M_PER_DEG * np.cos(np.radians(lat))) * (dy * M_PER_DEG) / 1e4
    forest_base = forest & inside & ~((loss > 0) & (loss <= base_code))
    base_ha = float((forest_base * row_ha[:, None]).sum())
    return {1: change_ha, 0: max(base_ha - change_ha, 0.0)}


def assess():
    geo = json.loads(POINTS.read_text())
    df = pd.DataFrame([f["properties"] for f in geo["features"]])
    n_all = len(df)
    lab = df[df["ref_class"].isin([0, 1])].copy()
    n_unsure = int((df["ref_class"] == 9).sum())
    n_todo = int(df["ref_class"].isna().sum())
    if len(lab) < 20:
        raise SystemExit(f"Only {len(lab)} usable labels so far ({n_todo} unlabelled). Label more points first.")
    if n_todo:
        print(f"[note] {n_todo} points still unlabelled - results are provisional.")

    A = strata_areas()
    total = A[0] + A[1]
    W = {h: A[h] / total for h in (0, 1)}
    classes = [1, 0]  # 1 = loss, 0 = no loss

    # sample counts n_hk (rows = map stratum h, cols = reference k)
    n = {h: {k: int(((lab.map_class == h) & (lab.ref_class == k)).sum()) for k in classes} for h in classes}
    nh = {h: sum(n[h].values()) for h in classes}
    # estimated area proportions p_hk = W_h * n_hk / n_h
    p = {h: {k: (W[h] * n[h][k] / nh[h]) if nh[h] else 0.0 for k in classes} for h in classes}

    oa = sum(p[h][h] for h in classes)
    ua = {h: n[h][h] / nh[h] if nh[h] else float("nan") for h in classes}
    p_k = {k: sum(p[h][k] for h in classes) for k in classes}
    pa = {k: p[k][k] / p_k[k] if p_k[k] else float("nan") for k in classes}

    # variances (Olofsson 2014, eq. 5, 6, 7, 10)
    v_oa = sum(W[h] ** 2 * ua[h] * (1 - ua[h]) / (nh[h] - 1) for h in classes if nh[h] > 1)
    v_ua = {h: ua[h] * (1 - ua[h]) / (nh[h] - 1) if nh[h] > 1 else float("nan") for h in classes}
    k = 1  # loss class
    Nj = {h: A[h] / 1.0 for h in classes}  # areas used as population weights (ha)
    Nk_hat = sum(Nj[h] * n[h][k] / nh[h] for h in classes if nh[h])
    term1 = (Nj[k] ** 2) * (1 - pa[k]) ** 2 * ua[k] * (1 - ua[k]) / (nh[k] - 1) if nh[k] > 1 else 0
    term2 = pa[k] ** 2 * sum(
        Nj[h] ** 2 * (n[h][k] / nh[h]) * (1 - n[h][k] / nh[h]) / (nh[h] - 1) for h in classes if h != k and nh[h] > 1)
    v_pa = (1 / Nk_hat ** 2) * (term1 + term2) if Nk_hat else float("nan")
    se_pk = math.sqrt(sum(W[h] ** 2 * (n[h][k] / nh[h]) * (1 - n[h][k] / nh[h]) / (nh[h] - 1)
                          for h in classes if nh[h] > 1))
    area_loss = p_k[k] * total
    ci = lambda v: 1.96 * math.sqrt(v) if v == v and v >= 0 else float("nan")  # noqa: E731

    report = {
        "points_total": n_all, "points_used": int(len(lab)), "points_unsure": n_unsure, "points_unlabelled": n_todo,
        "strata_area_ha": {"mapped_loss": A[1], "mapped_stable_forest": A[0]},
        "confusion_counts": {"map_loss": n[1], "map_no_loss": n[0]},
        "overall_accuracy": oa, "overall_accuracy_ci95": ci(v_oa),
        "users_accuracy_loss": ua[1], "users_accuracy_loss_ci95": ci(v_ua[1]),
        "users_accuracy_no_loss": ua[0], "users_accuracy_no_loss_ci95": ci(v_ua[0]),
        "producers_accuracy_loss": pa[1], "producers_accuracy_loss_ci95": ci(v_pa),
        "producers_accuracy_no_loss": pa[0],
        "mapped_loss_area_ha": A[1],
        "estimated_loss_area_ha": area_loss, "estimated_loss_area_ci95_ha": 1.96 * se_pk * total,
        "method": "Olofsson et al. 2014, stratified estimators, mapped classes as strata",
    }
    V.mkdir(exist_ok=True)
    (V / "accuracy_report.json").write_text(json.dumps(report, indent=2))

    print("\n=== Accuracy assessment: Sentinel-2 change map ===")
    print(f"Labelled points used: {len(lab)} of {n_all} (unsure: {n_unsure}, unlabelled: {n_todo})")
    print(f"                 ref loss  ref no-loss")
    print(f"  map loss       {n[1][1]:8d}  {n[1][0]:11d}")
    print(f"  map no-loss    {n[0][1]:8d}  {n[0][0]:11d}")
    print(f"Overall accuracy        : {100 * oa:5.1f}% ± {100 * ci(v_oa):.1f}")
    print(f"User's accuracy (loss)  : {100 * ua[1]:5.1f}% ± {100 * ci(v_ua[1]):.1f}   (how often a mapped alert is real)")
    print(f"Producer's acc. (loss)  : {100 * pa[1]:5.1f}% ± {100 * ci(v_pa):.1f}   (how much real loss we catch)")
    print(f"Mapped loss area        : {A[1]:,.0f} ha")
    print(f"Error-adjusted estimate : {area_loss:,.0f} ± {1.96 * se_pk * total:,.0f} ha (95% CI)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prepare", action="store_true", help="Create the labelling layer from the EE sample")
    args = ap.parse_args()
    prepare() if args.prepare else assess()
