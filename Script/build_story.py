#!/usr/bin/env python3
"""
Build the data package for the ForestWatch Edo web story map (story/index.html).

Run order
  1. edo_forest_analysis.py   (Earth Engine)      -> data/*.csv, *.geojson, *.tif
  2. edo_story_layers.py      (Earth Engine)      -> forest mask, protected areas, RADD alerts
  3. edo_hotspot_trends.py    (local)             -> hotspot_cells.geojson, trends, forest status
  4. fetch_context_osm.py     (OpenStreetMap)     -> towns, roads
  5. render_story_images.py   (inside QGIS)       -> story/img_src/*.png
  6. build_story.py           (this script)       -> story/data/*.json, story/img/*
  7. (optional) accuracy_assessment.py after labelling -> validation/accuracy_report.json, then re-run 6

Everything the page needs is written next to it, so the folder can be hosted as-is
(GitHub Pages, Netlify, any static server) or published as a single artifact.
"""
from __future__ import annotations

import csv
import json
import math
from collections import defaultdict
from pathlib import Path

from PIL import Image

D = Path("data")
S = Path("story")
SRC = S / "img_src"
IMG = S / "img"
OUT = S / "data"
REPO = ""
TREND_CODE = {"New": 0, "Intensifying": 1, "Persistent": 2, "Diminishing": 3, "Low / no loss": 4}


def rjson(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def wjson(name, obj):
    path = OUT / name
    path.write_text(json.dumps(obj, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
    print(f"  {path}  {path.stat().st_size / 1024:,.0f} KB")


# ----------------------------------------------------------------------------- geometry helpers
def rnd(coords, nd=4):
    if isinstance(coords[0], (int, float)):
        return [round(coords[0], nd), round(coords[1], nd)]
    return [rnd(c, nd) for c in coords]


def thin_line(pts, tol=0.0008):
    """Drop vertices closer than tol degrees (~90 m) to the previous kept one."""
    out = [pts[0]]
    for p in pts[1:-1]:
        if abs(p[0] - out[-1][0]) + abs(p[1] - out[-1][1]) >= tol:
            out.append(p)
    out.append(pts[-1])
    return out


def thin_geom(g, tol=0.0008):
    t = g["type"]
    if t == "Polygon":
        return {"type": t, "coordinates": [rnd(thin_line(r, tol)) for r in g["coordinates"]]}
    if t == "MultiPolygon":
        return {"type": t, "coordinates": [[rnd(thin_line(r, tol)) for r in poly] for poly in g["coordinates"]]}
    if t == "LineString":
        return {"type": t, "coordinates": rnd(thin_line(g["coordinates"], tol))}
    if t == "GeometryCollection":
        polys = [gg for gg in g["geometries"] if gg["type"] in ("Polygon", "MultiPolygon")]
        mp = []
        for gg in polys:
            mp += [gg["coordinates"]] if gg["type"] == "Polygon" else gg["coordinates"]
        return thin_geom({"type": "MultiPolygon", "coordinates": mp}, tol)
    return g


def rings_of(g):
    if g["type"] == "Polygon":
        return [g["coordinates"]]
    if g["type"] == "MultiPolygon":
        return g["coordinates"]
    return []


def point_in_poly(x, y, polys):
    for poly in polys:
        inside = False
        for k, ring in enumerate(poly):
            hit = False
            n = len(ring)
            j = n - 1
            for i in range(n):
                xi, yi = ring[i]
                xj, yj = ring[j]
                if (yi > y) != (yj > y) and x < (xj - xi) * (y - yi) / (yj - yi) + xi:
                    hit = not hit
                j = i
            if k == 0:
                inside = hit
            elif hit:
                inside = False
        if inside:
            return True
    return False


# ----------------------------------------------------------------------------- images
def build_images():
    IMG.mkdir(parents=True, exist_ok=True)
    meta = rjson(SRC / "images.json")
    out = {}
    for key, m in meta.items():
        im = Image.open(SRC / m["file"])
        if key in ("basemap_light", "zoom_2020", "zoom_2025"):
            name = f"{key}.jpg"
            im.convert("RGB").save(IMG / name, "JPEG", quality=84, optimize=True, progressive=True)
        else:
            name = f"{key}.webp"
            q = 80 if key.startswith("s2_") else 90
            im.save(IMG / name, "WEBP", quality=q, method=6, lossless=(key in ("forest_status", "zoom_change")))
        size = (IMG / name).stat().st_size / 1e6
        out[key] = {"src": f"img/{name}", "bounds": m["bounds"], "w": m["width"], "h": m["height"]}
        print(f"  img/{name}: {size:.1f} MB")
    return out


# ----------------------------------------------------------------------------- main
def main():
    OUT.mkdir(parents=True, exist_ok=True)
    print("Images ...")
    images = build_images()

    print("Vector data ...")
    lga_geo = rjson(D / "lga_summary.geojson")
    trends = {r["lga"]: r for r in csv.DictReader(open(D / "lga_trends.csv", encoding="utf-8"))}
    lga_polys = []
    for f in lga_geo["features"]:
        p = f["properties"]
        t = trends.get(p["lga"], {})
        for k in ("forest2025_ha", "loss_2018_21_ha", "loss_2022_25_ha", "forest_remaining_pct", "change_late_vs_early_pct"):
            p[k] = round(float(t[k]), 1) if t.get(k) not in (None, "") else None
        for k in list(p):
            if isinstance(p[k], float):
                p[k] = round(p[k], 1)
        f["geometry"] = thin_geom(f["geometry"], 0.0004)
        lga_polys.append((p["lga"], rings_of(f["geometry"])))
    wjson("lga.geojson", lga_geo)

    pa_geo = rjson(D / "protected_areas.geojson")
    pa_polys = []
    for f in pa_geo["features"]:
        p = f["properties"]
        p["NAME"] = " ".join(p["NAME"].split())
        f["geometry"] = thin_geom(f["geometry"], 0.0004)
        pa_polys.append((f"{p['NAME']} {p['DESIG_ENG']}", rings_of(f["geometry"])))
    wjson("protected_areas.geojson", pa_geo)

    # cells -> compact rows
    cells = rjson(D / "hotspot_cells.geojson")["features"]
    lga_names = [n for n, _ in lga_polys]
    pa_names = sorted({n for n, _ in pa_polys})
    rows = []
    for f in cells:
        p = f["properties"]
        x, y = p["cx"], p["cy"]
        li = next((i for i, (_, pp) in enumerate(lga_polys) if point_in_poly(x, y, pp)), -1)
        pi = next((pa_names.index(n) for n, pp in pa_polys if point_in_poly(x, y, pp)), -1)
        rows.append([x, y, p["forest2000_ha"], p["forest2025_ha"], p["loss_2018_21_ha"], p["loss_2022_25_ha"],
                     p["intensity_pct"], p["gi_z"], TREND_CODE[p["trend"]], p["priority"], li, pi])
    wjson("cells.json", {
        "step": 0.02,
        "fields": ["cx", "cy", "forest2000_ha", "forest2025_ha", "loss_2018_21_ha", "loss_2022_25_ha",
                   "intensity_pct", "gi_z", "trend", "priority", "lga", "pa"],
        "trend_names": list(TREND_CODE), "lga_names": lga_names, "pa_names": pa_names, "rows": rows,
    })

    # field-check list: top priority-1 cells by recent loss
    p1 = sorted([r for r in rows if r[9] == 1], key=lambda r: -(r[4] + r[5]))[:12]
    checklist = [{
        "rank": i + 1, "lat": r[1], "lon": r[0], "lga": lga_names[r[10]] if r[10] >= 0 else None,
        "reserve": pa_names[r[11]] if r[11] >= 0 else None, "loss_recent_ha": round(r[4] + r[5], 1),
        "loss_2022_25_ha": r[5], "trend": list(TREND_CODE)[r[8]], "intensity_pct": r[6],
    } for i, r in enumerate(p1)]

    radd = rjson(D / "radd_recent_alerts.geojson")["features"]
    wjson("radd.json", [[round(f["geometry"]["coordinates"][0], 4), round(f["geometry"]["coordinates"][1], 4),
                         f["properties"]["area_ha"], f["properties"]["date"],
                         1 if f["properties"]["confidence"] == "high" else 0] for f in radd])

    places = rjson(D / "osm_places.geojson")["features"]
    keep = {"Benin City", "Auchi", "Ekpoma", "Uromi", "Irrua", "Igueben", "Ubiaja", "Okada", "Iguobazuwa", "Ehor",
            "Sabongidda Ora", "Afuze", "Agenebode", "Fugar", "Ibillo", "Abudu", "Udo"}
    wjson("towns.json", [[f["properties"]["name"], round(f["geometry"]["coordinates"][0], 4),
                          round(f["geometry"]["coordinates"][1], 4), f["properties"]["place"]]
                         for f in places if f["properties"]["name"] in keep])
    roads = rjson(D / "osm_main_roads.geojson")
    for f in roads["features"]:
        f["geometry"] = thin_geom(f["geometry"], 0.002)
        f["properties"] = {"t": 1 if f["properties"]["highway"] in ("trunk", "motorway") else 0}
    wjson("roads.geojson", roads)

    vp = Path("validation/edo_validation_points.geojson")
    if vp.exists():
        wjson("validation.json", [[round(f["geometry"]["coordinates"][0], 4), round(f["geometry"]["coordinates"][1], 4),
                                   f["properties"]["map_class"], f["properties"]["ref_class"]]
                                  for f in rjson(vp)["features"]])

    # ----------------------------------------------------------------------------- story numbers
    print("Story numbers ...")
    summ = rjson(D / "hotspot_trends_summary.json")
    yearly = defaultdict(float)
    for r in csv.DictReader(open(D / "loss_by_year.csv", encoding="utf-8")):
        yearly[int(r["year"])] += float(r["loss_ha"])
    lga_tab = []
    for f in lga_geo["features"]:
        p = f["properties"]
        lga_tab.append({k: p.get(k) for k in ("lga", "forest_2000_ha", "forest2025_ha", "loss_total_ha", "loss_recent_ha",
                                                "loss_pct", "loss_2018_21_ha", "loss_2022_25_ha",
                                                "change_late_vs_early_pct", "s2_change_ha", "radd_alert_ha")})
    pa_tab = {}
    for f in pa_geo["features"]:
        p = f["properties"]
        key = (p["NAME"], p["DESIG_ENG"])
        if p["DESIG_ENG"] == "Game Reserve":
            continue  # Gilli-Gilli game reserve duplicates the forest reserve polygon
        if key not in pa_tab or p["area_ha"] > pa_tab[key]["area_ha"]:
            pa_tab[key] = {k: p.get(k) for k in ("NAME", "DESIG_ENG", "area_ha", "forest2000_ha", "forest2025_ha",
                                                  "loss_total_ha", "loss_recent_ha", "loss_2022_25_ha", "loss_pct",
                                                  "radd_recent_ha")}
    acc_path = Path("validation/accuracy_report.json")
    radd_meta = rjson(D / "story_layers_metadata.json").get("radd_window")
    story = {
        "summary": summ, "yearly": [{"year": y, "loss_ha": round(v, 1)} for y, v in sorted(yearly.items())],
        "lga": lga_tab, "protected_areas": sorted(pa_tab.values(), key=lambda r: -(r["loss_recent_ha"] or 0)),
        "checklist": checklist, "radd_window": radd_meta,
        "accuracy": rjson(acc_path) if acc_path.exists() else None,
        "images": images,
        "zoom_window": {"bounds": [[6.36, 5.90], [6.61, 6.15]], "s2_change_ha": 1366, "hansen_recent_ha": 18479},
        "run": rjson(D / "run_metadata.json"),
    }
    wjson("story.json", story)

    # page: inline Leaflet's stylesheet (the artifact frame only admits scripts from CDNs, not stylesheets)
    css = (S / "vendor" / "leaflet-1.9.4.min.css").read_text(encoding="utf-8")
    html = (S / "index.src.html").read_text(encoding="utf-8").replace("/*LEAFLET_CSS*/", css)
    if REPO:
        html = html.replace('const REPO_URL = "";', f'const REPO_URL = "{REPO}";')
    (S / "index.html").write_text(html, encoding="utf-8")
    print(f"  {S / 'index.html'}  {len(html) / 1024:,.0f} KB")
    total = sum(p.stat().st_size for p in S.rglob("*") if p.is_file() and "img_src" not in p.parts)
    print(f"Story package (without img_src): {total / 1e6:.1f} MB")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="Build the ForestWatch Edo story map package")
    ap.add_argument("--repo", default="", help="GitHub URL shown in the story's Method chapter and footer")
    REPO = ap.parse_args().repo
    main()
