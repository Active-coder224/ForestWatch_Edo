#!/usr/bin/env python3
"""
Context layers from OpenStreetMap (Overpass API): towns and main roads in and around Edo State.
Used for orientation on the maps and to discuss road access as a driver of clearing.

Run (inside .venv):  python fetch_context_osm.py
Outputs: data/osm_places.geojson, data/osm_main_roads.geojson
Data (c) OpenStreetMap contributors, ODbL.
"""
import json
import sys
import time
from pathlib import Path

import requests

BBOX = (5.70, 4.95, 7.60, 6.75)  # south, west, north, east
URLS = ["https://overpass-api.de/api/interpreter", "https://overpass.kumi.systems/api/interpreter"]
HEADERS = {"User-Agent": "ForestWatch-Edo-hackathon/1.0"}


def overpass(query: str) -> dict:
    for url in URLS:
        for attempt in range(3):
            try:
                r = requests.post(url, data={"data": query}, headers=HEADERS, timeout=180)
                if r.status_code == 200:
                    return r.json()
                print(f"  {url}: HTTP {r.status_code}, retrying")
            except requests.RequestException as exc:
                print(f"  {url}: {exc}, retrying")
            time.sleep(10)
    sys.exit("Overpass API not reachable. Try again later.")


def main():
    out = Path("data")
    s, w, n, e = BBOX
    print("Places ...")
    q = f'[out:json][timeout:120];node["place"~"^(city|town)$"]({s},{w},{n},{e});out body;'
    places = overpass(q)["elements"]
    feats = [{
        "type": "Feature",
        "properties": {"name": p["tags"].get("name"), "place": p["tags"]["place"],
                       "population": int(p["tags"]["population"]) if p["tags"].get("population", "").isdigit() else None},
        "geometry": {"type": "Point", "coordinates": [round(p["lon"], 5), round(p["lat"], 5)]},
    } for p in places if p["tags"].get("name")]
    (out / "osm_places.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": feats}))
    print(f"  {len(feats)} places")

    print("Main roads ...")
    q = (f'[out:json][timeout:180];way["highway"~"^(motorway|trunk|primary)$"]({s},{w},{n},{e});'
         'out tags geom;')
    ways = overpass(q)["elements"]
    feats = [{
        "type": "Feature",
        "properties": {"highway": wy["tags"]["highway"], "ref": wy["tags"].get("ref"), "name": wy["tags"].get("name")},
        "geometry": {"type": "LineString",
                     "coordinates": [[round(pt["lon"], 5), round(pt["lat"], 5)] for pt in wy["geometry"]]},
    } for wy in ways if len(wy.get("geometry", [])) > 1]
    (out / "osm_main_roads.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": feats}))
    print(f"  {len(feats)} road segments")


if __name__ == "__main__":
    main()
