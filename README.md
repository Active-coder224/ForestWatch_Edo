# ForestWatch Edo

**Early detection of forest-cover loss in Edo State, Nigeria, using satellite data.**
Entry for the *ForestWatch Nigeria* challenge, Wale Lab Climate & Sustainability Innovation Hackathon 2026.

Team: **Adeola Adesanmi** (analysis, maps and code) · **Favour Oghogho** (co-contributor and presenter) · December 2026

**▶ Interactive story map: https://active-coder224.github.io/ForestWatch_Edo/**

![Forest status and priority hotspots](QGIS/ForestWatch_Edo_Forest_Status_Priority_A3.png)

## What we found

| | |
|---|---|
| Forest (≥ 30 % canopy) in 2000 | **1.05 million ha** |
| Tree cover lost 2001–2025 | **365,000 ha (35 %)** |
| Lost in 2018–2025 alone | **162,700 ha**, 45 % of all loss since 2001 |
| Forest reserves: share of Edo's land vs share of 2018–25 loss | **30 % of the land, 36 % of the loss** |
| Statistically significant hotspot cells (Getis-Ord Gi*, FDR 5 %) | **651** of 4,092 cells |
| Priority 1 cells (significant hotspot **and** loss still growing) | **159**, holding 21,700 ha of recent loss |
| LGAs where 2022–25 loss exceeds 2018–21 | Igueben (+55 %), Orhionmwon (+29 %) |
| Sentinel-1 radar (RADD) alerts, 20 May – 16 Nov 2026 | 1,878 alerts, 340 ha |

Reserves with the largest share of their 2000 forest lost: Ekiadolor (68 %), Ebor (61 %), Sapoba (56 %).

## How it maps to the challenge brief

| Capability in the brief | Where it is delivered |
|---|---|
| Detect changes in forest cover | Hansen annual loss per LGA; our own Sentinel-2 dNBR/NDVI change detector |
| Identify potential hotspots | 0.02° grid, Getis-Ord Gi* with Benjamini-Hochberg FDR, trend classes, priority tiers |
| Early detection | RADD radar alerts (works through cloud), mapped by age |
| Useful information for conservation decisions | Reserve ranking, field-check list with coordinates, recommendations |
| Credible analytical process | Fully scripted pipeline, cross-checked totals (Earth Engine vs local, within 1 %), Olofsson 2014 accuracy assessment |

## Outputs

* **Interactive story map** – `Script/story/` (scrolling chapters on a fixed map: baseline, pace, LGAs, hotspots, trends, reserves, before/after slider, radar alerts, field-check list, accuracy, method, recommendations, free exploration). Static files; host on any web server.
* **Streamlit dashboard** – `Script/app.py` (story + filterable dashboard).
* **Print maps (A3, 300 dpi)** – `QGIS/`
  * `ForestWatch_Edo_Hotspot_Map_A3` – recent loss hotspots 2018–2025
  * `ForestWatch_Edo_Forest_Status_Priority_A3` – forest still standing vs lost, reserves, priority hotspots
  * `ForestWatch_Edo_Hotspot_BeforeAfter_A3` – Sentinel-2 before/after for the Uhunmwonde hotspot
* **QGIS project** – `QGIS/ForestWatch_Edo_Map.qgz` (all layers, styles and the three layouts; includes a ready-made validation labelling form).

## Pipeline

```
 Google Earth Engine                     Local Python (no GDAL)                 QGIS / web
 ───────────────────                     ──────────────────────                 ──────────
 1 edo_forest_analysis.py  ─┐
   Hansen loss per LGA/year │            3 edo_hotspot_trends.py                5 render_story_images.py
   Sentinel-2 + Cloud Score+├─ data/ ──▶   forest status raster          ──▶    (inside QGIS)
   dNBR/NDVI change         │              full 0.02° grid, Gi*, FDR            three A3 layouts
   RADD alerts, val. sample │              trend classes, priority tiers
 2 edo_story_layers.py     ─┘              LGA + reserve totals          ──▶  6 build_story.py ──▶ story/
   forest-2000 mask (30 m)               4 fetch_context_osm.py                 app.py (Streamlit)
   WDPA reserves + stats                   towns, main roads (OSM)
   recent RADD alerts                    7 accuracy_assessment.py (after labelling)
```

| Step | Script | Runs in | What it does |
|---|---|---|---|
| 1 | `edo_forest_analysis.py` | Earth Engine | Hansen GFC v1.13 loss per LGA and year; Sentinel-2 dry-season composites (Cloud Score+ masked) and change detection; RADD alert areas; stratified validation sample; Drive exports |
| 2 | `edo_story_layers.py` | Earth Engine | Forest-2000 mask on the exact 30 m loss grid (`computePixels`); WDPA protected areas with loss statistics; recent RADD alerts as points |
| 3 | `edo_hotspot_trends.py` | local | Forest status GeoTIFF; full grid with Getis-Ord Gi* (queen contiguity), Benjamini-Hochberg FDR, trend classes (2018–21 vs 2022–25) and priority tiers; LGA and reserve totals (reserves merged first, so overlaps are not double counted) |
| 4 | `fetch_context_osm.py` | local | Towns and trunk/primary roads from OpenStreetMap |
| 5 | `render_story_images.py` | QGIS Python console | Web Mercator images for the story map |
| 6 | `build_story.py` | local | Packs everything into `story/` (`--repo URL` adds the code link) |
| 7 | `accuracy_assessment.py` | local | `--prepare` creates the labelling layer; afterwards computes overall, user's and producer's accuracy and an error-adjusted area with 95 % CIs (Olofsson et al. 2014) |
| – | `make_hotspot_grid_local.py`, `export_hotspot_grid.py` | local / EE | Earlier hotspot-grid helpers used by Map 1 |
| – | `app.py` | Streamlit | Story + dashboard |

## Run it

```powershell
cd Script
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\earthengine.exe authenticate          # once

.\.venv\Scripts\python.exe edo_forest_analysis.py --project YOUR_GCP_PROJECT_ID --export
.\.venv\Scripts\python.exe edo_story_layers.py --project YOUR_GCP_PROJECT_ID
.\.venv\Scripts\python.exe edo_hotspot_trends.py
.\.venv\Scripts\python.exe fetch_context_osm.py
# in QGIS (project open): run render_story_images.py from the Python console
.\.venv\Scripts\python.exe build_story.py
.\.venv\Scripts\python.exe -m streamlit run app.py
```

The story map is published to GitHub Pages by `.github/workflows/pages.yml` whenever `Script/story/` changes on `main`. To view it locally instead: `.\.venv\Scripts\python.exe -m http.server 8765 --directory story` and open http://localhost:8765.

The repository already contains every derived dataset in `Script/data/`, so steps 3–7 and the dashboard run **without** an Earth Engine account. Only the two Sentinel-2 RGB GeoTIFFs (> 100 MB) are left out; step 1 with `--export` re-creates them.

## Method notes and limitations

* **Forest** = Hansen tree cover ≥ 30 % in 2000. Plantations count as tree cover, so **tree-cover loss is not the same as deforestation**: it includes plantation harvest, fire and farm clearing. Some clearing inside reserves (for example Okomu) may be within licensed plantation concessions and needs checking against Forestry Commission records.
* Hansen reprocessed **2011 onwards** with an updated method, so trends across 2010/2011 should be read with care. All trend comparisons here use 2018–2025 only.
* **Sentinel-2 change**: dNBR > 0.20, NDVI falling from > 0.60 to < 0.50, inside the forest baseline, patches ≥ 10 pixels, at least two clear observations per composite. Deliberately strict (two dry seasons compared), so it detects far less area than Hansen's cumulative annual loss.
* **RADD** alerts cover primary humid tropical forest only.
* **Hotspots**: Gi* on 2018–25 loss per 0.02° cell (~490 ha), binary queen weights including the cell itself, cells at least 25 % inside Edo; significance controlled with the Benjamini-Hochberg false discovery rate at 5 %.
* **Boundaries**: FAO GAUL 2015 LGAs (generalised; superseded by GAUL 2024/2025 and GRID3). WDPA polygons overlap in places (Gilli-Gilli forest/game reserve); state-level reserve totals use the merged footprint.
* **Accuracy**: 200 stratified random points (100 mapped change, 100 mapped stable forest) are being labelled blind on before/after imagery; results appear in `Script/validation/accuracy_report.json` and in the story map.

## Data sources

Hansen/UMD/Google/USGS/NASA Global Forest Change v1.13 · Copernicus Sentinel-2 (ESA) · Google Cloud Score+ · RADD alerts (Wageningen University, Sentinel-1) · World Database on Protected Areas (UNEP-WCMC & IUCN) · FAO GAUL 2015 · © OpenStreetMap contributors (ODbL) · basemap © Esri.
