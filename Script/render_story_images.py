"""
Render the raster images used by the web story map (run inside QGIS: Plugins > Python Console > Run Script,
with ForestWatch_Edo_Map.qgz open). Writes PNGs in Web Mercator (EPSG:3857) to story/img_src/;
build_story.py then converts them to compact WebP/JPEG and records their bounds.

Images
  basemap_light.png    Esri Light Gray Canvas (context, neighbouring states)
  s2_2020.png          Sentinel-2 true colour, Dec 2019 - Mar 2020 (Edo only, transparent outside)
  s2_2025.png          Sentinel-2 true colour, Nov 2024 - Mar 2025
  forest_status.png    1 remaining forest / 2 lost 2001-17 / 3 lost 2018-25
  zoom_2020.png, zoom_2025.png, zoom_change.png   hotspot window (5.90-6.15 E, 6.36-6.61 N)
"""
import json
import os

from qgis.core import (QgsCoordinateReferenceSystem, QgsCoordinateTransform, QgsMapRendererParallelJob,
                       QgsMapSettings, QgsProject, QgsRectangle)
from qgis.PyQt.QtCore import QSize
from qgis.PyQt.QtGui import QColor

OUT = r"C:\GIS_Projects\ForestWatch_Edo\Script\story\img_src"
os.makedirs(OUT, exist_ok=True)
P = QgsProject.instance()
WGS, MERC = QgsCoordinateReferenceSystem("EPSG:4326"), QgsCoordinateReferenceSystem("EPSG:3857")
STATE_BOX = QgsRectangle(4.83, 5.59, 6.85, 7.72)
ZOOM_BOX = QgsRectangle(5.90, 6.36, 6.15, 6.61)


def layer(name):
    hits = P.mapLayersByName(name)
    if not hits:
        raise RuntimeError(f"Layer not found: {name}")
    return hits[0]


def render(layers, box_wgs, width, fname, transparent=True):
    tr = QgsCoordinateTransform(WGS, MERC, P)
    ext = tr.transformBoundingBox(box_wgs)
    height = int(round(width * ext.height() / ext.width()))
    ms = QgsMapSettings()
    ms.setLayers(layers)
    ms.setDestinationCrs(MERC)
    ms.setExtent(ext)
    ms.setOutputSize(QSize(width, height))
    ms.setBackgroundColor(QColor(0, 0, 0, 0) if transparent else QColor(255, 255, 255))
    ms.setOutputDpi(96)
    job = QgsMapRendererParallelJob(ms)
    job.start()
    job.waitForFinished()
    job.renderedImage().save(os.path.join(OUT, fname))
    # bounds in lat/lon of the rendered (aspect-locked) extent
    e = ms.visibleExtent()
    back = QgsCoordinateTransform(MERC, WGS, P).transformBoundingBox(e)
    return {"file": fname, "width": width, "height": height,
            "bounds": [[back.yMinimum(), back.xMinimum()], [back.yMaximum(), back.xMaximum()]]}


meta = {}
meta["basemap_light"] = render([layer("Esri World Light Gray Canvas")], STATE_BOX, 3000, "basemap_light.png", False)
meta["s2_2020"] = render([layer("Sentinel-2 true colour, Dec 2019–Mar 2020")], STATE_BOX, 4000, "s2_2020.png")
meta["s2_2025"] = render([layer("Sentinel-2 true colour, Nov 2024–Mar 2025")], STATE_BOX, 4000, "s2_2025.png")
meta["forest_status"] = render([layer("Forest status 2000–2025")], STATE_BOX, 4000, "forest_status.png")
meta["zoom_2020"] = render([layer("Sentinel-2 true colour, Dec 2019–Mar 2020")], ZOOM_BOX, 1400, "zoom_2020.png", False)
meta["zoom_2025"] = render([layer("Sentinel-2 true colour, Nov 2024–Mar 2025")], ZOOM_BOX, 1400, "zoom_2025.png", False)
meta["zoom_change"] = render([layer("Sentinel-2 detected change (dNBR)")], ZOOM_BOX, 1400, "zoom_change.png")
with open(os.path.join(OUT, "images.json"), "w") as f:
    json.dump(meta, f, indent=2)
print(json.dumps(meta, indent=1))
