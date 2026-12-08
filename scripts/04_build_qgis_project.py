"""
04_build_qgis_project.py — builds frost_watch_za.qgz from the FROST-WATCH ZA outputs.

Run from the QGIS Python console:
    exec(open(r"<project folder>\\scripts\\04_build_qgis_project.py").read())

Creates (all paths relative, so the folder can be moved or zipped):
  Reference      Free State boundary, district municipalities, SAWS stations (with frost statistics)
  Frost maps     share of cloud-free nights with MODIS night LST < 0 degC (Jun, Jul, Aug, whole winter)
  Night LST      10-year mean night LST per month
  Winters        one frost map per winter 2009-2018, set up for the Temporal Controller
  Data quality   number of valid (cloud-free, good-QC) nights per pixel
"""
import os, glob, datetime
from qgis.core import (QgsProject, QgsVectorLayer, QgsRasterLayer, QgsColorRampShader, QgsRasterShader,
                       QgsSingleBandPseudoColorRenderer, QgsStyle, QgsRasterLayerTemporalProperties,
                       QgsDateTimeRange, QgsCoordinateReferenceSystem, QgsPalLayerSettings,
                       QgsVectorLayerSimpleLabeling, QgsTextFormat)
from qgis.PyQt.QtCore import QDateTime, QDate, QTime
from qgis.PyQt.QtGui import QColor, QFont

ROOT = r"C:\Users\Seabilwe Tilodi\Documents\GIS Projects & Data\Profile map\frost-watch-za"
BND = os.path.join(ROOT, "data", "boundaries.gpkg")
R = os.path.join(ROOT, "outputs", "rasters")

proj = QgsProject.instance()
if proj.isDirty():
    raise RuntimeError("Save or close your current QGIS project first - this script starts a new project.")
proj.clear()
proj.setCrs(QgsCoordinateReferenceSystem("EPSG:32735"))
proj.setTitle("FROST-WATCH ZA: winter frost in the Free State, 2009-2018")
root = proj.layerTreeRoot()


def pseudo(layer, ramp, vmin, vmax, invert=False, classes=9):
    sty = QgsStyle.defaultStyle().colorRamp(ramp)
    if invert: sty.invert()
    fcn = QgsColorRampShader(vmin, vmax, sty, QgsColorRampShader.Interpolated)
    fcn.classifyColorRamp(classes, -1)
    sh = QgsRasterShader(); sh.setRasterShaderFunction(fcn)
    r = QgsSingleBandPseudoColorRenderer(layer.dataProvider(), 1, sh)
    r.setClassificationMin(vmin); r.setClassificationMax(vmax)
    layer.setRenderer(r)


def add_raster(path, name, group, ramp, vmin, vmax, invert=False, visible=False):
    lyr = QgsRasterLayer(path, name)
    if not lyr.isValid():
        print("not valid:", path); return None
    pseudo(lyr, ramp, vmin, vmax, invert)
    proj.addMapLayer(lyr, False)
    node = group.addLayer(lyr); node.setItemVisibilityChecked(visible); node.setExpanded(False)
    return lyr


# ---------- Reference ----------
g_ref = root.addGroup("Reference")
stn_path = os.path.join(ROOT, "outputs", "vector", "saws_stations_frost_stats.gpkg")
if os.path.exists(stn_path):
    stn = QgsVectorLayer(stn_path, "SAWS stations (frost statistics)", "ogr")
    sym = stn.renderer().symbol(); sym.setColor(QColor("#1b1b1b")); sym.setSize(2.6)
    lab = QgsPalLayerSettings(); lab.fieldName = "station"; lab.enabled = True; lab.dist = 1.2
    fmt = QgsTextFormat(); fmt.setFont(QFont("Arial", 8)); fmt.setSize(8)
    buf = fmt.buffer(); buf.setEnabled(True); buf.setSize(0.8); fmt.setBuffer(buf); lab.setFormat(fmt)
    stn.setLabeling(QgsVectorLayerSimpleLabeling(lab)); stn.setLabelsEnabled(True)
    proj.addMapLayer(stn, False); g_ref.addLayer(stn)
fs = QgsVectorLayer(BND + "|layername=free_state", "Free State boundary", "ogr")
fs.renderer().symbol().setColor(QColor(0, 0, 0, 0))
fs.renderer().symbol().symbolLayer(0).setStrokeColor(QColor("#222222"))
fs.renderer().symbol().symbolLayer(0).setStrokeWidth(0.5)
proj.addMapLayer(fs, False); g_ref.addLayer(fs)
dm = QgsVectorLayer(BND + "|layername=districts", "District municipalities", "ogr")
dm.renderer().symbol().setColor(QColor(0, 0, 0, 0))
dm.renderer().symbol().symbolLayer(0).setStrokeColor(QColor("#777777"))
proj.addMapLayer(dm, False); n = g_ref.addLayer(dm); n.setItemVisibilityChecked(False)

# ---------- Frost maps ----------
g_fr = root.addGroup("Frost maps — % of clear nights with night LST < 0 °C")
for key, label in [("jja", "Whole winter (Jun–Aug)"), ("jun", "June"), ("jul", "July"), ("aug", "August")]:
    add_raster(os.path.join(R, f"lst_frost_night_pct_{key}_2009_2018.tif"), f"{label}, 2009–2018",
               g_fr, "Blues", 0, 100, visible=(key == "jja"))

# ---------- Night LST ----------
g_lst = root.addGroup("Mean night LST (°C), 2009–2018")
for key, label in [("jja", "Whole winter"), ("jun", "June"), ("jul", "July"), ("aug", "August")]:
    add_raster(os.path.join(R, f"lst_night_mean_c_{key}_2009_2018.tif"), label, g_lst, "RdYlBu", -6, 8, invert=True)

# ---------- Winters (Temporal Controller) ----------
g_yr = root.addGroup("Frost by winter — use the Temporal Controller")
g_yr.setItemVisibilityChecked(False)
for y in range(2009, 2019):
    lyr = add_raster(os.path.join(R, f"lst_frost_night_pct_jja_{y}.tif"), f"Winter {y}", g_yr, "Blues", 0, 100, visible=True)
    if lyr:
        tp = lyr.temporalProperties()
        tp.setIsActive(True)
        tp.setMode(QgsRasterLayerTemporalProperties.ModeFixedTemporalRange)
        tp.setFixedTemporalRange(QgsDateTimeRange(QDateTime(QDate(y, 6, 1), QTime(0, 0)),
                                                  QDateTime(QDate(y, 8, 31), QTime(23, 59))))

# ---------- NDVI ----------
g_nd = root.addGroup("MODIS NDVI 16-day composites (reliability-filtered)")
g_nd.setItemVisibilityChecked(False)
for p in sorted(glob.glob(os.path.join(R, "ndvi_*.tif"))):
    d = os.path.basename(p)[5:13]
    if d[4:6] in ("06", "07", "08"):
        add_raster(p, f"NDVI {d[:4]}-{d[4:6]}-{d[6:]}", g_nd, "RdYlGn", 0.1, 0.6)

# ---------- Data quality ----------
g_q = root.addGroup("Data quality")
g_q.setItemVisibilityChecked(False)
add_raster(os.path.join(R, "lst_valid_nights_jja_2009_2018.tif"), "Valid nights, Jun–Aug 2009–2018 (of 920)",
           g_q, "Greys", 400, 920)

proj.writeEntry("Paths", "/Absolute", False)
out = os.path.join(ROOT, "frost_watch_za.qgz")
proj.write(out)
print("saved", out)
