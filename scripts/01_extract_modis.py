"""
01_extract_modis.py  —  FROST-WATCH ZA: MODIS night LST and NDVI for the Free State (MSc re-run, 2026)

Runs inside the QGIS Python console (QGIS 3.x ships GDAL with HDF4 support), or any
Python with GDAL + numpy. No ArcMap needed.

What it does (replaces the ArcMap 'Mosaic to New Raster' + 'Cell Statistics' steps):
  1. Reads every MYD11A1 (Aqua night LST, 1 km) file for 1 Jun - 31 Aug, 2009-2018,
     mosaics tiles h20v11 + h20v12 in their native sinusoidal grid, and applies the
     QC_Night quality flags (the original analysis did not filter on QC).
  2. Extracts the DAILY night LST, QC flag and view time at the 9 SAWS station pixels
     (the original used 10-year averages per calendar day instead of real nights).
  3. Accumulates per-pixel monthly statistics for maps:
       - frost-night frequency  = share of valid nights with LST_night < 0 degC
       - mean night LST
       - number of valid (cloud-free, good-QC) nights
  4. Extracts MYD13A2 16-day NDVI (pixel reliability filtered) at the stations and
     writes the winter composites as rasters.
  5. Warps every output raster to WGS 84 / UTM 35S (EPSG:32735), clipped to the
     Free State boundary, as Cloud-Optimised GeoTIFFs ready for QGIS.

Edit the paths in CONFIG if your folders move.
"""
import os, json, csv, time, traceback
import numpy as np
from osgeo import gdal, ogr, osr

gdal.UseExceptions()

PROJECT = r"C:\Users\Seabilwe Tilodi\Documents\GIS Projects & Data\Profile map\frost-watch-za"

CONFIG = dict(
    # the raw MODIS HDF files (about 5 GB) stay with the original MSc data
    raw=r"D:\School\Year 5\GEOG 7000\Datasets\Raw_Data",
    index=os.path.join(PROJECT, "data", "modis_file_index.json"),
    boundary=os.path.join(PROJECT, "data", "boundaries.gpkg"),   # layer 'free_state'
    out=PROJECT,
    years=range(2009, 2019),
    months=(6, 7, 8),
    frost_lst_threshold_c=0.0,
)

# SAWS station coordinates (Free_State_STN.xls / SAWS extract headers).
# NB: the thesis spelt Vrede as "Verde".
STATIONS = {
    "Bloemfontein": (-29.103, 26.298, 1354), "Bethlehem": (-28.249, 28.334, 1689),
    "Fauresmith": (-29.753, 25.317, 1387), "Frankfort": (-27.267, 28.495, 1509),
    "Kroonstad": (-27.666, 27.313, 1440), "Ficksburg": (-28.827, 27.904, 1628),
    "Welkom": (-27.994, 26.666, 1344), "Warden": (-27.961, 29.050, 1765),
    "Vrede": (-27.422, 29.160, 1674),
}

SIN_WKT = ('PROJCS["MODIS Sinusoidal",GEOGCS["Sphere",DATUM["Sphere",SPHEROID["Sphere",6371007.181,0]],'
           'PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Sinusoidal"],'
           'PARAMETER["central_meridian",0],PARAMETER["false_easting",0],PARAMETER["false_northing",0],'
           'UNIT["metre",1]]')
TILE = 1111950.519667          # MODIS tile width (m)
PIX_1K = TILE / 1200           # 926.625 m
H, V0 = 20, 11                 # tiles h20v11 (north) + h20v12 (south)
X0 = -20015109.354 + H * TILE  # upper-left x of h20
Y0 = 10007554.677 - V0 * TILE  # upper-left y of v11


def log(msg):
    with open(os.path.join(CONFIG["out"], "run_log.txt"), "a") as f:
        f.write(time.strftime("%H:%M:%S ") + msg + "\n")


def sds(path, name):
    """Open one sub-dataset of a MODIS HDF4 file by (partial) name."""
    ds = gdal.Open(path)
    for sub, _ in ds.GetSubDatasets():
        if sub.split(":")[-1].strip('"') == name:
            return gdal.Open(sub).ReadAsArray()
    raise KeyError(name)


def fs_window():
    """Row/col window of the 2400x1200 mosaic covering the Free State (+5 px)."""
    src = ogr.Open(CONFIG["boundary"]); lyr = src.GetLayerByName("free_state")
    sin = osr.SpatialReference(); sin.ImportFromWkt(SIN_WKT)
    for s in (sin, lyr.GetSpatialRef()):
        s.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    ct = osr.CoordinateTransformation(lyr.GetSpatialRef(), sin)
    xs, ys = [], []
    for feat in lyr:
        g = feat.GetGeometryRef().Clone(); g.Transform(ct)
        env = g.GetEnvelope(); xs += env[:2]; ys += env[2:]
    c0 = int((min(xs) - X0) / PIX_1K) - 5; c1 = int((max(xs) - X0) / PIX_1K) + 6
    r0 = int((Y0 - max(ys)) / PIX_1K) - 5; r1 = int((Y0 - min(ys)) / PIX_1K) + 6
    return max(r0, 0), min(r1, 2400), max(c0, 0), min(c1, 1200)


def station_pixels():
    wgs = osr.SpatialReference(); wgs.ImportFromEPSG(4326)
    sin = osr.SpatialReference(); sin.ImportFromWkt(SIN_WKT)
    for s in (wgs, sin): s.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    ct = osr.CoordinateTransformation(wgs, sin)
    px = {}
    for name, (lat, lon, _) in STATIONS.items():
        x, y, _ = ct.TransformPoint(lon, lat)
        px[name] = (int((Y0 - y) / PIX_1K), int((x - X0) / PIX_1K))
    return px


def mosaic(paths_by_tile, name):
    """Stack v11 over v12 -> 2400 x 1200 array."""
    return np.vstack([sds(paths_by_tile["h20v11"], name), sds(paths_by_tile["h20v12"], name)])


def lst_good(qc):
    """MOD11 QC: bits 0-1 = 00 good; or 01 'other quality' with LST error <= 2 K (bits 6-7 <= 01)."""
    mand = qc & 0b11
    err = (qc >> 6) & 0b11
    return (mand == 0) | ((mand == 1) & (err <= 1))


def write_tif(arr, name, r0, c0, nodata=-9999.0):
    """Write a window of the sinusoidal mosaic, then warp to UTM 35S clipped to the Free State."""
    tmp = os.path.join(CONFIG["out"], "_tmp_" + name + ".tif")
    drv = gdal.GetDriverByName("GTiff")
    ds = drv.Create(tmp, arr.shape[1], arr.shape[0], 1, gdal.GDT_Float32)
    ds.SetGeoTransform((X0 + c0 * PIX_1K, PIX_1K, 0, Y0 - r0 * PIX_1K, 0, -PIX_1K))
    ds.SetProjection(SIN_WKT)
    b = ds.GetRasterBand(1); b.SetNoDataValue(nodata)
    b.WriteArray(np.where(np.isfinite(arr), arr, nodata).astype("float32")); ds = None
    dst = os.path.join(CONFIG["out"], "outputs", "rasters", name + ".tif")
    gdal.Warp(dst, tmp, dstSRS="EPSG:32735", xRes=1000, yRes=1000, resampleAlg="near",
              cutlineDSName=CONFIG["boundary"], cutlineLayer="free_state", cropToCutline=True, dstNodata=nodata,
              format="COG", creationOptions=["COMPRESS=DEFLATE"])
    os.remove(tmp)


def build_index():
    """Index every MODIS HDF under CONFIG['raw'] by product, date and tile (read from the file's own metadata,
    because the 2016 files were renamed by hand). Writes data/modis_file_index.json. Takes ~10 minutes."""
    roots = {"MYD11A1": [os.path.join(CONFIG["raw"], "MYD11A1_(HDF)"), os.path.join(CONFIG["raw"], "MYD11A1", "2016")],
             "MYD13A2": [os.path.join(CONFIG["raw"], "MYD13A2")]}
    idx = []
    for prod, rs in roots.items():
        for r in rs:
            for dp, _, fn in os.walk(r):
                for f in fn:
                    if not f.lower().endswith(".hdf"): continue
                    p = os.path.join(dp, f); md = gdal.Open(p).GetMetadata()
                    idx.append((md.get("SHORTNAME", prod), p, md.get("RANGEBEGINNINGDATE"),
                                md.get("HORIZONTALTILENUMBER"), md.get("VERTICALTILENUMBER")))
    os.makedirs(os.path.dirname(CONFIG["index"]), exist_ok=True)
    json.dump(idx, open(CONFIG["index"], "w"))
    log(f"indexed {len(idx)} files")


def run():
    out = CONFIG["out"]; os.makedirs(os.path.join(out, "outputs", "rasters"), exist_ok=True)
    open(os.path.join(out, "run_log.txt"), "w").close()
    log("start")
    if not os.path.exists(CONFIG["index"]):
        build_index()
    idx = json.load(open(CONFIG["index"]))
    files = {}
    for prod, path, date, h, v in idx:
        files.setdefault(prod, {}).setdefault(date, {})[f"h{h}v{v}"] = path
    r0, r1, c0, c1 = fs_window(); log(f"window rows {r0}-{r1} cols {c0}-{c1}")
    px = station_pixels(); log(f"station pixels {px}")

    # ---------- 1. Daily night LST ----------
    shape = (r1 - r0, c1 - c0)
    acc = {}  # (year, month) -> [n_valid, n_frost, sum_lst]
    rows = []
    dates = sorted(d for d in files["MYD11A1"]
                   if int(d[:4]) in CONFIG["years"] and int(d[5:7]) in CONFIG["months"])
    for i, d in enumerate(dates):
        tiles = files["MYD11A1"][d]
        try:
            lst_raw = mosaic(tiles, "LST_Night_1km").astype("float32")
            qc = mosaic(tiles, "QC_Night")
            vt = mosaic(tiles, "Night_view_time").astype("float32")
        except Exception as e:
            log(f"{d} failed: {e}"); continue
        good = (lst_raw > 0) & lst_good(qc)
        lst = np.where(good, lst_raw * 0.02 - 273.15, np.nan)
        for name, (r, c) in px.items():
            blk = lst[r - 1:r + 2, c - 1:c + 2]
            rows.append(dict(date=d, station=name, lst_night_c=lst[r, c], qc=int(qc[r, c]),
                             good=bool(good[r, c]), lst_3x3_mean=float(np.nanmean(blk)) if np.isfinite(blk).any() else np.nan,
                             view_time_h=float(vt[r, c] * 0.1) if vt[r, c] != 255 else np.nan))
        w = lst[r0:r1, c0:c1]
        key = (int(d[:4]), int(d[5:7]))
        a = acc.setdefault(key, [np.zeros(shape, "int16"), np.zeros(shape, "int16"), np.zeros(shape, "float64")])
        v = np.isfinite(w)
        a[0] += v; a[1] += v & (w < CONFIG["frost_lst_threshold_c"]); a[2] += np.where(v, w, 0)
        if i % 50 == 0: log(f"LST {i}/{len(dates)} {d}")

    with open(os.path.join(out, "data", "station_lst_daily.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)
    log("station LST written")

    # ---------- 2. LST rasters: per month (10-yr), per winter (per year), whole period ----------
    def stats(keys):
        n = sum(acc[k][0].astype("int32") for k in keys)
        fr = sum(acc[k][1].astype("int32") for k in keys)
        s = sum(acc[k][2] for k in keys)
        with np.errstate(invalid="ignore", divide="ignore"):
            return n, np.where(n > 0, fr / n, np.nan), np.where(n > 0, s / n, np.nan)
    mname = {6: "jun", 7: "jul", 8: "aug"}
    groups = {f"{mname[m]}_2009_2018": [k for k in acc if k[1] == m] for m in CONFIG["months"]}
    groups["jja_2009_2018"] = list(acc)
    for y in CONFIG["years"]:
        groups[f"jja_{y}"] = [k for k in acc if k[0] == y]
    for g, keys in groups.items():
        n, freq, mean = stats(keys)
        write_tif(freq * 100, f"lst_frost_night_pct_{g}", r0, c0)
        write_tif(mean, f"lst_night_mean_c_{g}", r0, c0)
        if not g.startswith("jja_2") or g == "jja_2009_2018":
            write_tif(n.astype("float32"), f"lst_valid_nights_{g}", r0, c0)
        log(f"rasters {g}")

    # ---------- 3. NDVI (MYD13A2, 16-day, 1 km) ----------
    nd_rows = []
    nd_dates = sorted(d for d in files["MYD13A2"] if int(d[:4]) in CONFIG["years"])
    for d in nd_dates:
        tiles = files["MYD13A2"][d]
        try:
            ndvi = mosaic(tiles, "1 km 16 days NDVI").astype("float32")
            rel = mosaic(tiles, "1 km 16 days pixel reliability")
        except Exception as e:
            log(f"NDVI {d} failed: {e}"); continue
        ok = (ndvi > -3000) & (rel <= 1)
        ndvi = np.where(ok, ndvi * 0.0001, np.nan)
        for name, (r, c) in px.items():
            nd_rows.append(dict(date=d, station=name, ndvi=ndvi[r, c], reliability=int(rel[r, c]),
                                ndvi_3x3_mean=float(np.nanmean(ndvi[r - 1:r + 2, c - 1:c + 2]))))
        if int(d[5:7]) in (5, 6, 7, 8):
            write_tif(ndvi[r0:r1, c0:c1], f"ndvi_{d.replace('-', '')}", r0, c0)
    with open(os.path.join(out, "data", "station_ndvi_16day.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(nd_rows[0].keys())); wr.writeheader(); wr.writerows(nd_rows)
    log("DONE")


def run_safe():
    try:
        run()
    except Exception:
        log("ERROR\n" + traceback.format_exc())


if __name__ == "__main__":
    run_safe()
