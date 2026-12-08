"""
07_web_export.py — everything the FROST-WATCH ZA story map needs, in web/.

Rasters are warped to Web Mercator (EPSG:3857) on one shared 1 km grid and packed three layers per
lossless RGB PNG (alpha always 255, so the browser never alters the values). The page reads the pixels
back with a canvas, so it can recolour, animate, compare and query any pixel with no server.

Encoding (255 = no data in every layer):
  frost-night %          0-100 as is
  mean night LST (degC)  round((LST + 20) * 5)    -> 0.2 degC steps, -20 to +30.8 degC
  valid nights           round(n / 4)             -> 0-230 (x4 = nights)

Only aggregated statistics go into the JSON files. No daily SAWS record is published (licence).

Usage: python 07_web_export.py   (run from the project folder; needs rasterio, geopandas, pandas, numpy, pillow)
"""
import os, json, numpy as np, pandas as pd, geopandas as gpd, rasterio
from rasterio.warp import calculate_default_transform, reproject, Resampling
from rasterio.transform import array_bounds
from pyproj import Transformer
from PIL import Image
from shapely.geometry import LineString

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(ROOT, 'outputs', 'rasters'); RES = os.path.join(ROOT, 'outputs', 'results'); WEB = os.path.join(ROOT, 'web')
os.makedirs(WEB, exist_ok=True)
YEARS = list(range(2009, 2019))

# ---------- common Web Mercator grid ----------
with rasterio.open(os.path.join(R, 'lst_frost_night_pct_jja_2009_2018.tif')) as src:
    T, W, Hh = calculate_default_transform(src.crs, 'EPSG:3857', src.width, src.height, *src.bounds, resolution=1000)
    SRC_CRS = src.crs

def warp(name):
    with rasterio.open(os.path.join(R, name + '.tif')) as src:
        a = src.read(1).astype('float32'); nd = src.nodata
        a[a == nd] = np.nan
        out = np.full((Hh, W), np.nan, 'float32')
        reproject(a, out, src_transform=src.transform, src_crs=src.crs, dst_transform=T, dst_crs='EPSG:3857',
                  resampling=Resampling.nearest, src_nodata=np.nan, dst_nodata=np.nan)
    return out

def enc_pct(a): return np.where(np.isfinite(a), np.clip(np.round(a), 0, 100), 255).astype('uint8')
def enc_lst(a): return np.where(np.isfinite(a), np.clip(np.round((a + 20) * 5), 0, 254), 255).astype('uint8')
def enc_n(a):   return np.where(np.isfinite(a), np.clip(np.round(a / 4), 0, 254), 255).astype('uint8')

layers = {
    'frost_jja': enc_pct(warp('lst_frost_night_pct_jja_2009_2018')),
    'frost_jun': enc_pct(warp('lst_frost_night_pct_jun_2009_2018')),
    'frost_jul': enc_pct(warp('lst_frost_night_pct_jul_2009_2018')),
    'frost_aug': enc_pct(warp('lst_frost_night_pct_aug_2009_2018')),
    'lst_jja': enc_lst(warp('lst_night_mean_c_jja_2009_2018')),
    'valid_jja': enc_n(warp('lst_valid_nights_jja_2009_2018')),
}
for y in YEARS:
    layers[f'frost_{y}'] = enc_pct(warp(f'lst_frost_night_pct_jja_{y}'))
names = list(layers)
packs = []
for i in range(0, len(names), 3):
    trio = names[i:i + 3]
    rgb = np.full((Hh, W, 3), 255, 'uint8')
    for k, n in enumerate(trio): rgb[..., k] = layers[n]
    fn = f'pack{i // 3}.png'
    Image.fromarray(rgb, 'RGB').save(os.path.join(WEB, fn), optimize=True)
    packs.append(dict(src=fn, layers=trio))

x0, y0, x1, y1 = array_bounds(Hh, W, T)  # west, south, east, north in metres
to_ll = Transformer.from_crs(3857, 4326, always_xy=True)
lon0, lat0 = to_ll.transform(x0, y0); lon1, lat1 = to_ll.transform(x1, y1)

# ---------- province statistics per layer (for charts) ----------
def mean_of(code):
    v = layers[code].astype(float); v[layers[code] == 255] = np.nan; return float(np.nanmean(v))
province = dict(winters={y: round(mean_of(f'frost_{y}'), 1) for y in YEARS},
                months={m: round(mean_of(f'frost_{m}'), 1) for m in ('jun', 'jul', 'aug')},
                jja=round(mean_of('frost_jja'), 1))
# frost-night % histogram for the legend
hist = np.bincount(layers['frost_jja'][layers['frost_jja'] != 255] // 5, minlength=21)[:21].tolist()

# ---------- vectors ----------
bnd = os.path.join(ROOT, 'data', 'boundaries.gpkg')
fs = gpd.read_file(bnd, layer='free_state').to_crs(4326)
dm = gpd.read_file(bnd, layer='districts').to_crs(4326)
fs['geometry'] = fs.geometry.simplify(0.003); dm['geometry'] = dm.geometry.simplify(0.003)
dm = dm[['DISTRICT_N', 'geometry']].rename(columns={'DISTRICT_N': 'name'})
seam = gpd.GeoDataFrame(geometry=[LineString([(23.5, -30), (30.5, -30)]).intersection(fs.geometry.iloc[0])], crs=4326)
fs[['geometry']].to_file(os.path.join(WEB, 'free_state.geojson'), driver='GeoJSON', COORDINATE_PRECISION=4)
dm.to_file(os.path.join(WEB, 'districts.geojson'), driver='GeoJSON', COORDINATE_PRECISION=4)
seam.to_file(os.path.join(WEB, 'seam.geojson'), driver='GeoJSON', COORDINATE_PRECISION=4)

# ---------- stations (aggregates only) ----------
stn = gpd.read_file(os.path.join(ROOT, 'outputs', 'vector', 'saws_stations_frost_stats.gpkg')).to_crs(4326)
sm = pd.read_csv(os.path.join(RES, 'station_month_indices.csv'))
yr = sm.groupby(['station', 'year'])[['frost_days_lt0', 'frost_days_lt2', 'afdd']].sum().reset_index()
mo = sm.groupby(['station', 'month'])[['frost_days_lt0', 'frost_days_lt2', 'afdd', 'tmin_mean']].mean().reset_index()
to_m = Transformer.from_crs(4326, 3857, always_xy=True)
stations = []
for _, r in stn.iterrows():
    s = r.station; lon, lat = r.geometry.x, r.geometry.y
    mx, my = to_m.transform(lon, lat); col = int((mx - x0) / 1000); row = int((y1 - my) / 1000)
    pix = int(layers['frost_jja'][row, col]) if 0 <= row < Hh and 0 <= col < W else None
    stations.append(dict(
        name=s, lat=round(lat, 4), lon=round(lon, 4), elev=int(r.elev_m),
        frost0=round(r.frost_nights_lt0_per_winter, 1), frost2=round(r.frost_nights_lt2_per_winter, 1),
        afdd=round(r.afdd_per_winter, 0), r=round(r.lst_tmin_r, 2), bias=round(r.lst_minus_tmin_c, 1),
        clear=round(r.clear_night_share, 2), pixel_frost=pix,
        winters={int(y): int(v) for y, v in yr[yr.station == s][['year', 'frost_days_lt0']].values},
        months={int(m): round(v, 1) for m, v in mo[mo.station == s][['month', 'frost_days_lt0']].values},
        tmin_mean={int(m): round(v, 1) for m, v in mo[mo.station == s][['month', 'tmin_mean']].values}))

# ---------- models ----------
perf = pd.read_csv(os.path.join(RES, 'model_performance.csv'))
ors = pd.read_csv(os.path.join(RES, 'model_odds_ratios.csv'))
roc = pd.read_csv(os.path.join(RES, 'roc_loso.csv'))
pm = pd.read_csv(os.path.join(RES, 'model_performance_by_month.csv'))
curves = {}
for (resp, mdl), g in roc.groupby(['response', 'model']):
    g = g.reset_index(drop=True); idx = np.unique(np.linspace(0, len(g) - 1, 120).astype(int))
    curves.setdefault(resp, {})[mdl] = [[round(a, 4), round(b, 4)] for a, b in g.loc[idx, ['fpr', 'tpr']].values]
# M1 coefficients for the what-if slider (refit quickly from the station-night table)
import statsmodels.api as sm_
tab = pd.read_csv(os.path.join(RES, 'model_table_station_nights.csv')).dropna(subset=['lst_night_c', 'tmin'])
coef = {}
for resp in ('frost_lt2', 'frost_lt0'):
    m = sm_.Logit(tab[resp].astype(int), sm_.add_constant(tab['lst_night_c'])).fit(disp=0)
    coef[resp] = dict(b0=round(float(m.params['const']), 4), b1=round(float(m.params['lst_night_c']), 4))
# LST vs Tmin as a 2-D histogram (aggregated, 1 degC bins)
bins = np.arange(-14, 19, 1)
H2, _, _ = np.histogram2d(tab.lst_night_c, tab.tmin, bins=[bins, bins])
agree = json.load(open(os.path.join(RES, 'lst_vs_tmin.json')))
models = dict(
    performance=perf.round(3).fillna('').to_dict('records'),
    odds_ratios=ors.round(3).to_dict('records'),
    by_month=pm.round(3).to_dict('records'),
    roc=curves, coef=coef,
    hist2d=dict(edges=bins.tolist(), counts=H2.astype(int).tolist()),
    agreement={k: (round(v, 3) if isinstance(v, float) else v) for k, v in agree.items()})

# ---------- NDVI vs frost ----------
nd = pd.read_csv(os.path.join(RES, 'ndvi_change_vs_frost.csv'))
nds = pd.read_csv(os.path.join(RES, 'ndvi_change_vs_frost_summary.csv'), index_col=0).iloc[:, 0].to_dict()
ndvi = dict(points=nd[['station', 'year', 'afdd', 'ndvi_change_jun_to_aug']].round(3).values.tolist(),
            summary={k: round(float(v), 3) for k, v in nds.items()})

manifest = dict(
    grid=dict(width=W, height=Hh, res_m=1000, merc=[x0, y0, x1, y1],
              bounds=[[round(lat0, 6), round(lon0, 6)], [round(lat1, 6), round(lon1, 6)]]),
    packs=packs, encoding=dict(frost='pct', lst='(v/5)-20', valid='v*4', nodata=255),
    province=province, hist_frost_jja_5pct=hist, years=YEARS)
json.dump(manifest, open(os.path.join(WEB, 'manifest.json'), 'w'), indent=1)
json.dump(stations, open(os.path.join(WEB, 'stations.json'), 'w'))
def clean(o):  # the 2020 set-up separates perfectly, so its odds ratios are infinite: not valid JSON
    if isinstance(o, float): return o if np.isfinite(o) else None
    if isinstance(o, dict): return {k: clean(v) for k, v in o.items()}
    if isinstance(o, list): return [clean(v) for v in o]
    return o
json.dump(clean(models), open(os.path.join(WEB, 'models.json'), 'w'), allow_nan=False)
json.dump(ndvi, open(os.path.join(WEB, 'ndvi.json'), 'w'))
print(json.dumps(dict(grid=manifest['grid'], packs=packs, province=province, coef=coef), indent=1))
for f in sorted(os.listdir(WEB)): print(f, os.path.getsize(os.path.join(WEB, f)))
