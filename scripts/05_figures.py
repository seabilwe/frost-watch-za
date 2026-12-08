"""
05_figures.py — static figures (PNG) for the write-up / website, plus the stations GeoPackage.

Usage: python 05_figures.py outputs/rasters data/boundaries.gpkg outputs/results docs
Requires: rasterio, geopandas, matplotlib, pandas, numpy
"""
import sys, os, json, numpy as np, pandas as pd, geopandas as gpd, rasterio
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

R, DSHP, OUT, FIG = sys.argv[1:5]
os.makedirs(FIG, exist_ok=True)
INK, INK2, GRID = '#191919', '#666666', '#d9d9d9'
S1, S2, S3 = '#257de0', '#f47230', '#00b894'      # categorical slots 1-3 (validated all-pairs)
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.edgecolor': GRID, 'axes.labelcolor': INK2,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.titlecolor': INK, 'axes.titlesize': 10,
                     'axes.titleweight': 'bold', 'figure.dpi': 200, 'savefig.bbox': 'tight'})

dm = gpd.read_file(DSHP, layer='districts').to_crs(32735)
STN = {"Bloemfontein": (-29.103, 26.298, 1354), "Bethlehem": (-28.249, 28.334, 1689), "Fauresmith": (-29.753, 25.317, 1387),
       "Frankfort": (-27.267, 28.495, 1509), "Kroonstad": (-27.666, 27.313, 1440), "Ficksburg": (-28.827, 27.904, 1628),
       "Welkom": (-27.994, 26.666, 1344), "Warden": (-27.961, 29.050, 1765), "Vrede": (-27.422, 29.160, 1674)}
stn = gpd.GeoDataFrame({'station': list(STN), 'elev_m': [v[2] for v in STN.values()]},
                       geometry=gpd.points_from_xy([v[1] for v in STN.values()], [v[0] for v in STN.values()]), crs=4326).to_crs(32735)

def read(name):
    with rasterio.open(os.path.join(R, name + '.tif')) as s:
        a = s.read(1, masked=True).astype(float).filled(np.nan); b = s.bounds
    return a, (b.left, b.right, b.bottom, b.top)

def basemap(ax, labels=True):
    dm.boundary.plot(ax=ax, color='#ffffff', linewidth=0.6)
    dm.dissolve().boundary.plot(ax=ax, color=INK, linewidth=0.8)
    stn.plot(ax=ax, color=INK, markersize=9, zorder=3)
    if labels:
        for _, r in stn.iterrows():
            ax.annotate(r.station, (r.geometry.x, r.geometry.y), xytext=(4, 3), textcoords='offset points', fontsize=7,
                        color=INK, path_effects=[matplotlib.patheffects.withStroke(linewidth=2, foreground='white')])
    ax.set_axis_off()
import matplotlib.patheffects
from shapely.geometry import LineString
seam = gpd.GeoSeries([LineString([(23.5, -30.0), (30.5, -30.0)])], crs=4326).to_crs(32735).intersection(dm.dissolve().geometry.iloc[0])
def draw_seam(ax, note=False):
    gpd.GeoSeries(seam).plot(ax=ax, color='#f47230', linewidth=1.0, linestyle=(0, (4, 2)), zorder=4)
    if note:
        b = seam.iloc[0].bounds
        ax.annotate('MODIS tile seam (30°S): fewer valid\nnights south of this line, see notes', (b[2], b[1]), xytext=(6, -2),
                    textcoords='offset points', fontsize=6.5, color='#b4541f', va='top')

def frost_panel(ax, name, title, labels=True):
    a, ext = read(name)
    im = ax.imshow(a, extent=ext, cmap='Blues', vmin=0, vmax=100, interpolation='nearest')
    basemap(ax, labels); draw_seam(ax, note=labels); ax.set_title(title, loc='left'); return im

# F1 — whole-winter frost map
fig, ax = plt.subplots(figsize=(7.2, 5.4))
im = frost_panel(ax, 'lst_frost_night_pct_jja_2009_2018', 'Share of clear winter nights with MODIS night LST below 0 °C\nJune–August, 2009–2018')
cb = fig.colorbar(im, ax=ax, shrink=0.6, pad=0.01); cb.set_label('% of cloud-free nights', color=INK2); cb.outline.set_visible(False)
fig.text(0.02, 0.06, 'Aqua MODIS MYD11A1 v6 night LST (~01:30), 1 km, QC-filtered. Districts in white; SAWS stations in black; orange dashes = tile seam.', fontsize=7, color=INK2)
fig.savefig(os.path.join(FIG, 'fig1_frost_nights_jja.png')); plt.close(fig)

# F2 — by month
fig, axs = plt.subplots(1, 3, figsize=(12, 4))
for ax, (k, t) in zip(axs, [('jun', 'June'), ('jul', 'July'), ('aug', 'August')]):
    im = frost_panel(ax, f'lst_frost_night_pct_{k}_2009_2018', t, labels=False)
cb = fig.colorbar(im, ax=axs, shrink=0.7, pad=0.01); cb.set_label('% of cloud-free nights with LST < 0 °C', color=INK2); cb.outline.set_visible(False)
fig.suptitle('Frost-night frequency by month, 2009–2018', x=0.02, ha='left', fontweight='bold', color=INK)
fig.savefig(os.path.join(FIG, 'fig2_frost_nights_by_month.png')); plt.close(fig)

# F3 — each winter
fig, axs = plt.subplots(2, 5, figsize=(13, 5.6))
for ax, y in zip(axs.flat, range(2009, 2019)):
    a, ext = read(f'lst_frost_night_pct_jja_{y}')
    im = ax.imshow(a, extent=ext, cmap='Blues', vmin=0, vmax=100, interpolation='nearest')
    dm.dissolve().boundary.plot(ax=ax, color=INK, linewidth=0.6); draw_seam(ax); ax.set_axis_off()
    ax.set_title(f'{y}  ·  mean {np.nanmean(a):.0f}%', loc='left', fontsize=9)
cb = fig.colorbar(im, ax=axs, shrink=0.6, pad=0.01); cb.set_label('% of clear nights with LST < 0 °C', color=INK2); cb.outline.set_visible(False)
fig.suptitle('Frost-night frequency, winter by winter (June–August)', x=0.02, ha='left', fontweight='bold', color=INK)
fig.savefig(os.path.join(FIG, 'fig3_frost_nights_each_winter.png')); plt.close(fig)

# F4 — mean night LST (diverging at 0 °C)
a, ext = read('lst_night_mean_c_jja_2009_2018')
fig, ax = plt.subplots(figsize=(7.2, 6))
im = ax.imshow(a, extent=ext, cmap='RdBu_r', norm=TwoSlopeNorm(0, -6, 8), interpolation='nearest')
basemap(ax); draw_seam(ax, note=True); ax.set_title('Mean night land surface temperature, June–August 2009–2018', loc='left')
cb = fig.colorbar(im, ax=ax, shrink=0.6, pad=0.01); cb.set_label('°C (white = 0 °C)', color=INK2); cb.outline.set_visible(False)
fig.savefig(os.path.join(FIG, 'fig4_mean_night_lst.png')); plt.close(fig)

# F5 — LST vs screen Tmin
d = pd.read_csv(os.path.join(OUT, 'model_table_station_nights.csv')).dropna(subset=['lst_night_c', 'tmin'])
ag = json.load(open(os.path.join(OUT, 'lst_vs_tmin.json')))
fig, ax = plt.subplots(figsize=(5.6, 5))
hb = ax.hexbin(d.lst_night_c, d.tmin, gridsize=45, cmap='Blues', mincnt=1, linewidths=0.2)
lim = [-14, 18]; ax.plot(lim, lim, color=INK2, lw=1, ls=(0, (3, 3))); ax.text(15, 16.2, '1:1', color=INK2, fontsize=8)
xs = np.array(lim); ax.plot(xs, ag['intercept'] + ag['slope'] * xs, color=S2, lw=2)
ax.text(-13.5, 15.5, f"r = {ag['r']:.2f}, RMSE = {ag['rmse']:.1f} °C\nn = {ag['n']:,} station-nights", fontsize=8, color=INK, va='top')
ax.axhline(2, color=GRID, lw=1); ax.text(17.5, 2.3, 'frost threshold (2 °C)', ha='right', fontsize=7, color=INK2)
ax.set(xlim=lim, ylim=lim, xlabel='MODIS night LST at station pixel (°C)', ylabel='SAWS screen minimum temperature (°C)')
ax.set_title('Night LST vs screen Tmin, Jun–Aug 2009–2018', loc='left'); ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
cb = fig.colorbar(hb, ax=ax, shrink=0.7, pad=0.02); cb.set_label('station-nights', color=INK2); cb.outline.set_visible(False)
fig.savefig(os.path.join(FIG, 'fig5_lst_vs_tmin.png')); plt.close(fig)

# F6 — ROC (leave-one-station-out)
roc = pd.read_csv(os.path.join(OUT, 'roc_loso.csv')); perf = pd.read_csv(os.path.join(OUT, 'model_performance.csv'))
roc = roc[roc.response == 'frost_lt2']; perf = perf[perf.response == 'frost_lt2'].set_index('model')
fig, ax = plt.subplots(figsize=(5.4, 5))
spec = [('M0_thesis_replica_LST_FDD_GDD', S2, 'Thesis set-up: LST + FDD + GDD', (0, (4, 2))),
        ('M1_LST_only', S1, 'MODIS night LST only', '-'), ('M2_LST_elev_month', S3, 'LST + elevation + month', '-')]
for m, c, lab, ls in spec:
    r = roc[roc.model == m]; ax.plot(r.fpr, r.tpr, color=c, lw=2, ls=ls, label=f"{lab}  (AUC {perf.loc[m, 'station_cv_auc']:.2f})")
ax.plot([0, 1], [0, 1], color=GRID, lw=1)
ax.set(xlabel='False-positive rate (1 − specificity)', ylabel='True-positive rate (sensitivity)', xlim=(0, 1), ylim=(0, 1.01))
ax.set_title('Frost night (Tmin < 2 °C): tested on stations\nleft out of fitting', loc='left')
ax.legend(frameon=False, fontsize=7.5, loc='lower right'); ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
ax.text(0.97, 0.19, 'Dashed: FDD and GDD are calculated\nfrom Tmin, so the thesis set-up is\nperfect by construction', fontsize=7, color=INK2, ha='right', va='bottom')
fig.savefig(os.path.join(FIG, 'fig6_roc_loso.png')); plt.close(fig)

# F7 — frost nights per winter by station
sm = pd.read_csv(os.path.join(OUT, 'station_month_indices.csv'))
w = sm.groupby(['station', 'year'])[['frost_days_lt0', 'frost_days_lt2', 'afdd']].sum().groupby('station').mean()
w = w.sort_values('frost_days_lt0')
fig, ax = plt.subplots(figsize=(6.4, 4))
ax.barh(w.index, w.frost_days_lt0, color=S1, height=0.6)
for i, (s, v) in enumerate(w.frost_days_lt0.items()):
    ax.text(v + 0.8, i, f'{v:.0f}', va='center', fontsize=8, color=INK)
ax.set_xlabel('Nights per winter with screen Tmin < 0 °C (mean, Jun–Aug 2009–2018; 92 nights)')
ax.set_title('Air-frost nights per winter at the SAWS stations', loc='left')
for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
ax.tick_params(left=False); ax.grid(axis='x', color=GRID, lw=0.5); ax.set_axisbelow(True)
fig.savefig(os.path.join(FIG, 'fig7_station_frost_nights.png')); plt.close(fig)

# stations GeoPackage with statistics
bias = pd.read_csv(os.path.join(OUT, 'lst_vs_tmin_by_station.csv')).set_index('station')
g = stn.set_index('station').join(w.round(1)).join(bias.rename(columns={'r': 'lst_tmin_r', 'bias': 'lst_minus_tmin_c',
                                                                         'valid_share': 'clear_night_share', 'n': 'n_clear_nights'}))
g = g.rename(columns={'frost_days_lt0': 'frost_nights_lt0_per_winter', 'frost_days_lt2': 'frost_nights_lt2_per_winter',
                      'afdd': 'afdd_per_winter'}).reset_index()
VEC = os.path.join(os.path.dirname(os.path.abspath(OUT)), 'vector'); os.makedirs(VEC, exist_ok=True)
g.to_file(os.path.join(VEC, 'saws_stations_frost_stats.gpkg'), layer='stations', driver='GPKG')
print(g.drop(columns='geometry').round(2).to_string()); print('figures ->', FIG)
