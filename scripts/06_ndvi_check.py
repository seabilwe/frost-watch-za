"""
06_ndvi_check.py — does winter NDVI at the stations respond to frost?

The dissertation's 'frost damage' model used NDVI as a predictor of frost nights, which cannot show damage.
Here the question is turned the right way round: within each winter, is the NDVI decline from the early-June
composite to the late-August composite larger in winters/stations with more frost (higher AFDD)?
Station pixels are not necessarily cropland, so this is an exploratory check only.

Usage: python 06_ndvi_check.py station_ndvi_16day.csv station_month_indices.csv out_dir
"""
import sys, os, numpy as np, pandas as pd
from scipy.stats import spearmanr

nd_csv, idx_csv, out = sys.argv[1:4]
nd = pd.read_csv(nd_csv, parse_dates=['date'])
nd['year'] = nd.date.dt.year
nd['v'] = nd.ndvi_3x3_mean
first = nd[nd.date.dt.month == 6].sort_values('date').groupby(['station', 'year']).v.first()
last = nd[nd.date.dt.month == 8].sort_values('date').groupby(['station', 'year']).v.last()
dn = (last - first).rename('ndvi_change_jun_to_aug')
ix = pd.read_csv(idx_csv).groupby(['station', 'year'])[['afdd', 'frost_days_lt0']].sum()
d = ix.join(dn).dropna().reset_index()
rho, p = spearmanr(d.afdd, d.ndvi_change_jun_to_aug)
# within-station (anomalies remove the station's own baseline)
d['afdd_anom'] = d.afdd - d.groupby('station').afdd.transform('mean')
d['dndvi_anom'] = d.ndvi_change_jun_to_aug - d.groupby('station').ndvi_change_jun_to_aug.transform('mean')
rho_w, p_w = spearmanr(d.afdd_anom, d.dndvi_anom)
d.round(4).to_csv(os.path.join(out, 'ndvi_change_vs_frost.csv'), index=False)
res = dict(n=len(d), mean_ndvi_change=d.ndvi_change_jun_to_aug.mean(), share_declining=(d.ndvi_change_jun_to_aug < 0).mean(),
           spearman_between=rho, p_between=p, spearman_within_station=rho_w, p_within_station=p_w)
pd.Series(res).round(4).to_csv(os.path.join(out, 'ndvi_change_vs_frost_summary.csv'))
print(pd.Series(res).round(3))
print(d.groupby('station')[['afdd', 'ndvi_change_jun_to_aug']].mean().round(3))
