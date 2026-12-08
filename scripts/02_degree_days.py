"""
02_degree_days.py — corrected degree-day indices from SAWS daily Tmin/Tmax.

Corrections versus the 2020 dissertation (Table 3, Equations 1-4):
  * FDD  = max(0, Tbase - Tmin), Tbase = 2 degC   (was Tmin - Tbase, which also counted warm days)
  * AFDD = sum of daily FDD over the month         (larger = more / harsher frost)
  * GDD  = max(0, (Tmax + Tmin)/2 - Tbase)         (was un-floored, so negative 'growth')
           Tbase = 10 degC (maize, as in the thesis) and 0 degC (winter wheat, added)
  * HDD  = max(0, 19 - Tavg)                       (sign was reversed)
  * Frost days counted from REAL nights (the thesis classed 10-year day-of-month averages).

Usage: python 02_degree_days.py stations_daily.csv out_dir
"""
import sys, os, pandas as pd, numpy as np

def indices(df, frost_base=2.0):
    d = df.copy()
    d['tavg'] = (d.tmax + d.tmin) / 2
    d['fdd'] = np.maximum(0, frost_base - d.tmin)
    d['gdd10'] = np.maximum(0, d.tavg - 10)
    d['gdd0'] = np.maximum(0, d.tavg - 0)
    d['hdd19'] = np.maximum(0, 19 - d.tavg)
    d['frost_lt0'] = d.tmin < 0
    d['frost_lt2'] = d.tmin < 2
    return d

if __name__ == '__main__':
    src, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
    d = pd.read_csv(src, parse_dates=['date'])
    d = d[d.date.dt.year.between(2009, 2018) & d.date.dt.month.isin([6, 7, 8])]
    d = indices(d)
    d['year'], d['month'] = d.date.dt.year, d.date.dt.month
    d.to_csv(os.path.join(out, 'station_daily_indices.csv'), index=False)
    agg = dict(afdd=('fdd', 'sum'), agdd10=('gdd10', 'sum'), agdd0=('gdd0', 'sum'), ahdd19=('hdd19', 'sum'),
               frost_days_lt0=('frost_lt0', 'sum'), frost_days_lt2=('frost_lt2', 'sum'),
               tmin_mean=('tmin', 'mean'), tmin_abs=('tmin', 'min'), n_days=('tmin', 'count'))
    sm = d.groupby(['station', 'year', 'month']).agg(**agg).reset_index()
    sm.to_csv(os.path.join(out, 'station_month_indices.csv'), index=False)
    # 10-year monthly means per station (comparable with thesis Tables 13-18)
    clim = sm.groupby(['station', 'month']).mean(numeric_only=True).drop(columns='year').round(1)
    clim.to_csv(os.path.join(out, 'station_month_indices_10yr_mean.csv'))
    print(clim[['afdd', 'agdd10', 'agdd0', 'frost_days_lt0', 'frost_days_lt2', 'tmin_mean']].unstack('month').to_string())
