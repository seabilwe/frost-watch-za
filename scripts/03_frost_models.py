"""
03_frost_models.py — logistic frost models, re-run without the 2020 errors.

Unit of analysis: one REAL station-night (9 SAWS stations x Jun-Aug 2009-2018), not the
10-year day-of-month averages used in the dissertation.

Response  : frost night = screen Tmin < 2 degC (the dissertation's definition, Moeletsi et al. 2016);
            sensitivity run with Tmin < 0 degC.
Models    : M0 'thesis replica'  LST + FDD + GDD   -> FDD/GDD are computed from Tmin, i.e. from the
                                                     answer itself; shown only to demonstrate the leakage.
            M1 LST only                            -> what MODIS alone can do.
            M2 LST + elevation + month             -> mappable (every input exists for every pixel).
Validation: leave-one-station-out (LOSO) and leave-one-year-out (LOYO). Reports AUC and, separately,
            overall accuracy / sensitivity / specificity (the thesis reported AUC as 'accuracy').
Odds ratios are exp(beta) with 90% and 95% CIs (Table 8 in the thesis did not satisfy OR = exp(beta)).

Usage: python 03_frost_models.py station_daily_indices.csv station_lst_daily.csv out_dir
Requires: pandas, numpy, statsmodels, scikit-learn
"""
import sys, os, json, numpy as np, pandas as pd
import statsmodels.api as sm
from sklearn.metrics import roc_auc_score, roc_curve, accuracy_score, brier_score_loss

def align_lst(ind, lst):
    """Pick the day offset between the MODIS file date and the SAWS Tmin date empirically."""
    best = None
    for lag in (-1, 0, 1):
        l = lst.copy(); l['date'] = l.date + pd.Timedelta(days=lag)
        m = ind.merge(l, on=['station', 'date']).dropna(subset=['lst_night_c', 'tmin'])
        r = np.corrcoef(m.lst_night_c, m.tmin)[0, 1]
        print(f'  LST file date {lag:+d} day vs SAWS Tmin date: r = {r:.3f} (n={len(m)})')
        if best is None or r > best[1]: best = (lag, r)
    return best

def fit(df, cols, y):
    df = df.dropna(subset=cols + [y])
    X = sm.add_constant(df[cols].astype(float))
    return sm.Logit(df[y].astype(int), X).fit(disp=0)

def cv(df, cols, y, group):
    df = df.dropna(subset=cols + [y])
    p = pd.Series(np.nan, index=df.index)
    for g in df[group].unique():
        tr, te = df[df[group] != g], df[df[group] == g]
        try:
            m = fit(tr, cols, y)
            p[te.index] = m.predict(sm.add_constant(te[cols].astype(float), has_constant='add'))
        except Exception:
            p[te.index] = np.nan
    ok = p.notna()
    yy, pp = df.loc[ok, y].astype(int), p[ok]
    pred = (pp >= 0.5).astype(int)
    tp = ((pred == 1) & (yy == 1)).sum(); tn = ((pred == 0) & (yy == 0)).sum()
    return dict(auc=roc_auc_score(yy, pp), accuracy=accuracy_score(yy, pred),
                sensitivity=tp / (yy == 1).sum(), specificity=tn / (yy == 0).sum(),
                brier=brier_score_loss(yy, pp), n=int(ok.sum())), pp

def hosmer_lemeshow(y, p, g=10):
    d = pd.DataFrame(dict(y=y, p=p)).sort_values('p')
    d['bin'] = pd.qcut(d.p.rank(method='first'), g, labels=False)
    t = d.groupby('bin').agg(o=('y', 'sum'), e=('p', 'sum'), n=('y', 'size'))
    stat = (((t.o - t.e) ** 2) / (t.e * (1 - t.e / t.n))).sum()
    from scipy.stats import chi2
    return stat, 1 - chi2.cdf(stat, g - 2)

def or_table(m, scale=None):
    scale = scale or {}
    rows = []
    for k in m.params.index:
        if k == 'const': continue
        s = scale.get(k, 1.0)
        b, se = m.params[k] * s, m.bse[k] * s
        rows.append(dict(variable=k + (f' (per {s:g})' if s != 1 else ''), beta=b, se=se, p=m.pvalues[k],
                         OR=np.exp(b), OR_90_lo=np.exp(b - 1.645 * se), OR_90_hi=np.exp(b + 1.645 * se),
                         OR_95_lo=np.exp(b - 1.96 * se), OR_95_hi=np.exp(b + 1.96 * se)))
    return pd.DataFrame(rows)

if __name__ == '__main__':
    ind_csv, lst_csv, out = sys.argv[1:4]; os.makedirs(out, exist_ok=True)
    ind = pd.read_csv(ind_csv, parse_dates=['date'])
    lst = pd.read_csv(lst_csv, parse_dates=['date'])
    lst = lst[lst.good == True][['station', 'date', 'lst_night_c', 'view_time_h']]
    print('Aligning MODIS night LST with SAWS Tmin dates:')
    lag, r = align_lst(ind, lst)
    lst['date'] = lst.date + pd.Timedelta(days=lag)
    d = ind.merge(lst, on=['station', 'date'], how='left')
    d['has_lst'] = d.lst_night_c.notna()
    print(f'Using lag {lag:+d}; valid LST nights {d.has_lst.sum()} / {len(d)} ({d.has_lst.mean():.0%})')
    d['elev_100m'] = d.elev_m / 100
    for mth in (7, 8): d[f'm{mth}'] = (d.month == mth).astype(int)
    m_ = d[d.has_lst].copy()

    # LST vs Tmin agreement
    lin = sm.OLS(m_.tmin, sm.add_constant(m_.lst_night_c)).fit()
    agree = dict(r=float(np.corrcoef(m_.lst_night_c, m_.tmin)[0, 1]), r2=float(lin.rsquared),
                 intercept=float(lin.params.iloc[0]), slope=float(lin.params.iloc[1]),
                 rmse=float(np.sqrt(lin.mse_resid)), mean_lst_minus_tmin=float((m_.lst_night_c - m_.tmin).mean()),
                 lag_days=int(lag), valid_share=float(d.has_lst.mean()), n=int(len(m_)))
    per_stn = m_.groupby('station').apply(lambda g: pd.Series(dict(
        r=np.corrcoef(g.lst_night_c, g.tmin)[0, 1], bias=(g.lst_night_c - g.tmin).mean(), n=len(g),
        valid_share=d[d.station == g.name].has_lst.mean()))).round(3)
    per_stn.to_csv(os.path.join(out, 'lst_vs_tmin_by_station.csv'))

    models = {'M0_thesis_replica_LST_FDD_GDD': ['lst_night_c', 'fdd', 'gdd10'],
              'M1_LST_only': ['lst_night_c'],
              'M2_LST_elev_month': ['lst_night_c', 'elev_100m', 'm7', 'm8']}
    res, ors, preds = [], [], {}
    for y in ('frost_lt2', 'frost_lt0'):
        for name, cols in models.items():
            row = dict(response=y, model=name, prevalence=m_[y].mean())
            try:
                full = fit(m_, cols, y)
                row.update(aic=full.aic, pseudo_r2=full.prsquared, n=int(full.nobs))
                yy_ = m_.dropna(subset=cols)[y].astype(int).values
                hl, hlp = hosmer_lemeshow(yy_, np.asarray(full.predict()))
                row.update(hl_stat=hl, hl_p=hlp)
                t = or_table(full); t.insert(0, 'model', name); t.insert(0, 'response', y); ors.append(t)
                if name == 'M1_LST_only':
                    row['lst_threshold_p50_c'] = -full.params['const'] / full.params['lst_night_c']
            except Exception as e:
                row['fit_note'] = f'{type(e).__name__}: {e}'
            for grp in ('station', 'year'):
                try:
                    s, pp = cv(m_, cols, y, grp)
                    row.update({f'{grp}_cv_{k}': v for k, v in s.items()})
                    if grp == 'station': preds[(y, name)] = pp
                except Exception as e:
                    row[f'{grp}_cv_note'] = str(e)
            res.append(row)
    res = pd.DataFrame(res); ors = pd.concat(ors)
    # per-month models (as in the thesis: June, July, August separately) — M1 and M2 without month terms
    mon = []
    for mth in (6, 7, 8):
        sub = m_[m_.month == mth]
        for name, cols in {'M1_LST_only': ['lst_night_c'], 'M2_LST_elev': ['lst_night_c', 'elev_100m']}.items():
            s, _ = cv(sub, cols, 'frost_lt2', 'station')
            mon.append(dict(month=mth, model=name, prevalence=sub.frost_lt2.mean(), **s))
    mon = pd.DataFrame(mon)

    res.round(4).to_csv(os.path.join(out, 'model_performance.csv'), index=False)
    ors.round(4).to_csv(os.path.join(out, 'model_odds_ratios.csv'), index=False)
    mon.round(4).to_csv(os.path.join(out, 'model_performance_by_month.csv'), index=False)
    json.dump(agree, open(os.path.join(out, 'lst_vs_tmin.json'), 'w'), indent=1)
    # ROC curves (LOSO) for plotting
    roc = []
    for (y, name), pp in preds.items():
        pp = pp.dropna(); yy = m_.loc[pp.index, y].astype(int); fpr, tpr, _ = roc_curve(yy, pp.dropna())
        roc += [dict(response=y, model=name, fpr=a, tpr=b) for a, b in zip(fpr, tpr)]
    pd.DataFrame(roc).to_csv(os.path.join(out, 'roc_loso.csv'), index=False)
    d.to_csv(os.path.join(out, 'model_table_station_nights.csv'), index=False)

    pd.set_option('display.width', 250)
    print('\nLST vs Tmin:', json.dumps({k: round(v, 3) if isinstance(v, float) else v for k, v in agree.items()}))
    print(per_stn)
    cols = ['response', 'model', 'prevalence', 'aic', 'station_cv_auc', 'station_cv_accuracy', 'station_cv_sensitivity',
            'station_cv_specificity', 'year_cv_auc', 'hl_p', 'lst_threshold_p50_c', 'fit_note']
    print(res[[c for c in cols if c in res]].round(3).to_string())
    print(ors.round(3).to_string())
    print(mon.round(3).to_string())
