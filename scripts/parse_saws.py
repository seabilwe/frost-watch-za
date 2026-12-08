"""Parse SAWS daily climate extracts into one tidy table (station, date, tmin, tmax).

Handles two layouts found in the original project folder:
  * SAWS block extracts: a header line per station-year
    ('Daily Minimum Temperature (C) Data for station [id] - NAME lat lon elev m year'),
    then a Day x JAN..DEC grid. Any sheet, any number of blocks.
  * Per-station workbooks (one sheet per station; Year, Day, JAN..DEC columns).
Usage: python parse_saws.py out.csv file1.xls[x] [file2 ...]
"""
import re, sys, pandas as pd, numpy as np

HDR = re.compile(r"Daily (Minimum|Maximum) Temperature.*station \[([\w ]+)\] - (.+?)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(\d+) m\s+(\d{4})")
MONTHS = ['JAN','FEB','MAR','APR','MAY','JUN','JUL','AUG','SEP','OCT','NOV','DEC']
# SAWS names -> short names used in this project (the thesis spelt Vrede as 'Verde')
NAMES = {'BLOEMFONTEIN WO':'Bloemfontein','BETHLEHEM WO':'Bethlehem','FAURESMITH':'Fauresmith',
         'FRANKFORT - TNK':'Frankfort','KROONSTAD':'Kroonstad','FICKSBURG':'Ficksburg','WELKOM':'Welkom',
         'WARDEN':'Warden','WARDEN-HERITAGE':'Warden','WARDEN - HERITAGE':'Warden','VREDE':'Vrede','VERDE':'Vrede'}

def num(v):
    return pd.to_numeric(v, errors='coerce')

def blocks(df, src):
    out, col0 = [], df[0].map(str)
    i = 0
    while i < len(df):
        m = HDR.search(col0.iat[i])
        if not m: i += 1; continue
        kind, sid, name, lat, lon, elev, yr = m.groups()
        var = 'tmin' if kind == 'Minimum' else 'tmax'
        j = i + 1
        while j < len(df) and col0.iat[j].strip() != 'Day': j += 1
        k = j + 1
        while k < len(df) and not HDR.search(col0.iat[k]):
            d = num(df.iat[k, 0])
            if pd.notna(d) and 1 <= d <= 31:
                for mi in range(12):
                    v = num(df.iat[k, mi + 1])
                    if pd.notna(v):
                        try: out.append((NAMES.get(name.strip(), name.strip().title()), float(lat), float(lon), int(elev),
                                         pd.Timestamp(int(yr), mi + 1, int(d)), var, float(v), src))
                        except ValueError: pass
            k += 1
        i = k
    return out

def per_station(df, sheet, var, src):
    df = df.copy(); df.columns = [str(c).strip().upper() for c in df.iloc[0]]; df = df.iloc[1:]
    if 'YEAR' not in df.columns: return []
    df['YEAR'] = num(df['YEAR']).ffill(); out = []
    for _, r in df[num(df['DAY']).between(1, 31)].iterrows():
        for mi, m in enumerate(MONTHS):
            v = num(r.get(m))
            if pd.notna(v):
                try: out.append((NAMES.get(sheet.strip().upper(), sheet.strip()), np.nan, np.nan, np.nan,
                                 pd.Timestamp(int(r['YEAR']), mi + 1, int(r['DAY'])), var, float(v), src))
                except ValueError: pass
    return out

if __name__ == '__main__':
    out_csv, files = sys.argv[1], sys.argv[2:]
    rows = []
    for f in files:
        for sheet, df in pd.read_excel(f, sheet_name=None, header=None).items():
            b = blocks(df, f.split('/')[-1])
            if b: rows += b
            else:
                var = 'tmin' if 'Minimum' in f else 'tmax'
                rows += per_station(df, sheet, var, f.split('/')[-1])
    t = pd.DataFrame(rows, columns=['station','lat','lon','elev_m','date','var','value','source'])
    # SAWS block extracts first (they carry metadata); per-station books only fill gaps
    t['prio'] = t.source.map(lambda s: 1 if 'Minimum Temps' in s and 'Free State' in s else 0)
    t = t.sort_values('prio').drop_duplicates(['station','date','var'])
    meta = t.dropna(subset=['lat']).groupby('station')[['lat','lon','elev_m']].first()
    w = t.pivot_table(index=['station','date'], columns='var', values='value').reset_index().merge(meta, on='station', how='left')
    keep = ['Bloemfontein','Bethlehem','Fauresmith','Frankfort','Kroonstad','Ficksburg','Welkom','Warden','Vrede']
    w = w[w.station.isin(keep)]
    w.to_csv(out_csv, index=False)
    print(w.groupby('station').agg(n=('date','size'), first=('date','min'), last=('date','max'),
                                   tmin=('tmin','count'), tmax=('tmax','count'), lat=('lat','first'), elev=('elev_m','first')))
