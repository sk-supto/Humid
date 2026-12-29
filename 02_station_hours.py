"""Quality control of station reports and join to the ERA5-Land reference (Text S3; Eq. 3 of the article).

Output: data/derived/station_hours.csv.gz, station_seasons.csv, station_hours_dhaka.csv.gz
Times are UTC; 06 UTC is 12:00 and 09 UTC is 15:00 Bangladesh Standard Time.
"""
import numpy as np, pandas as pd
from indices import INP, OUT, heat_index, wet_bulb

GOOD = set('0145')
LAST_YEAR = 2024                              # 2025 is used only in a sensitivity analysis


def parse(field):
    a = field.fillna('+9999,9').str.split(',')
    return pd.to_numeric(a.str[0].where(a.str[0] != '+9999'), errors='coerce') / 10, a.str[1]


def clean(d, hours):
    d = d.copy(); d['ts'] = pd.to_datetime(d.DATE); d['hr'] = d.ts.dt.round('h')
    d = d[((d.ts - d.hr).abs() <= pd.Timedelta(minutes=10)) & d.hr.dt.hour.isin(hours) & d.hr.dt.month.isin([3, 4, 5])
          & (d.hr.dt.year <= LAST_YEAR)].copy()
    d['T'], tq = parse(d.TMP); d['Td'], dq = parse(d.DEW)
    d = d[tq.isin(GOOD) & dq.isin(GOOD) & d['T'].notna() & d.Td.notna() & (d.Td <= d['T'])].copy()
    d['pref'] = np.where(d.REPORT_TYPE.str.strip() == 'FM-12', 0, 1); d['dmin'] = (d.ts - d.hr).abs()
    d['site'] = d.STATION.str[:6] + '-' + d.STATION.str[6:]
    d = d.sort_values(['site', 'pref', 'dmin'], kind='stable').drop_duplicates(['site', 'hr'])
    d['h'] = d.hr.dt.hour
    for v in ('T', 'Td'):                     # five standard deviations by station and hour
        g = d.groupby(['site', 'h'])[v]
        d = d[((d[v] - g.transform('mean')) / g.transform('std')).abs().fillna(0) <= 5]
    return d[['site', 'hr', 'h', 'T', 'Td']].sort_values(['site', 'hr'])


raw = pd.read_csv(INP / 'isd_reports_05_11utc_2003_2025.csv.gz', dtype=str)
st = clean(raw, [6, 9])
ref = pd.read_csv(INP / 'era5land_reference_hourly.csv.gz'); ref = ref[ref.type == 'station'].copy()
ref['hr'] = pd.to_datetime(ref.time_utc, format='%Y-%m-%d %H')
x = st.merge(ref[['site', 'hr', 'T_ref', 'Td_ref']], on=['site', 'hr'], how='left')
tdr = np.minimum(x.Td_ref, x.T_ref)
x['A_HI'] = heat_index(x['T'], x.Td) - heat_index(x.T_ref, tdr)
x['A_WB'] = wet_bulb(x['T'], x.Td) - wet_bulb(x.T_ref, tdr)
x['A_T'] = x['T'] - x.T_ref; x['A_Td'] = x.Td - x.Td_ref
x['year'] = x.hr.dt.year
x.to_csv(OUT / 'station_hours.csv.gz', index=False)
s = x.groupby(['site', 'h', 'year']).hr.nunique().rename('valid_days').reset_index(); s['eligible'] = s.valid_days >= 55
s.to_csv(OUT / 'station_seasons.csv', index=False)
clean(raw[raw.STATION.isin(['41923099999', '41922099999'])], [6, 7, 8, 9, 10]).to_csv(OUT / 'station_hours_dhaka.csv.gz', index=False)
print('station-hours', len(x))
