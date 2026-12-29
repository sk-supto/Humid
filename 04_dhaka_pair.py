"""Dhaka station pair: contrasts, their change with background moisture, and hourly break-even accounting (Fig. 5).

Differences are Tejgaon (419230) minus Hazrat Shahjalal International Airport (419220).
Output: data/derived/dhaka_pair_hours.csv, dhaka_contrasts.csv, dhaka_breakeven_hours.csv
"""
import numpy as np, pandas as pd
from scipy.optimize import brentq
from indices import INP, OUT, heat_index, wet_bulb

TJ, AP = '419230-99999', '419220-99999'; VARS = ('T', 'Td', 'HI', 'WB')
s = pd.read_csv(OUT / 'station_hours_dhaka.csv.gz', parse_dates=['hr'])
pr = s[s.site == TJ].drop(columns='site').merge(s[s.site == AP].drop(columns='site'), on=['hr', 'h'], suffixes=('_tj', '_ap'))
r = pd.read_csv(INP / 'era5land_reference_hourly.csv.gz'); r = r[r.site == TJ].copy(); r['hr'] = pd.to_datetime(r.time_utc, format='%Y-%m-%d %H')
r['h'] = r.hr.dt.hour; r['doy'] = r.hr.dt.dayofyear; r['Td_ref'] = np.minimum(r.Td_ref, r.T_ref)
thr = {(h, d): np.percentile(g[(g.doy - d).abs() <= 7].T_ref, 75) for h, g in r.groupby('h') for d in range(60, 153)}
r['hot'] = r.T_ref >= [thr[(h, d)] for h, d in zip(r.h, r.doy)]
pr = pr.merge(r[['hr', 'T_ref', 'Td_ref', 'hot', 'doy']], on='hr')
for k in ('tj', 'ap'):
    pr[f'HI_{k}'] = heat_index(pr[f'T_{k}'], pr[f'Td_{k}']); pr[f'WB_{k}'] = wet_bulb(pr[f'T_{k}'], pr[f'Td_{k}'])
for v in VARS: pr[f'd_{v}'] = pr[f'{v}_tj'] - pr[f'{v}_ap']
pr['regime'] = np.select([pr.Td_ref < 20, pr.Td_ref >= 24], ['dry', 'humid'], 'mid'); pr['date'] = pr.hr.dt.normalize()
pr.to_csv(OUT / 'dhaka_pair_hours.csv', index=False)

hot = pr[pr.hot & pr.regime.isin(['dry', 'humid'])].copy()
hd = np.sort(pr[pr.hot].date.unique()); ep = np.cumsum(np.r_[1, np.diff(hd).astype('timedelta64[D]').astype(int) > 1])
hot['episode'] = hot.date.map(dict(zip(hd, ep)))
print('paired hours', len(pr), '| hot hours', len(hot), '| episodes', hot.episode.nunique(), hot.regime.value_counts().to_dict())


def design(d, humid=None, h9=None, inter=False):
    hu = (d.regime == 'humid').astype(float).to_numpy() if humid is None else np.full(len(d), float(humid))
    h = (d.h == 9).astype(float).to_numpy()
    cols = [np.ones(len(d)), hu, h] + ([hu * h] if inter else []) + [d.T_ref.to_numpy() - 35, d.doy.to_numpy() - 106.0]
    return np.column_stack(cols)


def fit(d):
    A, A0, A1, Ai = design(d), design(d, 0).mean(0), design(d, 1).mean(0), design(d, inter=True); out = {}
    for v in VARS:
        y = d[f'd_{v}'].to_numpy(); b = np.linalg.lstsq(A, y, rcond=None)[0]; bi = np.linalg.lstsq(Ai, y, rcond=None)[0]
        out[v] = (A0 @ b, A1 @ b, b[1], bi[1] + bi[3], bi[1])
    return out


est = fit(hot); G = dict(list(hot.groupby('episode'))); eps = hot.episode.unique(); rng = np.random.default_rng(7); B = []
for _ in range(2000):
    z = pd.concat([G[e] for e in rng.choice(eps, len(eps))])
    if z.regime.nunique() == 2 and z.h.nunique() == 2: B.append(fit(z))
rows = []
for v in VARS:
    a = np.array([b[v] for b in B])
    for j, k in enumerate(('dry', 'humid', 'change', 'change at 15:00 BST', 'change at 12:00 BST')):
        rows.append(dict(variable=v, quantity=k, estimate=round(est[v][j], 2), lo95=round(np.percentile(a[:, j], 2.5), 2), hi95=round(np.percentile(a[:, j], 97.5), 2)))
R = pd.DataFrame(rows); R.to_csv(OUT / 'dhaka_contrasts.csv', index=False); print(R.to_string(index=False))


def required(tc, tdc, tw, tdw):
    f = lambda x: float(heat_index(tc, tdc + x)) - float(heat_index(tw, tdw))
    if f(0.0) >= 0: return 0.0, 'already_equal_or_higher'
    if f(tc - tdc) < 0: return np.nan, 'no_root_before_saturation'
    return brentq(f, 0.0, tc - tdc, xtol=1e-4), 'ok'


rows = []
for c in (0.2, 0.5, 1.0):
    for _, q in hot[hot.d_T.abs() >= c].iterrows():
        a = (q.T_tj, q.Td_tj, q.T_ap, q.Td_ap, 'Tejgaon') if q.d_T < 0 else (q.T_ap, q.Td_ap, q.T_tj, q.Td_tj, 'Airport')
        x, flag = required(*a[:4])
        rows.append(dict(thr=c, hr=q.hr, regime=q.regime, cooler=a[4], cooling=a[2] - a[0], required=x, excess=a[1] - a[3], flag=flag))
be = pd.DataFrame(rows); be['offset'] = be.excess >= be.required; be.to_csv(OUT / 'dhaka_breakeven_hours.csv', index=False)
q = be[be.flag != 'no_root_before_saturation'].groupby(['thr', 'cooler', 'regime']).offset.agg(['size', 'sum', 'mean']).round(2); print(q)
