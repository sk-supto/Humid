"""Aqua land surface temperature at 37 pairs of greener and less green neighbourhoods (Section 3.5, Text S7).

Paired difference (greener minus less green) on hot afternoons against background dew point, for all view angles and for view
zenith angles of 40 degrees or less (post hoc), and the probability that both members of a pair were retrieved.
Output: data/derived/pair_days_aqua.csv.gz, satellite_pairs.csv
"""
import numpy as np, pandas as pd
import statsmodels.api as sm
from indices import INP, OUT

P = pd.read_csv(INP / 'neighbourhood_pairs.csv').set_index('pair')
L = pd.read_csv(INP / 'aqua_lst_pair_cells.csv.gz', parse_dates=['date']); L = L[L.err <= 1]
r = pd.read_csv(INP / 'era5land_reference_hourly.csv.gz'); r = r[(r.type == 'city') & r.T_ref.notna()].copy()
r['hr'] = pd.to_datetime(r.time_utc, format='%Y-%m-%d %H'); r['h'] = r.hr.dt.hour; r['doy'] = r.hr.dt.dayofyear; r['date'] = r.hr.dt.normalize()
r['Td_ref'] = np.minimum(r.Td_ref, r.T_ref)
thr = {(s, h, d): np.percentile(g[(g.doy - d).abs() <= 7].T_ref, 75) for (s, h), g in r.groupby(['site', 'h']) for d in range(60, 153)}
r['hot'] = r.T_ref >= [thr[k] for k in zip(r.site, r.h, r.doy)]
R0 = r[['site', 'date', 'h', 'T_ref', 'Td_ref', 'hot', 'doy']].rename(columns={'site': 'city'})
Lv = L[np.minimum((L.vt - 12).abs(), (L.vt - 15).abs()) <= 1.5]; by = dict(list(Lv.groupby('cell_id'))); rows = []
for p, q in P.iterrows():
    j = by[q.greener_cell].merge(by[q.less_green_cell], on='date', suffixes=('_g', '_l')); rows.append(j.assign(pair=p, city=q.city))
D = pd.concat(rows); D['d_lst'] = D.lst_g - D.lst_l; D['h'] = np.clip(np.round((D.vt_g + D.vt_l) / 2 - 6).astype(int), 6, 10)
D = D.merge(R0, on=['city', 'date', 'h'])
V = pd.read_csv(INP / 'aqua_view_zenith_pair_cells.csv.gz', parse_dates=['date']).set_index(['cell_id', 'date']).vza
for k in 'gl': D['vza_' + k] = V.reindex(pd.MultiIndex.from_arrays([D['cell_id_' + k], D.date])).to_numpy()
D.to_csv(OUT / 'pair_days_aqua.csv.gz', index=False); H = D[D.hot]; rng = np.random.default_rng(41)


def slope(d):                                 # change of the contrast between dew points of 20 and 25 deg C, pair fixed effects
    g = d.groupby('pair'); A = d[['Td_ref', 'T_ref', 'doy']].astype(float); A = A - g[A.columns].transform('mean')
    return np.linalg.lstsq(A.to_numpy(), (d.d_lst - g.d_lst.transform('mean')).to_numpy(), rcond=None)[0][0] * 5


out = []
for n, m in (('all view angles', H.vza_g.notna() | True), ('40 degrees or less', (H.vza_g.abs() <= 40) & (H.vza_l.abs() <= 40))):
    d = H[m]; cities = d.city.unique(); gc = dict(list(d.groupby('city')))
    b = [slope(pd.concat([gc[c].assign(pair=gc[c].pair + f'_{i}') for i, c in enumerate(rng.choice(cities, len(cities)))])) for _ in range(2000)]
    out.append(dict(subset=n, pair_days=len(d), contrast=round(d.d_lst.mean(), 2), change_20_to_25=round(slope(d), 2),
                    lo95=round(np.percentile(b, 2.5), 2), hi95=round(np.percentile(b, 97.5), 2)))
O = pd.DataFrame(out); O.to_csv(OUT / 'satellite_pairs.csv', index=False); print(O.to_string(index=False))
ok = {c: set(g.date) for c, g in L.groupby('cell_id')}; days = pd.DatetimeIndex(sorted(R0[R0.h == 7].date.unique()))
Q = pd.concat([pd.DataFrame(dict(pair=p, city=q.city, date=days, both=[d in ok[q.greener_cell] and d in ok[q.less_green_cell] for d in days])) for p, q in P.iterrows()])
Q = Q.merge(R0[R0.h == 7], on=['city', 'date']); Q = Q[Q.hot]
f = sm.Logit(Q.both.astype(float), sm.add_constant(Q[['Td_ref', 'T_ref']])).fit(disp=0); b = f.params.to_numpy()
for t in (20, 25): print('probability that both members were retrieved at dew point', t, round(float((1 / (1 + np.exp(-(b[0] + b[1] * t + b[2] * Q.T_ref)))).mean()), 2))
