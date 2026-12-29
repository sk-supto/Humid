"""Modification of the dry-to-humid change in station anomalies by greenness (Eqs 4-7, Table 1, Fig. 4).

Default run: heat index, wet-bulb temperature, air temperature and dew point at 09 and 06 UTC (15:00 and 12:00 BST).
With the argument `sensitivity`, the heat index at 09 UTC is also estimated under alternative settings (part of Table S3).
Output: data/derived/station_effects_<outcome>_<hour>UTC.csv, theta.csv, theta_sensitivity.csv
"""
import sys, warnings, numpy as np, pandas as pd
from patsy import build_design_matrices, dmatrix
from scipy import stats
from indices import INP, OUT
warnings.filterwarnings('ignore')

X = pd.read_csv(OUT / 'station_hours.csv.gz', parse_dates=['hr']); SEA = pd.read_csv(OUT / 'station_seasons.csv')
REF = pd.read_csv(INP / 'era5land_reference_hourly.csv.gz'); REF['hr'] = pd.to_datetime(REF.time_utc, format='%Y-%m-%d %H')
REF['doy'] = REF.hr.dt.dayofyear; REF['h'] = REF.hr.dt.hour
ATT = pd.read_csv(INP / 'station_attributes.csv').set_index('site')
BUF = pd.read_csv(INP / 'station_buffers_annual.csv')


def estimate(hour, outcome, nboot=2000, pct=75, block=5, radius=1000, coast_km=20, metro_km=2, minsup=20,
             mods=('airport', 'coastal', 'metro'), drop=(), save=False):
    rng = np.random.default_rng(20261129)
    se = SEA[(SEA.h == hour) & SEA.eligible]; ns = se.groupby('site').size(); longrec = ns[ns >= 8].index
    x = X[X.h == hour].merge(se[['site', 'year']], on=['site', 'year'])
    x = x[x.site.isin(longrec) & ~x.site.isin(drop) & x[outcome].notna() & x.T_ref.notna()].copy()
    rf = REF[(REF.h == hour) & REF.site.isin(x.site.unique())]
    thr = {(s, d): np.percentile(g[(g.doy - d).abs() <= 7].T_ref, pct) for s, g in rf.groupby('site') for d in range(60, 153)}
    x['doy'] = x.hr.dt.dayofyear
    hot = x[x.T_ref >= [thr[(s, d)] for s, d in zip(x.site, x.doy)]].copy()
    sup = pd.DataFrame({s: dict(n_hot=len(g), n_lo=int((g.Td_ref < 20).sum()), n_hi=int((g.Td_ref >= 24).sum()))
                        for s, g in hot.groupby('site')}).T
    keep = sup[(sup.n_lo >= minsup) & (sup.n_hi >= minsup)].index; hot = hot[hot.site.isin(keep)]
    evi = BUF[BUF.radius_m == radius].merge(se[['site', 'year']], on=['site', 'year']).groupby('site').modis_evi.mean()
    S = pd.DataFrame({'evi': evi.reindex(keep)}); S['airport'] = ATT.airport.reindex(keep).astype(int)
    S['coastal'] = (ATT.dist_coast_km.reindex(keep) <= coast_km).astype(int)
    S['metro'] = (ATT.dist_city_m.reindex(keep) <= metro_km * 1000).astype(int); S['name'] = ATT.name.reindex(keep)
    dG = 0.10                                                        # greenness contrast, EVI
    # step 1: one model per station
    sd = {}
    for s, g in hot.groupby('site'):
        g = g.sort_values('hr'); dos = (g.doy - 60).to_numpy(float)
        base = pd.DataFrame({'Td': g.Td_ref.to_numpy(), 'T': g.T_ref.to_numpy(), 'dos': dos, 'yr': g.year.astype(str).to_numpy()})
        D = dmatrix('cr(Td, df=4) + T + cr(dos, df=3)' + (' + C(yr)' if base.yr.nunique() > 1 else '') + ' - 1', base, return_type='dataframe')
        nd = pd.DataFrame({'Td': [25.0, 20.0], 'T': base['T'].mean(), 'dos': dos.mean(), 'yr': base.yr.mode()[0]})
        n = np.asarray(build_design_matrices([D.design_info], nd)[0])
        sd[s] = dict(X=D.to_numpy(), y=g[outcome].to_numpy(), c=n[0] - n[1], date=g.hr.dt.normalize().to_numpy())

    def delta(d, w=None):
        A, y = d['X'], d['y']
        if w is not None: A, y = A * np.sqrt(w)[:, None], y * np.sqrt(w)
        return float(d['c'] @ np.linalg.lstsq(A, y, rcond=None)[0])
    D0 = pd.Series({s: delta(d) for s, d in sd.items()})
    # moving-block bootstrap of calendar dates, drawn jointly for all stations
    days = np.sort(np.unique(np.concatenate([d['date'] for d in sd.values()]))); yrs = np.unique(pd.DatetimeIndex(days).year)
    ix = {s: np.searchsorted(days, d['date']) for s, d in sd.items()}; blocks = []
    for y in yrs:
        cal = pd.date_range(f'{y}-03-01', f'{y}-05-31').to_numpy()
        for i in range(len(cal) - block + 1):
            b = cal[i:i + block]; blocks.append(np.searchsorted(days, b)[np.isin(b, days)])
    ndraw = int(np.ceil(92 * len(yrs) / block)); Db = np.full((nboot, len(D0)), np.nan)
    for r in range(nboot):
        cnt = np.zeros(len(days))
        for k in rng.integers(0, len(blocks), ndraw): np.add.at(cnt, blocks[k], 1)
        for j, (s, d) in enumerate(sd.items()):
            w = cnt[ix[s]]
            if (w > 0).sum() > d['X'].shape[1] + 5:
                try: Db[r, j] = delta(d, w)
                except np.linalg.LinAlgError: pass
    V = np.nanvar(Db, axis=0, ddof=1); S = S.loc[D0.index]
    # step 2: weighted regression of the station changes on greenness
    use = [c for c in mods if S[c].nunique() > 1]; Z = np.c_[np.ones(len(S)), S.evi, S[use]].astype(float); w = np.sqrt(1 / V)

    def wls(dv):
        A = Z * w[:, None]; y = dv * w; b = np.linalg.lstsq(A, y, rcond=None)[0]; e = y - A @ b; df = len(dv) - Z.shape[1]
        return b, np.linalg.inv(A.T @ A) * (e @ e / df), df
    b, cov, df = wls(D0.to_numpy()); th, se_t = b[1] * dG, np.sqrt(cov[1, 1]) * dG
    bt = np.array([wls(row)[0][1] * dG for row in Db if np.all(np.isfinite(row))])
    lo = min(np.percentile(bt, 2.5), th - stats.t.ppf(.975, df) * se_t); hi = max(np.percentile(bt, 97.5), th + stats.t.ppf(.975, df) * se_t)
    if save: S.assign(delta_s=D0, var_s=V).join(sup).to_csv(OUT / f'station_effects_{outcome}_{hour:02d}UTC.csv')
    return dict(hour_utc=hour, outcome=outcome, stations=len(S), hot_hours=len(hot), theta=round(th, 2), lo95=round(lo, 2),
                hi95=round(hi, 2), upper95_one_sided=round(th + stats.t.ppf(.95, df) * se_t, 2))


if __name__ == '__main__':
    T = pd.DataFrame([estimate(h, o, save=True) for h in (9, 6) for o in ('A_HI', 'A_WB', 'A_T', 'A_Td')])
    T.to_csv(OUT / 'theta.csv', index=False); print(T.to_string(index=False))
    if 'sensitivity' in sys.argv:
        runs = {'EVI radius 0.5 km': dict(radius=500), 'EVI radius 2 km': dict(radius=2000), 'Hot at 70th percentile': dict(pct=70),
                'Hot at 80th percentile': dict(pct=80), 'Blocks of 3 days': dict(block=3), 'Blocks of 7 days': dict(block=7),
                'Coastal within 10 km': dict(coast_km=10), 'Coastal within 40 km': dict(coast_km=40), 'Metropolitan within 5 km': dict(metro_km=5),
                'No airfield indicator': dict(mods=('coastal', 'metro')), 'Overlap of 15 afternoons': dict(minsup=15),
                'Without Teknaf': dict(drop=('419980-99999',)), 'Without Khepupara': dict(drop=('419840-99999',)),
                'Without both': dict(drop=('419980-99999', '419840-99999'))}
        R = pd.DataFrame([dict(setting=k, **estimate(9, 'A_HI', **v)) for k, v in runs.items()])
        R.to_csv(OUT / 'theta_sensitivity.csv', index=False); print(R.to_string(index=False))
