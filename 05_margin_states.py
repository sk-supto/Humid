"""Break-even margin over observed hot afternoons, a grid of states and the 12 city corporations (Fig. 3, Tables S6 and S7).

Output: data/derived/margin_hot_afternoons.csv.gz, margin_cities.csv.gz, margin_grid.csv, margin_indices.csv
"""
import numpy as np, pandas as pd
from indices import INP, OUT, evaporative_increment, heat_index, humidex, margin, swbgt, wet_bulb_state

r = pd.read_csv(INP / 'era5land_reference_hourly.csv.gz'); r = r[r.T_ref.notna()].copy()
r['hr'] = pd.to_datetime(r.time_utc, format='%Y-%m-%d %H'); r = r[r.hr.dt.hour.eq(9) & r.hr.dt.month.isin([3, 4, 5])]; r['doy'] = r.hr.dt.dayofyear


def hot(g):
    thr = {d: np.percentile(g[(g.doy - d).abs() <= 7].T_ref, 75) for d in range(60, 153)}
    return g[g.T_ref >= g.doy.map(thr)]


prim = pd.read_csv(OUT / 'station_effects_A_HI_09UTC.csv', index_col=0).index
H = pd.concat([hot(g) for _, g in r[r.site.isin(prim)].groupby('site')])[['site', 'time_utc', 'T_ref', 'Td_ref']]
H['x_heat_index'] = [margin(heat_index, a, b) for a, b in zip(H.T_ref, H.Td_ref)]
H['x_wet_bulb'] = [margin(wet_bulb_state, a, b) for a, b in zip(H.T_ref, H.Td_ref)]
H['x_evaporative'] = evaporative_increment(H.T_ref, H.Td_ref); H.to_csv(OUT / 'margin_hot_afternoons.csv.gz', index=False)
for n, q in (('dry', H[H.Td_ref < 20]), ('humid', H[H.Td_ref >= 24]), ('all', H)):
    print(n, len(q), 'heat index', q.x_heat_index.quantile([.5, .1, .9]).round(2).tolist(), '| wet-bulb', round(q.x_wet_bulb.median(), 2),
          '| ratio to increment', round((q.x_heat_index / q.x_evaporative).median(), 1), round((q.x_wet_bulb / q.x_evaporative).median(), 1))
out = []
for _, g in r[r.type == 'city'].groupby('site'):
    h = hot(g)[['site', 'time_utc', 'T_ref', 'Td_ref']].copy(); h['Td_ref'] = np.minimum(h.Td_ref, h.T_ref)
    for c in (0.5, 1.0): h[f'x_{c}'] = [margin(heat_index, a, b, c) for a, b in zip(h.T_ref, h.Td_ref)]
    out.append(h)
C = pd.concat(out); C.to_csv(OUT / 'margin_cities.csv.gz', index=False); print(C.groupby('site')[['x_0.5', 'x_1.0']].median().round(2))
grid = [dict(T=t, Td=d, x_05=margin(heat_index, t, d, .5), x_10=margin(heat_index, t, d, 1.)) for d in range(10, 29, 2) for t in range(28, 41, 2) if d < t]
pd.DataFrame(grid).round(3).to_csv(OUT / 'margin_grid.csv', index=False)
fn = dict(heat_index=heat_index, humidex=humidex, swbgt=swbgt, wet_bulb=wet_bulb_state)
M = pd.DataFrame([dict(T=t, Td=d, **{k: margin(f, t, d) for k, f in fn.items()}, evaporative=evaporative_increment(t, d)) for t in range(30, 41) for d in range(10, 29) if d < t - 1])
M.round(3).to_csv(OUT / 'margin_indices.csv', index=False); print(M[(M['T'] == 35) & M.Td.isin([12, 25])].round(2).to_string(index=False))
