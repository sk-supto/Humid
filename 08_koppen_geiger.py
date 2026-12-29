"""Koppen-Geiger class of each city corporation from the ERA5-Land monthly climatology of 1991-2020, with the criteria of
Beck et al. (2018); 0 deg C separates temperate and cold climates, and summer is April-September. Output: data/derived/koppen_geiger.csv"""
import pandas as pd
from indices import INP, OUT

t = pd.read_csv(INP / 'era5land_monthly_climate_cities.csv'); t['m'] = t.ym.str[5:7].astype(int)
t['T'] = t.temperature_2m - 273.15; t['P'] = t.total_precipitation_sum * 1000        # monthly total, m to mm
rows = []
for city, g in t.groupby(['city', 'm'])[['T', 'P']].mean().reset_index().groupby('city'):
    g = g.set_index('m'); T, P = g['T'], g.P; mat, tot = T.mean(), P.sum()
    summer, winter = P[[4, 5, 6, 7, 8, 9]], P[[10, 11, 12, 1, 2, 3]]
    pth = 2 * mat + (28 if summer.sum() >= 0.7 * tot else (0 if summer.sum() <= 0.3 * tot else 14))
    if tot < 10 * pth: k = 'B'
    elif T.min() >= 18: k = 'Af' if P.min() >= 60 else ('Am' if P.min() >= 100 - tot / 25 else 'Aw')
    elif T.max() > 10 and T.min() > 0:
        s = 's' if (summer.min() < 40 and summer.min() < winter.max() / 3) else ('w' if winter.min() < summer.max() / 10 else 'f')
        k = 'C' + s + ('a' if T.max() >= 22 else ('b' if (T > 10).sum() >= 4 else 'c'))
    else: k = 'other'
    rows.append(dict(city=city, mean_temperature=round(mat, 1), annual_precipitation_mm=round(tot), coldest_month=round(T.min(), 1), driest_month_mm=round(P.min(), 1), koppen_geiger=k))
R = pd.DataFrame(rows); R.to_csv(OUT / 'koppen_geiger.csv', index=False); print(R.to_string(index=False))
