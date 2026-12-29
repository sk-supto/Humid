"""Break-even margin at urban-centre cells worldwide (Fig. 6, Table S8). Output: data/derived/margin_worldwide.csv.gz"""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from indices import INP, OUT, evaporative_increment, heat_index, margin, wet_bulb_state

d = pd.read_csv(INP / 'urban_centre_climatology.csv.gz')
T = d[[f'm{m:02d}_T' for m in range(1, 13)]].to_numpy(); D = d[[f'm{m:02d}_Td' for m in range(1, 13)]].to_numpy(); top = np.argsort(T, axis=1)[:, -3:]
G = d[['lon', 'lat', 'urban_frac', 'bangladesh']].copy()
G['T_hot'] = np.take_along_axis(T, top, 1).mean(1); G['Td_hot'] = np.take_along_axis(D, top, 1).mean(1)
G['x_hi'] = [margin(heat_index, a, b) for a, b in zip(G.T_hot, G.Td_hot)]; G['x_wb'] = [margin(wet_bulb_state, a, b) for a, b in zip(G.T_hot, G.Td_hot)]
G['x_E'] = evaporative_increment(G.T_hot, G.Td_hot); G.to_csv(OUT / 'margin_worldwide.csv.gz', index=False)
H = G[G.T_hot >= 30]; B = H[H.bangladesh]
print('cells', len(G), 'hot', len(H), 'p10/50/90', H.x_hi.quantile([.1, .5, .9]).round(2).tolist(), 'rank correlation with dew point', round(spearmanr(H.x_hi, H.Td_hot).correlation, 2))
print('humid', round(H[H.Td_hot >= 20].x_hi.median(), 2), 'dry', round(H[H.Td_hot < 20].x_hi.median(), 2), 'wet-bulb', round(H.x_wb.median(), 2))
print('Bangladesh', len(B), round(B.x_hi.median(), 2), 'narrower than %', round((H.x_hi > B.x_hi.median()).mean() * 100))
box = dict(South_Asia=(60, 98, 5, 35), Southeast_Asia=(95, 130, -11, 25), West_Africa=(-18, 15, 4, 20), Gulf_Arabia=(35, 60, 12, 32),
           Eastern_China=(105, 123, 20, 42), SE_United_States=(-100, -75, 25, 36), South_America=(-82, -34, -35, 12))
for n, b in box.items():
    v = H[H.lon.between(b[0], b[1]) & H.lat.between(b[2], b[3])]; print(n, len(v), round(v.x_hi.median(), 2), round(v.x_wb.median(), 2))
