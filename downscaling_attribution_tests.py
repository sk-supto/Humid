"""Downscaling and attribution workflow with a common-dew-point null field and a positive control (Texts S5-S7).
Bangladesh, March-May 2003-2020. The workflow follows published practice in downscaling heat-index fields and explaining
them with Shapley values and accumulated local effects (see Borah et al. 2026, cited in the article).

Reference code: it needs the raster exports T01-T30 of the Earth Engine scripts, the 1 km cell table and the Koppen-Geiger
classes, which are not all part of this package. Set the three paths below before running it.

1  Units: 1 km cells of the 12 city corporations. Core = city cells (>= 50 % inside) whose MCD12Q1 class in 2020 is
   urban (13) in at least two of the four 500 m pixels; ring = equal-area ring cells.
2  Target: ERA5-Land heat index for 12:00-16:00 BST (T01 'hiw', monthly mean of daily values), March-May mean per year.
3  Downscaling: predictors aggregated to the 0.1 deg parent cells, Random Forest and a
   0.90-quantile gradient-boosting model (30 % oversampling of the top decile, early stopping), random 70:30 split,
   seed 7, pixelwise maximum of the two predictions at 1 km. Predictor roles: LST (MYD11A2; MOD11A2 sensitivity),
   white-sky albedo, population, built surface, night-time lights, elevation, distance to coast, latitude, longitude,
   net solar radiation and dew point (parent values).
4  Validation: station-year means of station HI (mean of 12:00 and 15:00 BST) against the 1 km value at the station,
   r, MAE, RMSE, bias, alongside the parent ERA5-Land value.
5  Explanatory model: Random Forest on EVI, LAI, fPAR, night-time lights and compact-LCZ fraction (LCZ 1-3) for core and
   ring cells; TreeSHAP; 1D ALE for EVI, LAI, fPAR with a (city, year) block bootstrap; pooled and within-city
   (city-year centred) versions; per-city annual mean SHAP compared between cohorts with KS tests and Holm correction.
6  Null mapping test: air temperature (T03 'ta') downscaled with the same pipeline, dew point (T03 'td') held at the
   parent value; HI from these is run through the same explanatory model. The same is done with dew point also
   downscaled ('real-analogue'). Same masks, cells, years and statistics.
Outputs: work/bench_*.csv, work/bench_summary.json
"""
import json, sys, numpy as np, pandas as pd, rasterio, geopandas as gpd
from rasterio.warp import transform as rtransform
from shapely.geometry import box
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
from sklearn.model_selection import train_test_split
from scipy import stats
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / 'code' / 'analysis'))
from indices import heat_index
E, W, B = ROOT / 'data/input/earth_engine_exports', ROOT / 'data/derived', ROOT / 'data/input/boundaries'
COAST = B / 'ne_10m_coastline.shp'   # Natural Earth 1:10 m
LSTSRC = sys.argv[1] if len(sys.argv) > 1 else 'aqua'          # 'terra' uses T30 (MOD11A2)
YRS = list(range(2003, 2021)); rng = np.random.default_rng(7)

def rd(name):
    with rasterio.open(f'{E}/{name}.tif') as s:
        return {d: s.read(i + 1).astype(float) for i, d in enumerate(s.descriptions)}, s.transform
def agg2(a, how='mean'):
    h, w = a.shape; a = a[:h // 2 * 2, :w // 2 * 2].reshape(h // 2, 2, w // 2, 2)
    return np.nanmean(a, axis=(1, 3)) if how == 'mean' else np.nansum(a, axis=(1, 3))

# ---------- 1 km grid: every land pixel of the T26 grid (for training aggregation and prediction) ----------
t26, tr1 = rd('T26_source_products_1km_2003_2020')
t30, _ = rd('T30_mod11a2_lst_1km_2003_2020')
ny, nx = 740, 550
cols, rows = np.meshgrid(np.arange(nx), np.arange(ny))
X1 = -50000 + 1000 * cols + 500; Y1 = 2990000 - 1000 * rows - 500
lon, lat = rtransform('EPSG:32646', 'EPSG:4326', X1.ravel(), Y1.ravel()); lon = np.array(lon).reshape(ny, nx); lat = np.array(lat).reshape(ny, nx)
def clean(a, scale):
    a = a.copy(); a[a <= -30000] = np.nan; return a * scale
# static layers
ter, _ = rd('T23_terrain_water'); elev = agg2(clean(ter['dem_mean'], 1))
coast = gpd.read_file(COAST).clip(box(86, 19, 94, 28)).to_crs(32646).union_all()
from shapely import points, distance
from scipy.ndimage import zoom
_sub = distance(points(X1[::5, ::5].ravel(), Y1[::5, ::5].ravel()), coast).reshape(X1[::5, ::5].shape) / 1000
dcoast = np.repeat(np.repeat(_sub, 5, axis=0), 5, axis=1)[:ny, :nx]   # distance to coast evaluated on a 5 km lattice and assigned to the 1 km pixels of each 5 km block
ghs, _ = rd('T21_ghsl_built_pop_height'); pop, _ = rd('T20_worldpop_per500m'); ntlh, _ = rd('T19_ntl_harmonized_annual')
lcz, _ = rd('T22_lcz_fractions_x10000'); lc, _ = rd('T17_mcd12q1_lc_type1')
compact = agg2(clean(lcz['lcz_1'], 1e-4) + clean(lcz['lcz_2'], 1e-4) + clean(lcz['lcz_3'], 1e-4))
def built_year(y):
    ep = min([2000, 2005, 2010, 2015, 2020], key=lambda e: abs(e - y)); return agg2(clean(ghs[f'built_{ep}'], 1))

# parent 0.1 deg grids (EPSG:4326)
with rasterio.open(f'{E}/T01_era5_hi_monthly_3defs.tif') as s:
    T01 = {d: s.read(i + 1).astype(float) for i, d in enumerate(s.descriptions)}; ptr = s.transform; pshape = s.shape
t27, _ = rd('T27_era5_monthly_rad_dpt_2003_2020'); t03, _ = rd('T03_era5_met_monthly_synop')
pc = np.floor((lon - ptr.c) / ptr.a).astype(int); pr = np.floor((lat - ptr.f) / ptr.e).astype(int)
inside = (pc >= 0) & (pc < pshape[1]) & (pr >= 0) & (pr < pshape[0])
pc = np.clip(pc, 0, pshape[1] - 1); pr = np.clip(pr, 0, pshape[0] - 1); pid = pr * pshape[1] + pc
def mam(dct, fam, y):
    return np.nanmean([dct[f'{fam}_{y}_{m:02d}'] for m in (3, 4, 5)], axis=0)

# ---------- analysis cells ----------
cells = pd.read_csv(f'{B}/cells_1km.csv')
lc20 = clean(lc['lc_2020'], 1); urb = agg2((lc20 == 13).astype(float), 'sum')
cells['urban_px'] = urb[cells.row, cells.col]
cells['unit'] = np.where((cells.zone == 'city') & (cells.frac_in >= 0.5) & (cells.urban_px >= 2), 'core',
                         np.where(cells.zone == 'ring', 'ring', 'other'))
cells = cells[cells.unit != 'other'].copy()
kop = pd.read_csv(f'{W}/koppen_cities.csv').set_index('city').koppen
dens = cells.groupby('city').size()  # placeholder replaced below by census density
cc = gpd.read_file(f'{B}/city_corporations_utm46.shp').set_index('city')
med = cc.dens_km2.median(); cells['density'] = np.where(cells.city.map(cc.dens_km2) >= med, 'high', 'low')
cells['koppen'] = cells.city.map(kop).replace({'Am': 'A', 'Aw': 'A', 'Cwa': 'C'})

stations = gpd.read_file(f'{B}/stations_utm46.shp')
_ex = np.zeros((ny, nx), bool); _ex[cells.row, cells.col] = True
st_c = ((stations.geometry.x + 50000) // 1000).astype(int); st_r = ((2990000 - stations.geometry.y) // 1000).astype(int)

out = {'lst_source': LSTSRC}
NEED = np.zeros((ny, nx), bool); NEED[cells.row, cells.col] = True
NEED[np.clip(st_r, 0, ny - 1), np.clip(st_c, 0, nx - 1)] = True
def build_year(y, target):
    lst = clean(t26[f'lst8_{y}'], 0.01) if LSTSRC == 'aqua' else clean(t30[f'lstT8_{y}'], 0.01)
    F = {'lst': lst, 'wsa': clean(t26[f'wsa1k_{y}'], 1e-4), 'pop': agg2(clean(pop[f'pop_{y}'], 1), 'sum'),
         'built': built_year(y), 'ntl': agg2(clean(ntlh[f'ntlh_{min(y, 2021)}'], 1)), 'elev': elev, 'dcoast': dcoast,
         'lat': lat, 'lon': lon, 'rad': t27[f'rad_{y}'][pr, pc], 'dpt': t27[f'dpt_{y}'][pr, pc]}
    if target == 'hi': Yp = mam(T01, 'hiw', y)
    elif target == 'ta': Yp = mam(t03, 'ta', y)
    else: Yp = mam(t03, 'td', y)
    return F, Yp

FEAT = ['lst', 'wsa', 'pop', 'built', 'ntl', 'elev', 'dcoast', 'lat', 'lon', 'rad', 'dpt']
def downscale(target):
    tr_rows, pred = [], {}
    stack = {}
    for y in YRS:
        F, Yp = build_year(y, target); stack[y] = F
        df = pd.DataFrame({k: v[inside].ravel() for k, v in F.items()}); df['pid'] = pid[inside].ravel()
        g = df.groupby('pid').mean(); g = g[df.groupby('pid').size() >= 50]          # parent cells with >= 50 land km2
        g['y'] = Yp.ravel()[g.index]; g['year'] = y; tr_rows.append(g.dropna())
    T = pd.concat(tr_rows); tr, te = train_test_split(T, test_size=0.3, random_state=7)
    top = tr[tr.y >= tr.y.quantile(0.9)]; tr_os = pd.concat([tr, top.sample(frac=0.3, replace=True, random_state=7)])
    rf = RandomForestRegressor(n_estimators=200, min_samples_leaf=2, n_jobs=-1, random_state=7).fit(tr[FEAT], tr.y)
    gb = HistGradientBoostingRegressor(loss='quantile', quantile=0.9, early_stopping=True, random_state=7,
                                       max_iter=500).fit(tr_os[FEAT], tr_os.y)
    pte = np.maximum(rf.predict(te[FEAT]), gb.predict(te[FEAT]))
    skill = dict(n_train=len(tr), n_test=len(te), r=float(np.corrcoef(pte, te.y)[0, 1]), rmse=float(np.sqrt(np.mean((pte - te.y) ** 2))),
                 bias=float(np.mean(pte - te.y)))
    for y in YRS:
        F = stack[y]; M = np.column_stack([F[k].ravel() for k in FEAT]); ok = np.all(np.isfinite(M), axis=1) & inside.ravel() & NEED.ravel()
        p = np.full(M.shape[0], np.nan); p[ok] = np.maximum(rf.predict(M[ok]), gb.predict(M[ok])); pred[y] = p.reshape(ny, nx)
    return pred, skill

print('downscaling HI ...', flush=True); HI1, sk_hi = downscale('hi'); out['downscale_hi_holdout'] = sk_hi
print('downscaling T and Td ...', flush=True); TA1, sk_ta = downscale('ta'); TD1, sk_td = downscale('td')
out['downscale_ta_holdout'] = sk_ta; out['downscale_td_holdout'] = sk_td

# ---------- validation at stations (station-year means, 12:00 and 15:00 BST) ----------
x = pd.read_parquet(f'{W}/station_hours.parquet'); sea = pd.read_csv(f'{W}/station_seasons.csv')
okse = sea[sea.eligible].groupby(['site', 'year']).size().reset_index()[['site', 'year']]
x = x.merge(okse, on=['site', 'year']); sy = x[x.year <= 2020].groupby(['site', 'year']).agg(HI=('HI', 'mean'), HIr=('HIr', 'mean')).reset_index()
sidx = dict(zip(stations.sid, zip(st_r, st_c)))
sy['HI1'] = [HI1[y][sidx[s]] if s in sidx else np.nan for s, y in zip(sy.site, sy.year)]
sy['HIp'] = [mam(T01, 'hiw', y)[pr[sidx[s]], pc[sidx[s]]] for s, y in zip(sy.site, sy.year)]
sy = sy.dropna(subset=['HI', 'HI1', 'HIp'])
def met(a, b): return dict(r=round(float(np.corrcoef(a, b)[0, 1]), 3), mae=round(float(np.mean(np.abs(a - b))), 3),
                           rmse=round(float(np.sqrt(np.mean((a - b) ** 2))), 3), bias=round(float(np.mean(a - b)), 3))
out['validation_station_years'] = dict(n=len(sy), downscaled_1km=met(sy.HI1, sy.HI), parent_era5land=met(sy.HIp, sy.HI))
sy.to_csv(f'{W}/bench_validation_station_years.csv', index=False)

# ---------- explanatory analysis ----------
def table(field):
    rows = []
    for y in YRS:
        d = cells[['cell_id', 'city', 'unit', 'koppen', 'density', 'row', 'col']].copy(); d['year'] = y
        d['evi'] = clean(t26[f'evi1k_{y}'], 1e-4)[d.row, d.col]; d['lai'] = clean(t26[f'lai1k_{y}'], 1e-3)[d.row, d.col]
        d['fpar'] = clean(t26[f'fpar1k_{y}'], 1e-4)[d.row, d.col]; d['ntl'] = agg2(clean(ntlh[f'ntlh_{y}'], 1))[d.row, d.col]
        d['compact'] = compact[d.row, d.col]; d['y'] = field[y][d.row, d.col]; rows.append(d)
    return pd.concat(rows).dropna()
EXPL = ['evi', 'lai', 'fpar', 'ntl', 'compact']
THR = {'evi': (0.3, 0.5), 'fpar': (0.4, 0.6)}   # threshold regions of the published claim
def ale_1d(model, X, f, edges):
    z = np.clip(np.digitize(X[f], edges[1:-1]), 0, len(edges) - 2); eff = []
    for k in range(len(edges) - 1):
        sel = X[z == k]
        if len(sel) == 0: eff.append(0.0); continue
        lo, hi = sel.copy(), sel.copy(); lo[f] = edges[k]; hi[f] = edges[k + 1]
        eff.append(float(np.mean(model.predict(hi[EXPL]) - model.predict(lo[EXPL]))))
    a = np.r_[0, np.cumsum(eff)]; return a - np.average(a, weights=np.r_[1, np.bincount(z, minlength=len(edges) - 1)])
def explain(field, label, centred=False, nboot=100):
    D = table(field)
    if centred:
        for c in EXPL + ['y']: D[c] = D[c] - D.groupby(['city', 'year'])[c].transform('mean')
    rf = RandomForestRegressor(n_estimators=200, min_samples_leaf=5, n_jobs=-1, random_state=7).fit(D[EXPL], D.y)
    res = {'n': len(D), 'r2_oob_like': round(float(rf.score(D[EXPL], D.y)), 3)}
    edges = {f: np.unique(np.quantile(D[f], np.linspace(0, 1, 11))) for f in ('evi', 'lai', 'fpar')}
    D = D.reset_index(drop=True); blocks = D.groupby(['city', 'year']).groups; keys = list(blocks); BS = {f: [] for f in ('evi', 'lai', 'fpar')}
    for _ in range(nboot):
        pick = rng.integers(0, len(keys), len(keys)); Db = D.loc[np.concatenate([blocks[keys[k]] for k in pick])]
        m = RandomForestRegressor(n_estimators=60, min_samples_leaf=5, n_jobs=-1, random_state=1).fit(Db[EXPL], Db.y)
        for f in BS: BS[f].append(ale_1d(m, D, f, edges[f]))
    for f in ('evi', 'lai', 'fpar'):
        a = ale_1d(rf, D, f, edges[f])
        bs = np.array(BS[f]); rngA = a[-1] - a[0]; rngB = bs[:, -1] - bs[:, 0]
        res[f] = dict(edges=np.round(edges[f], 3).tolist(), ale=np.round(a, 3).tolist(),
                      ale_top_minus_bottom=round(float(rngA), 3), ci95=np.round(np.percentile(rngB, [2.5, 97.5]), 3).tolist())
        if not centred and f in THR:
            lo_, hi_ = THR[f]; e = np.array(edges[f])
            tA = float(np.interp(hi_, e, a) - np.interp(lo_, e, a)); tB = np.array([np.interp(hi_, e, b) - np.interp(lo_, e, b) for b in bs])
            res[f]['thr_contrast'] = dict(range=[lo_, hi_], ale=round(tA, 3), ci95=np.round(np.percentile(tB, [2.5, 97.5]), 3).tolist())
    import shap
    smp = D.sample(min(4000, len(D)), random_state=7); ex = shap.TreeExplainer(rf); sv = ex.shap_values(smp[EXPL])
    S = pd.DataFrame(sv, columns=EXPL, index=smp.index).join(smp[['city', 'year', 'unit', 'koppen', 'density']])
    res['mean_abs_shap'] = {f: round(float(np.abs(S[f]).mean()), 3) for f in EXPL}
    pred_sd = float(np.std(rf.predict(D[EXPL])))
    res['r_sd'] = {f: round(res['mean_abs_shap'][f] / pred_sd, 3) for f in EXPL}
    ks = {}
    cy = S.groupby(['city', 'year', 'unit', 'koppen', 'density'])['fpar'].mean().reset_index()
    for g, a_, b_ in (('unit', 'core', 'ring'), ('koppen', 'A', 'C'), ('density', 'high', 'low')):
        u, v = cy[cy[g] == a_].fpar, cy[cy[g] == b_].fpar
        if len(u) > 3 and len(v) > 3: ks[g] = float(stats.ks_2samp(u, v).pvalue)
    p = np.array(list(ks.values())); o = np.argsort(p); holm = np.empty_like(p)
    holm[o] = np.minimum(1, np.maximum.accumulate(p[o] * (len(p) - np.arange(len(p)))))
    res['ks_fpar_shap_holm'] = {k: round(float(h), 4) for k, h in zip(ks, holm)}
    D.assign(pred=rf.predict(D[EXPL])).to_csv(f'{W}/bench_table_{label}.csv', index=False)
    return res

HIsyn = {y: heat_index(TA1[y], np.minimum(np.broadcast_to(mam(t03, 'td', y)[pr, pc], TA1[y].shape), TA1[y])) for y in YRS}
HIana = {y: heat_index(TA1[y], np.minimum(TD1[y], TA1[y])) for y in YRS}
# ---------- v2: positive control (known vegetation-linked moistening injected into the common-dew-point field) ----------
FP = {y: clean(t26[f'fpar1k_{y}'], 1e-4) for y in YRS}
TDP = {y: np.broadcast_to(mam(t03, 'td', y)[pr, pc], TA1[y].shape) for y in YRS}
def HIpos(k): return {y: heat_index(TA1[y], np.minimum(TDP[y] + k * (np.nan_to_num(FP[y], nan=0) >= 0.5), TA1[y])) for y in YRS}
P05, P10 = HIpos(0.5), HIpos(1.0)
inj = {}
for k, P in ((0.5, P05), (1.0, P10)):
    dif = np.concatenate([(P[y] - HIsyn[y])[np.nan_to_num(FP[y], nan=0) >= 0.5].ravel() for y in YRS]); dif = dif[np.isfinite(dif)]
    inj[str(k)] = dict(mean_HI_increment_in_injected_cells=round(float(np.mean(dif)), 3), n_cell_years=int(dif.size))
out['positive_control_injection'] = inj
RUNS = (('poscontrol_k10_pooled', P10, False), ('synthetic_commonTd_pooled', HIsyn, False), ('poscontrol_k10_withincity', P10, True),
        ('synthetic_commonTd_withincity', HIsyn, True), ('poscontrol_k05_pooled', P05, False), ('poscontrol_k05_withincity', P05, True),
        ('real_withincity', HI1, True))
for lab, fld, cen in RUNS:
    print('explaining', lab, flush=True); out[lab] = explain(fld, lab + '_v2', cen)
    json.dump(out, open(f'{W}/bench_summary_aqua_v2_part2.json', 'w'), indent=1, default=float)
out['units'] = cells.groupby(['city', 'unit']).size().unstack().fillna(0).astype(int).to_dict()
json.dump(out, open(f'{W}/bench_summary_aqua_v2_part2.json', 'w'), indent=1, default=float)
print(json.dumps({k: v for k, v in out.items() if k != 'units'}, indent=1, default=float)[:6000])
