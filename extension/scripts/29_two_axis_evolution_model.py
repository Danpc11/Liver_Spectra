"""29 — How the two axes evolve: cross-sectional trajectories over fibrosis stage and a longitudinal two-variable model.

Scores per sample (z within cohort):  A = activity score  = mean z(activity-up genes) - mean z(activity-down genes)   (composition-adjusted robust sets)
                                      C = composition score = mean z(fibrosis-up genes) - mean z(fibrosis-down genes) (unadjusted robust sets)
(1) Cross-section, 8 cohorts (n = 812): A and C by histological stage; per-cohort quadratic model of A on stage (meta-analysis of the curvature).
(2) Longitudinal, GSE193066: 58 patients with two biopsies. Gene sets are re-derived without this cohort (7 cohorts).
    dC ~ A0 + C0 + dt  and  dA ~ A0 + C0 + dt  (standardised), the histological analogue (d stage, d NAS), and the coupling of the changes.

Needs 22_reference_deconvolution.py next to it (cohort loaders).
Usage: python 29_two_axis_evolution_model.py <repo_root> <geo_dir> <geo_series.pkl> <Table_D1.csv> <two_axes_per_cohort.pkl> <outdir>
"""
import os, sys, pickle, warnings, numpy as np, pandas as pd
from scipy import stats
warnings.filterwarnings('ignore')
ROOT, GEO, SERIES, D1F, PERF, OUT = sys.argv[1:7]
HERE = os.path.dirname(os.path.abspath(sys.argv[0])) if os.path.exists(sys.argv[0]) else os.environ.get('SCRIPT_DIR', '.')
_argv = sys.argv; sys.argv = ['x', ROOT, GEO, SERIES, '.', OUT]
exec(open(os.path.join(os.environ.get('SCRIPT_DIR', HERE), '22_reference_deconvolution.py')).read().split('# ---------- reference signature')[0])   # loaders: load, to_ids, NAMES, REC, COHORTS
sys.argv = _argv
D1 = pd.read_csv(D1F, index_col=0); PER = pickle.load(open(PERF, 'rb'))


def bh(p):
    p = np.asarray(p, float); ok = ~np.isnan(p); q = np.full(p.shape, np.nan); o = np.argsort(p[ok]); r = p[ok][o] * ok.sum() / (np.arange(ok.sum()) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]; t = np.empty(ok.sum()); t[o] = np.minimum(r, 1); q[ok] = t; return q


def dl(key, cohorts):
    b = pd.DataFrame({a: PER[a][key + '_lfc'] for a in cohorts}); se = pd.DataFrame({a: PER[a][key + '_se'] for a in cohorts}); k = b.notna().sum(1); ok = k >= 5; b, se, k = b[ok], se[ok], k[ok]
    w = 1 / se ** 2; mu = (w * b).sum(1) / w.sum(1); Q = (w * b.sub(mu, axis=0) ** 2).sum(1); tau = ((Q - (k - 1)) / (w.sum(1) - (w ** 2).sum(1) / w.sum(1))).clip(lower=0)
    ws = 1 / (se ** 2).add(tau, axis=0); mu = (ws * b).sum(1) / ws.sum(1); z = mu / np.sqrt(1 / ws.sum(1)); q = pd.Series(bh(2 * stats.norm.sf(z.abs())), index=b.index)
    zc = b / se; same = (np.sign(zc).eq(np.sign(mu), axis=0) & zc.notna()).sum(1); nom = ((zc.abs() > 1.96) & np.sign(zc).eq(np.sign(mu), axis=0)).sum(1)
    return z, (q < 0.05) & (same >= k - 1) & (nom >= 3)


def sets(cohorts):
    za, ra = dl('A_nas', cohorts); zf, rf = dl('U_fib', cohorts)
    return {'A_up': za.index[ra & (za > 0)], 'A_dn': za.index[ra & (za < 0)], 'C_up': zf.index[rf & (zf > 0)], 'C_dn': zf.index[rf & (zf < 0)]}


def scores(L, S):
    Z = ((L.T - L.mean(axis=1)) / L.std(axis=1).replace(0, 1)).T; f = lambda k: Z.reindex(S[k]).dropna().mean()
    return pd.DataFrame({'A': f('A_up') - f('A_dn'), 'C': f('C_up') - f('C_dn')})


def lognorm(acc):
    X, m, raw = load(acc); X = to_ids(X); X = X.loc[:, ~X.columns.duplicated()]; m = m[~m.index.duplicated()]
    s = [c for c in X.columns if c in m.index and m.loc[c, ['fib', 'nas']].notna().all()]; X = X.loc[X.index.intersection(NAMES.index), s]; m = m.loc[s]; X = X[X.median(axis=1) >= (10 if raw else 1)]
    if raw:
        X = X.round(); lg = np.log(X.replace(0, np.nan)); sf = np.exp(lg.sub(lg.mean(axis=1), axis=0).median()); return np.log2(X / sf + 1), m
    return np.log2(X + 1), m


# ---------- (1) cross-section ----------
S8 = sets(COHORTS); print('gene sets (8 cohorts)', {k: len(v) for k, v in S8.items()}, flush=True)
rows = []
for acc in COHORTS:
    L, m = lognorm(acc); sc = scores(L, S8); sc['stage'] = m.fib.values - 1; sc['nas'] = m.nas.values; sc['cohort'] = acc; rows.append(sc)
X8 = pd.concat(rows); X8.index.name = 'sample'
for c in ['A', 'C']: X8[c] = X8.groupby('cohort')[c].transform(lambda v: (v - v.mean()) / v.std())
X8.round(4).to_csv(f'{OUT}/Table_M1_scores_per_sample_8_cohorts.csv')
P = X8[X8.stage >= 0]
M2 = P.groupby(['cohort', 'stage'])[['A', 'C', 'nas']].agg(['size', 'median']).round(2); M2.to_csv(f'{OUT}/Table_M2_scores_by_stage_per_cohort.csv')
pool = P.groupby('stage').agg(n=('A', 'size'), A_median=('A', 'median'), A_q25=('A', lambda v: v.quantile(.25)), A_q75=('A', lambda v: v.quantile(.75)), C_median=('C', 'median'), C_q25=('C', lambda v: v.quantile(.25)), C_q75=('C', lambda v: v.quantile(.75)), NAS_median=('nas', 'median')).round(2)
pd.set_option('display.width', 250, 'display.max_columns', 40, 'display.max_rows', 200); print(pool.to_string(), flush=True)
rows = []
for y in ['A', 'C', 'nas']:
    bq, sq, bl, sl, coh = [], [], [], [], []
    for acc, d in P.groupby('cohort'):
        if d.stage.nunique() < 4: continue
        st = d.stage.values - d.stage.mean(); Dm = np.column_stack([np.ones(len(d)), st, st ** 2]); yy = (d[y] - d[y].mean()) / d[y].std(); XtXi = np.linalg.inv(Dm.T @ Dm); B = XtXi @ Dm.T @ yy.values
        s2 = ((yy.values - Dm @ B) ** 2).sum() / (len(d) - 3); se = np.sqrt(s2 * np.diag(XtXi)); bl.append(B[1]); sl.append(se[1]); bq.append(B[2]); sq.append(se[2]); coh.append(acc)
    for nm, b, se in [('linear', np.array(bl), np.array(sl)), ('quadratic', np.array(bq), np.array(sq))]:
        w = 1 / se ** 2; mu = (w * b).sum() / w.sum(); Q = (w * (b - mu) ** 2).sum(); tau = max(0, (Q - (len(b) - 1)) / (w.sum() - (w ** 2).sum() / w.sum())); ws = 1 / (se ** 2 + tau); mu = (ws * b).sum() / ws.sum(); z = mu / np.sqrt(1 / ws.sum())
        rows.append({'score': {'A': 'activity score', 'C': 'composition score', 'nas': 'histological NAS'}[y], 'term on stage': nm, 'cohorts': len(b), 'meta beta (SD per stage or stage^2)': round(mu, 3), 'z': round(z, 2), 'P': 2 * stats.norm.sf(abs(z)), 'cohorts with negative sign': int((b < 0).sum())})
M3 = pd.DataFrame(rows); M3.to_csv(f'{OUT}/Table_M3_stage_trajectory_shape.csv', index=False); print(M3.to_string(index=False), flush=True)
r = [(acc, *stats.spearmanr(d.A, d.C)) for acc, d in P.groupby('cohort')]; print('rho(A, C) per cohort', [(a, round(b, 2), '%.1e' % c) for a, b, c in r], flush=True)

# ---------- (2) longitudinal ----------
S7 = sets([c for c in COHORTS if c != 'GSE193066']); print('gene sets without GSE193066', {k: len(v) for k, v in S7.items()}, flush=True)
X = pd.read_csv(f'{GEO}/GSE193066_NAFLD.HUn164.gct.gz', sep='\t', skiprows=2); X.index = X.gene_id.str.split(';').str[-1]; X = X.drop(columns=['gene_name', 'gene_id']); X = to_ids(X); X = X.loc[X.index.intersection(NAMES.index)]; X = X[X.median(axis=1) >= 1]
mm = pd.DataFrame({s['title']: {c['tag']: c['value'] for c in s['characteristics']} for s in REC['GSE193066']['samples']}).T.reindex(X.columns)
sc = scores(np.log2(X + 1), S7); sc['stage'] = mm['fibrosis stage'].astype(float).values; sc['nas'] = mm['nafld activity score'].astype(float).values; sc['age'] = mm.age.astype(float).values
for c in ['A', 'C']: sc[c] = (sc[c] - sc.loc[mm.biopsy.values == '1st biopsy', c].mean()) / sc.loc[mm.biopsy.values == '1st biopsy', c].std()
first = {s: (s[:-2] + '_1' if s[:-2] + '_1' in sc.index else s[:-2]) for s in sc.index if s.endswith('_2')}; second = [s for s in first if first[s] in sc.index]; a, b = sc.loc[[first[s] for s in second]], sc.loc[second]
LP = pd.DataFrame({'patient': [x[:-2] for x in second], 'dt_years': b.age.values - a.age.values, 'A0': a.A.values, 'A1': b.A.values, 'C0': a.C.values, 'C1': b.C.values, 'NAS0': a.nas.values, 'NAS1': b.nas.values, 'stage0': a.stage.values, 'stage1': b.stage.values}).set_index('patient')
for v in ['A', 'C', 'NAS', 'stage']: LP['d' + v] = LP[v + '1'] - LP[v + '0']
LP.round(4).to_csv(f'{OUT}/Table_M4_longitudinal_pairs.csv')
print('pairs', len(LP), '| interval years', LP.dt_years.describe()[['min', '50%', 'max']].round(1).to_dict(), '| dNAS', LP.dNAS.value_counts().sort_index().to_dict(), '| dstage', LP.dstage.value_counts().sort_index().to_dict(), flush=True)
print('baseline agreement of scores with histology: rho(A0, NAS0) %.2f P %.1e | rho(C0, stage0) %.2f P %.1e' % (*stats.spearmanr(LP.A0, LP.NAS0), *stats.spearmanr(LP.C0, LP.stage0)))
print('first biopsies of all 106: rho(A, NAS) %.2f | rho(C, stage) %.2f' % (stats.spearmanr(sc.A[mm.biopsy.values == '1st biopsy'], sc.nas[mm.biopsy.values == '1st biopsy'])[0], stats.spearmanr(sc.C[mm.biopsy.values == '1st biopsy'], sc.stage[mm.biopsy.values == '1st biopsy'])[0]))
zs = lambda v: (v - v.mean()) / (v.std() or 1)


def fit(y, xs, lab):
    Dm = np.column_stack([np.ones(len(LP))] + [zs(LP[x]).values for x in xs]); yy = zs(LP[y]).values; XtXi = np.linalg.inv(Dm.T @ Dm); B = XtXi @ Dm.T @ yy; df = len(LP) - Dm.shape[1]
    s2 = ((yy - Dm @ B) ** 2).sum() / df; se = np.sqrt(s2 * np.diag(XtXi)); r2 = 1 - ((yy - Dm @ B) ** 2).sum() / (yy ** 2).sum()
    return [{'level': lab, 'outcome': y, 'predictor': x, 'standardised beta': round(B[i + 1], 3), 'SE': round(se[i + 1], 3), 't': round(B[i + 1] / se[i + 1], 2), 'P': 2 * stats.t.sf(abs(B[i + 1] / se[i + 1]), df), 'R2 of model': round(r2, 3), 'n': len(LP)} for i, x in enumerate(xs)]


rows = fit('dC', ['A0', 'C0', 'dt_years'], 'transcriptome') + fit('dA', ['A0', 'C0', 'dt_years'], 'transcriptome') + fit('dstage', ['NAS0', 'stage0', 'dt_years'], 'histology') + fit('dNAS', ['NAS0', 'stage0', 'dt_years'], 'histology')
rows += fit('dstage', ['A0', 'C0', 'dt_years'], 'transcriptome -> histology') + fit('dC', ['dA'], 'coupling of changes') + fit('dstage', ['dNAS'], 'coupling of changes') + fit('dC', ['dNAS'], 'coupling of changes') + fit('dA', ['dNAS'], 'coupling of changes') + fit('dC', ['dstage'], 'coupling of changes')
M5 = pd.DataFrame(rows); M5.to_csv(f'{OUT}/Table_M5_longitudinal_model.csv', index=False); print(M5.to_string(index=False), flush=True)
# unstandardised one-step matrix  [dA, dC] = b + M [A0, C0]
Dm = np.column_stack([np.ones(len(LP)), LP.A0, LP.C0]); Bm = np.linalg.lstsq(Dm, LP[['dA', 'dC']].values, rcond=None)[0]; Mx = Bm[1:].T; fp = -np.linalg.solve(Mx, Bm[0]); ev = np.linalg.eigvals(Mx)
print('one-step map: intercept', Bm[0].round(3), '| M (rows dA, dC; columns A0, C0)', Mx.round(3).tolist(), '| fixed point (A*, C*)', fp.round(2), '| eigenvalues', np.round(ev, 3), '| median interval %.1f y' % LP.dt_years.median(), flush=True)
pickle.dump({'b': Bm[0], 'M': Mx, 'fp': fp}, open(f'{OUT}/evolution_map.pkl', 'wb'))
for nm, w in [('dNAS < 0', LP.dNAS < 0), ('dNAS >= 0', LP.dNAS >= 0)]:
    d = LP[w]; print(nm, 'n', len(d), '| median dA %.2f' % d.dA.median(), '| median dC %.2f' % d.dC.median(), '| dstage', d.dstage.value_counts().sort_index().to_dict())
print('dA by dNAS direction: Mann-Whitney P %.2g | dC by dNAS direction: P %.2g' % (stats.mannwhitneyu(LP.dA[LP.dNAS < 0], LP.dA[LP.dNAS >= 0]).pvalue, stats.mannwhitneyu(LP.dC[LP.dNAS < 0], LP.dC[LP.dNAS >= 0]).pvalue))
print('DONE', flush=True)
