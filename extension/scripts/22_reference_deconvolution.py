"""22 — Reference-based deconvolution of bulk liver cohorts and the two-axis model re-estimated with reference-based fractions.

Reference: GSE115469 (MacParland 2018; 8,444 liver cells, 5 donors), collapsed to seven populations.
Methods:   (1) NNLS, (2) nu-SVR (CIBERSORT-style), (3) dampened weighted NNLS (DWLS-style).
Models (per cohort, OLS on log2 normalised expression, then DerSimonian-Laird meta-analysis):
    U   : expr ~ [sex] + IEG + fibrosis + NAS
    M   : U + six marker-based composition scores (the model used so far, re-estimated with OLS for a like-for-like comparison)
    R_* : U + reference-based fractions of the six non-hepatocyte populations (one model per method)

Usage: python 22_reference_deconvolution.py <repo_root> <geo_dir> <geo_series.pkl> <ref_dir> <outdir>
"""
import os, sys, pickle, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore')
from scipy.optimize import nnls
from scipy import stats
from sklearn.svm import NuSVR

ROOT, GEO, SERIES, REF, OUT = sys.argv[1:6]
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
from common import MARKERS, inter  # noqa: E402

os.makedirs(OUT, exist_ok=True)
IEG = ['FOS', 'FOSB', 'JUN', 'JUNB', 'EGR1', 'EGR2', 'ATF3', 'NR4A1', 'IER2', 'ZFP36', 'DUSP1', 'KLF2', 'KLF6', 'BTG2', 'SOCS3', 'PPP1R15A']
Xd, keep = pd.read_pickle(inter('expr.pkl')); M = pd.read_pickle(inter('meta.pkl')); counts = pd.read_pickle(inter('counts.pkl'))
NAMES = keep.drop_duplicates('gene_id').set_index('gene_id').gene_name.astype(str)
sym2id = pd.Series(NAMES.index, index=NAMES.values); sym2id = sym2id[~sym2id.index.duplicated()]
REC = {r['accession']: r for r in pickle.load(open(SERIES, 'rb'))}
COHORTS = ['GSE130970', 'GSE135251', 'GSE162694', 'GSE174478', 'GSE281797', 'GSE193066', 'GSE192959', 'GSE193080']


def meta(acc, key=lambda t: t):
    return pd.DataFrame({key(s['title']): {c['tag'].strip().lower(): c['value'] for c in s['characteristics']} for s in REC[acc]['samples']}).T


def to_ids(X):
    idx = pd.Index(X.index.astype(str))
    if idx.str.startswith('ENSG').mean() > 0.5: X.index = idx.str.split('.').str[0]
    else: X.index = sym2id.reindex(idx).values; X = X[X.index.notna()]
    return X.groupby(level=0).sum()


def load(acc):
    if acc in ('GSE130970', 'GSE135251', 'GSE162694'):
        s = M.index[M.cohorte == acc]; m = pd.DataFrame({'fib': M.loc[s, 'orden'].astype(float), 'nas': M.loc[s, 'nas'].astype(float), 'sexo': M.loc[s, 'sexo']})
        return counts[acc].loc[:, s], m, True
    if acc == 'GSE174478':
        X = pd.read_csv(f'{GEO}/GSE174478_raw_gene_counts_matrix.txt.gz', sep='\t', index_col=0); m = meta(acc, lambda t: t.split()[-1])
        return X, pd.DataFrame({'fib': m['fibrosis stage'].astype(float) + 1, 'nas': m['nafld activity score'].astype(float), 'sexo': m['sex']}), True
    if acc == 'GSE281797':
        X = pd.read_csv(f'{GEO}/GSE281797_GeneCount.txt.gz', sep='\t', index_col=0); X = X.select_dtypes('number'); m = meta(acc)
        if len(set(X.columns) & set(m.index)) < 10:
            m.index = X.columns[:len(m)] if len(m) == X.shape[1] else m.index
        return X, pd.DataFrame({'fib': m['fibrosis grade'].astype(float) + 1, 'nas': m['nafld activity_score'].astype(float), 'sexo': m['gender']}), True
    fn = {'GSE193066': 'GSE193066_NAFLD.HUn106.gct.gz', 'GSE192959': 'GSE192959_NAFLD.TUn48.gct.gz', 'GSE193080': 'GSE193080_NAFLD.KUTHn59.gct.gz'}[acc]
    X = pd.read_csv(f'{GEO}/{fn}', sep='\t', skiprows=2); X.index = X.gene_id.str.split(';').str[-1]; X = X.drop(columns=['gene_name', 'gene_id']); m = meta(acc)
    return X, pd.DataFrame({'fib': m['fibrosis stage'].astype(float) + 1, 'nas': m['nafld activity score'].astype(float), 'sexo': m['sex']}), False


# ---------- reference signature ----------
GROUPS = {'Hepatocyte': 'Hepatocyte_', 'Cholangiocyte': 'Cholangiocytes', 'HSC': 'Hepatic_Stellate', 'Endothelial': 'LSEC|endothelial',
          'Macrophage': 'Macrophage', 'T_NK': 'T_Cells|NK-like', 'B_plasma': 'B_Cells|Plasma'}
ct = pd.read_csv(f'{REF}/GSE115469_CellClusterType.txt.gz', sep='\t').set_index('CellName')
R = pd.read_pickle(f'{REF}/macparland.pkl'); R = R.loc[:, R.columns.intersection(ct.index)]
print('reference', R.shape, '| value range', float(R.values.min()), float(R.values.max()), '| share of integer values %.2f' % float((R.iloc[:2000, :300].values % 1 == 0).mean()), flush=True)
lab = pd.Series(index=R.columns, dtype=object); typ = ct.CellType.reindex(R.columns)
for g, p in GROUPS.items(): lab[typ.str.contains(p, case=False).values] = g
lab = lab.dropna(); R = R[lab.index]; donor = ct.Sample.reindex(R.columns)
print('cells per population', lab.value_counts().to_dict(), flush=True)
R.index = sym2id.reindex(R.index).values; R = R[R.index.notna()]; R = R.groupby(level=0).sum()
lin = 2 ** R - 1                                                      # deposited values are log2(normalised count + 1)
lin = lin / lin.sum() * 1e4
SIGd = lin.T.groupby([lab.values, donor.values]).mean().T            # gene x (population, donor)
SIG = SIGd.T.groupby(level=0).mean().T[list(GROUPS)]                   # mean over donors
SIGALL = SIG.copy()
mk = {}
for g in GROUPS:
    oth = SIG.drop(columns=g).max(axis=1); fc = np.log2((SIG[g] + 0.05) / (oth + 0.05)); ok = SIG[g] > np.quantile(SIG[g][SIG[g] > 0], 0.5)
    mk[g] = fc[ok].sort_values(ascending=False).head(80).index.tolist()
SGENES = sorted(set(sum(mk.values(), [])))
pd.concat([SIG.loc[SGENES].round(4), pd.Series({x: g for g, v in mk.items() for x in v}, name='marker_of'), NAMES.reindex(SGENES).rename('gene_name')], axis=1).to_csv(f'{OUT}/Table_G1_reference_signature.csv')
print('signature genes', len(SGENES), '| examples', {g: NAMES.reindex(v[:6]).tolist() for g, v in mk.items()}, flush=True)


def deconv(Bn):
    """Bn: gene x sample linear normalised bulk restricted to signature genes. Returns dict method -> sample x population fractions."""
    uni = SIGALL.index.intersection(Bn.index)                            # both profiles are scaled to 1e4 over the shared gene universe, so coefficients are RNA fractions
    Sall = SIGALL.loc[uni]; Sall = Sall / Sall.sum() * 1e4; Ball = Bn.loc[uni]; Ball = Ball / Ball.sum() * 1e4
    g = [x for x in SGENES if x in uni]; S = Sall.loc[g].values; B = Ball.loc[g].values
    out = {k: np.zeros((B.shape[1], S.shape[1])) for k in ['NNLS', 'nuSVR', 'wNNLS']}
    Sz = (S - S.mean()) / S.std()
    for j in range(B.shape[1]):
        y = B[:, j]; p, _ = nnls(S, y); out['NNLS'][j] = p
        w = p.copy()                                                     # dampened weighted NNLS: weights 1/(prediction)^2, capped
        for _ in range(20):
            pred = np.maximum(S @ w, 1e-6); wt = 1 / pred ** 2; wt = np.minimum(wt, np.quantile(wt, 0.9)); sw = np.sqrt(wt / wt.max())
            w2, _ = nnls(S * sw[:, None], y * sw)
            if np.abs(w2 - w).sum() < 1e-6 * max(w.sum(), 1e-9): w = w2; break
            w = w2
        out['wNNLS'][j] = w
        yz = (y - y.mean()) / y.std(); best = None
        for nu in (0.25, 0.5, 0.75):
            m_ = NuSVR(kernel='linear', nu=nu, C=1.0).fit(Sz, yz); c = np.maximum(m_.coef_.ravel(), 0); c = c / c.sum() if c.sum() > 0 else c
            rm = np.sqrt(((Sz @ c - yz) ** 2).mean())
            if best is None or rm < best[0]: best = (rm, c)
        out['nuSVR'][j] = best[1]
    return {k: pd.DataFrame(v / np.maximum(v.sum(1, keepdims=True), 1e-12), index=Bn.columns, columns=list(GROUPS)) for k, v in out.items()}


def ols(L, md, terms):
    Dm = pd.get_dummies(md[terms], drop_first=True).astype(float); Dm.insert(0, 'const', 1.0); Dv = Dm.values; Y = L.values.T
    XtXi = np.linalg.pinv(Dv.T @ Dv); B = XtXi @ Dv.T @ Y; Rr = Y - Dv @ B; df = Y.shape[0] - np.linalg.matrix_rank(Dv)
    se = np.sqrt((Rr ** 2).sum(0)[None, :] / df * np.diag(XtXi)[:, None]); o = {}
    for t in ['fib', 'nas']:
        j = list(Dm.columns).index(t); o[t] = (pd.Series(B[j], index=L.index), pd.Series(se[j], index=L.index))
    return o


PER, FR = {}, []
for acc in COHORTS:
    X, m, raw = load(acc); X = to_ids(X); X = X.loc[:, ~X.columns.duplicated()]; m = m[~m.index.duplicated()]
    s = [c for c in X.columns if c in m.index and m.loc[c, ['fib', 'nas']].notna().all()]; X = X.loc[X.index.intersection(NAMES.index), s]; m = m.loc[s]
    if raw:
        Xr = X.round(); e = Xr[Xr.median(axis=1) >= 10]; lg = np.log(e.replace(0, np.nan)); sf = np.exp(lg.sub(lg.mean(axis=1), axis=0).median()); N = X / sf
    else:
        N = X
    F = deconv(N)
    Xe = N[X.median(axis=1) >= (10 if raw else 1)]; L = np.log2(Xe + 1); names = NAMES.reindex(L.index)
    Z = ((L.T - L.mean(axis=1)) / L.std(axis=1).replace(0, 1)).T
    md = pd.DataFrame({ct_: Z[names.str.match(p).values].mean() for ct_, p in MARKERS.items()}); md['ieg'] = Z[names.isin(IEG).values].mean()
    md['fib'] = m.fib.values; md['nas'] = m.nas.values; cov = []
    sx = m.sexo.astype(str).str[0].str.upper()
    if set(sx) <= {'F', 'M'} and sx.nunique() == 2: md['sexo'] = sx.values; cov = ['sexo']
    res = {}
    for mod, extra in [('U', []), ('M', list(MARKERS))]:
        o = ols(L, md, cov + extra + ['ieg', 'fib', 'nas'])
        for t in o: res[f'{mod}_{t}_lfc'], res[f'{mod}_{t}_se'] = o[t]
    for k, f in F.items():
        cols = [c for c in GROUPS if c != 'Hepatocyte']; md2 = md.copy()
        for c in cols: md2['f_' + c] = f[c].values
        o = ols(L, md2, cov + ['f_' + c for c in cols] + ['ieg', 'fib', 'nas'])
        for t in o: res[f'R_{k}_{t}_lfc'], res[f'R_{k}_{t}_se'] = o[t]
        ff = f.copy(); ff.columns = [f'{k}_{c}' for c in ff.columns]; md = pd.concat([md, ff], axis=1)
    PER[acc] = pd.DataFrame(res); md['cohort'] = acc; FR.append(md)
    print(acc, 'n', len(s), 'genes', len(L), flush=True)
    for k in F: print('   mean fractions', k, F[k].mean().round(3).to_dict(), flush=True)
FRA = pd.concat(FR); FRA.round(4).to_csv(f'{OUT}/Table_G2_fractions_per_sample.csv'); pickle.dump(PER, open(f'{OUT}/deconv_models_per_cohort.pkl', 'wb'))


# ---------- meta-analysis ----------
def bh(p):
    p = np.asarray(p, float); ok = ~np.isnan(p); q = np.full(p.shape, np.nan); o = np.argsort(p[ok]); r = p[ok][o] * ok.sum() / (np.arange(ok.sum()) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]; t = np.empty(ok.sum()); t[o] = np.minimum(r, 1); q[ok] = t; return q


def dl(key):
    b = pd.DataFrame({a: PER[a][key + '_lfc'] for a in COHORTS}); se = pd.DataFrame({a: PER[a][key + '_se'] for a in COHORTS}); k = b.notna().sum(1); ok = k >= 5; b, se, k = b[ok], se[ok], k[ok]
    w = 1 / se ** 2; mu = (w * b).sum(1) / w.sum(1); Q = (w * b.sub(mu, axis=0) ** 2).sum(1); tau = ((Q - (k - 1)) / (w.sum(1) - (w ** 2).sum(1) / w.sum(1))).clip(lower=0)
    ws = 1 / se.add(tau, axis=0).where(se.notna()) ; ws = 1 / (se ** 2).add(tau, axis=0); mu = (ws * b).sum(1) / ws.sum(1); sem = np.sqrt(1 / ws.sum(1)); z = mu / sem; p = 2 * stats.norm.sf(z.abs())
    zc = b / se; same = (np.sign(zc).eq(np.sign(mu), axis=0) & zc.notna()).sum(1); nom = ((zc.abs() > 1.96) & np.sign(zc).eq(np.sign(mu), axis=0)).sum(1)
    q = pd.Series(bh(p), index=b.index)
    return pd.DataFrame({key + '_lfc': mu, key + '_z': z, key + '_q': q, key + '_robust': (q < 0.05) & (same >= k - 1) & (nom >= 3)})


KEYS = [f'{m_}_{t}' for m_ in ['U', 'M', 'R_NNLS', 'R_nuSVR', 'R_wNNLS'] for t in ['fib', 'nas']]
T = pd.concat([dl(k) for k in KEYS], axis=1); T.insert(0, 'gene_name', NAMES.reindex(T.index)); T.round(5).to_csv(f'{OUT}/Table_G5_two_axes_reference_adjusted_per_gene.csv')

rows = []
for k in KEYS:
    r_ = T[k + '_robust'].fillna(False); rows.append({'model': k.rsplit('_', 1)[0], 'axis': k.rsplit('_', 1)[1], 'genes tested': int(T[k + '_z'].notna().sum()), 'robust genes': int(r_.sum()),
                                                      'up': int((r_ & (T[k + '_z'] > 0)).sum()), 'down': int((r_ & (T[k + '_z'] < 0)).sum())})
S = pd.DataFrame(rows)
for ax in ['fib', 'nas']:
    for k in ['R_NNLS', 'R_nuSVR', 'R_wNNLS']:
        a, b = T[f'M_{ax}_z'], T[f'{k}_{ax}_z']; ok = a.notna() & b.notna(); rho = stats.spearmanr(a[ok], b[ok]); ra, rb = T[f'M_{ax}_robust'].fillna(False), T[f'{k}_{ax}_robust'].fillna(False)
        S.loc[(S.model == k) & (S.axis == ax), ['rho z vs marker-adjusted', 'P', 'robust in both', 'Jaccard', 'sign agreement in marker-robust']] = [round(rho[0], 3), rho[1], int((ra & rb).sum()), round((ra & rb).sum() / max((ra | rb).sum(), 1), 3), round((np.sign(a[ra]) == np.sign(b[ra])).mean(), 3) if ra.sum() else np.nan]
S.to_csv(f'{OUT}/Table_G6_model_comparison.csv', index=False); print(S.to_string(index=False), flush=True)

# ---------- agreement of fractions with marker scores, and fractions along the two axes ----------
pair = {'Hepatocyte': 'Hepatocito', 'Cholangiocyte': 'Colangiocito', 'HSC': 'HSC', 'Endothelial': 'Endotelio', 'Macrophage': 'Macrofago', 'T_NK': 'Linfocito'}
rows = []
for k in ['NNLS', 'nuSVR', 'wNNLS']:
    for g, mkr in pair.items():
        rr = [stats.spearmanr(d[f'{k}_{g}'], d[mkr])[0] for _, d in FRA.groupby('cohort')]
        rows.append({'method': k, 'population': g, 'marker score': mkr, 'median rho across cohorts': round(float(np.nanmedian(rr)), 3), 'min': round(float(np.nanmin(rr)), 3), 'max': round(float(np.nanmax(rr)), 3), 'cohorts rho>0.5': int((np.array(rr) > 0.5).sum())})
G3 = pd.DataFrame(rows); G3.to_csv(f'{OUT}/Table_G3_fraction_vs_marker_score.csv', index=False); print(G3.to_string(index=False), flush=True)
rows = []
for k in ['NNLS', 'nuSVR', 'wNNLS']:
    for g in list(GROUPS):
        bb = {'fib': [], 'nas': []}
        for _, d in FRA.groupby('cohort'):
            y = d[f'{k}_{g}'].values; y = (y - y.mean()) / (y.std() or 1); Dv = np.column_stack([np.ones(len(d)), d.fib.values, d.nas.values]); XtXi = np.linalg.pinv(Dv.T @ Dv); B = XtXi @ Dv.T @ y
            s2 = ((y - Dv @ B) ** 2).sum() / (len(y) - 3); se = np.sqrt(s2 * np.diag(XtXi)); bb['fib'].append((B[1], se[1])); bb['nas'].append((B[2], se[2]))
        r_ = {'method': k, 'population': g}
        for ax in bb:
            b = np.array([x[0] for x in bb[ax]]); se = np.array([x[1] for x in bb[ax]]); w = 1 / se ** 2; mu = (w * b).sum() / w.sum(); Q = (w * (b - mu) ** 2).sum(); tau = max(0, (Q - (len(b) - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
            ws = 1 / (se ** 2 + tau); mu = (ws * b).sum() / ws.sum(); z = mu / np.sqrt(1 / ws.sum()); r_[f'{ax} beta (SD per unit)'] = round(mu, 4); r_[f'{ax} z'] = round(z, 2); r_[f'{ax} P'] = 2 * stats.norm.sf(abs(z)); r_[f'{ax} cohorts same sign'] = int((np.sign(b) == np.sign(mu)).sum())
        rows.append(r_)
G4 = pd.DataFrame(rows); G4.to_csv(f'{OUT}/Table_G4_fractions_vs_fibrosis_and_NAS.csv', index=False); pd.set_option('display.width', 250); print(G4.to_string(index=False), flush=True)
