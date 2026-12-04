"""25 — Sensitivity of the two-axis model: reference-based composition with pyDESeq2, patients-only samples, and adjustment for a surgery score.

Per cohort (pyDESeq2 on raw counts where available, OLS on log2(x+1) otherwise), then DerSimonian-Laird meta-analysis:
    R   : expr ~ [sex] + six reference-based fractions (weighted NNLS, step 22) + IEG + fibrosis + NAS          all samples
    Ap  : expr ~ [sex] + six marker-based composition scores + IEG + fibrosis + NAS                             patients only
          (histologically normal / control livers removed; F4 of GSE162694 removed because they are explants)
    S   : model A of step 21 + surgery score (OLS in all cohorts)                                               all samples
          surgery score = mean z of the 100 genes most induced in paired surgical vs non-surgical biopsies with dexamethasone
          (GSE320593, step 23), excluding IEG genes and genes of the robust activity or fibrosis sets.

Usage: python 25_axes_sensitivity_deseq2.py <repo_root> <geo_dir> <geo_series.pkl> <Table_G2.csv> <Table_H1.csv> <Table_D1.csv> <cache_dir> <outdir>
"""
import os, sys, pickle, warnings, numpy as np, pandas as pd
from scipy import stats
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
warnings.filterwarnings('ignore')

ROOT, GEO, SERIES, G2F, H1F, D1F, CACHE, OUT = sys.argv[1:9]
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
from common import MARKERS, inter  # noqa: E402

os.makedirs(OUT, exist_ok=True); os.makedirs(CACHE, exist_ok=True)
NCPU = min(16, os.cpu_count() or 1)
IEG = ['FOS', 'FOSB', 'JUN', 'JUNB', 'EGR1', 'EGR2', 'ATF3', 'NR4A1', 'IER2', 'ZFP36', 'DUSP1', 'KLF2', 'KLF6', 'BTG2', 'SOCS3', 'PPP1R15A']
Xd, keep = pd.read_pickle(inter('expr.pkl')); M = pd.read_pickle(inter('meta.pkl')); counts = pd.read_pickle(inter('counts.pkl'))
NAMES = keep.drop_duplicates('gene_id').set_index('gene_id').gene_name.astype(str)
sym2id = pd.Series(NAMES.index, index=NAMES.values); sym2id = sym2id[~sym2id.index.duplicated()]
REC = {r['accession']: r for r in pickle.load(open(SERIES, 'rb'))}
COHORTS = ['GSE130970', 'GSE135251', 'GSE162694', 'GSE174478', 'GSE281797', 'GSE193066', 'GSE192959', 'GSE193080']
G2 = pd.read_csv(G2F, index_col=0); H1 = pd.read_csv(H1F, index_col=0); D1 = pd.read_csv(D1F, index_col=0)
FR = ['wNNLS_Cholangiocyte', 'wNNLS_HSC', 'wNNLS_Endothelial', 'wNNLS_Macrophage', 'wNNLS_T_NK', 'wNNLS_B_plasma']
excl = set(D1.index[D1.A_nas_robust.astype(bool) | D1.U_nas_robust.astype(bool) | D1.U_fib_robust.astype(bool) | D1.A_fib_robust.astype(bool)]) | set(NAMES.index[NAMES.isin(IEG)])
h = H1[(H1.surgery_DEX_padj < 0.05) & (H1.surgery_DEX_lfc > 0) & ~H1.index.isin(excl)].sort_values('surgery_DEX_stat', ascending=False)
SURG = h.head(100).index.tolist(); print('surgery score genes', len(SURG), NAMES.reindex(SURG[:12]).tolist(), flush=True)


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


def fit(X, L, md, terms, raw, tag, out):
    md = md.copy()
    for t in terms:
        if t not in ('sexo', 'fib', 'nas'): md[t] = (md[t] - md[t].mean()) / (md[t].std() or 1)
    if raw:
        dds = DeseqDataSet(counts=X.T.astype(int), metadata=md, design='~ ' + ' + '.join(terms), refit_cooks=False, quiet=True, n_cpus=NCPU); dds.deseq2()
        cols = list(dds.obsm['design_matrix'].columns)
        for term in ['fib', 'nas']:
            v = np.zeros(len(cols)); v[cols.index(term)] = 1
            st = DeseqStats(dds, contrast=v, cooks_filter=False, independent_filter=False, quiet=True, n_cpus=NCPU); st.summary()
            out[f'{tag}_{term}_lfc'] = st.results_df.log2FoldChange; out[f'{tag}_{term}_se'] = st.results_df.lfcSE
    else:
        Dm = pd.get_dummies(md[terms], drop_first=True).astype(float); Dm.insert(0, 'const', 1.0); Dv = Dm.values; Y = L.values.T
        XtXi = np.linalg.pinv(Dv.T @ Dv); B = XtXi @ Dv.T @ Y; Rr = Y - Dv @ B; df = Y.shape[0] - np.linalg.matrix_rank(Dv)
        se = np.sqrt((Rr ** 2).sum(0)[None, :] / df * np.diag(XtXi)[:, None])
        for term in ['fib', 'nas']:
            j = list(Dm.columns).index(term); out[f'{tag}_{term}_lfc'] = pd.Series(B[j], index=L.index); out[f'{tag}_{term}_se'] = pd.Series(se[j], index=L.index)


PER, SC = {}, []
for acc in COHORTS:
    cf = f'{CACHE}/s25_{acc}.pkl'
    if os.path.exists(cf):
        PER[acc], s_ = pickle.load(open(cf, 'rb')); SC.append(s_); print(acc, 'cached', flush=True); continue
    X, m, raw = load(acc); X = to_ids(X); X = X.loc[:, ~X.columns.duplicated()]; m = m[~m.index.duplicated()]
    s = [c for c in X.columns if c in m.index and m.loc[c, ['fib', 'nas']].notna().all()]; X = X.loc[X.index.intersection(NAMES.index), s]; m = m.loc[s]
    X = X[X.median(axis=1) >= (10 if raw else 1)]; names = NAMES.reindex(X.index)
    if raw:
        X = X.round(); lg = np.log(X.replace(0, np.nan)); sf = np.exp(lg.sub(lg.mean(axis=1), axis=0).median()); L = np.log2(X / sf + 1)
    else:
        L = np.log2(X + 1)
    Z = ((L.T - L.mean(axis=1)) / L.std(axis=1).replace(0, 1)).T
    md = pd.DataFrame({ct: Z[names.str.match(p).values].mean() for ct, p in MARKERS.items()}); md['ieg'] = Z[names.isin(IEG).values].mean(); md['surgery_score'] = Z.reindex(SURG).dropna().mean()
    md['fib'] = m.fib.values; md['nas'] = m.nas.values; cov = []
    sx = m.sexo.astype(str).str[0].str.upper()
    if set(sx) <= {'F', 'M'} and sx.nunique() == 2: md['sexo'] = sx.values; cov = ['sexo']
    g2 = G2[G2.cohort == acc].reindex(md.index); assert g2[FR].notna().all().all(), acc
    for c in FR: md[c] = g2[c].values
    fr = [c for c in FR if md[c].std() > 0]; out = {}
    fit(X, L, md, cov + fr + ['ieg', 'fib', 'nas'], raw, 'R', out)
    pat = (md.fib >= 1) & ~((acc == 'GSE162694') & (md.fib == 5)); n_pat = int(pat.sum())
    if n_pat < len(md):
        mp = md[pat]; cv = cov if (not cov or mp.sexo.nunique() == 2) else []
        fit(X.loc[:, mp.index], L.loc[:, mp.index], mp, cv + list(MARKERS) + ['ieg', 'fib', 'nas'], raw, 'Ap', out)
    else:                                                                # nothing removed: model A of step 21 applies unchanged
        a0 = pd.read_pickle(os.path.join(OUT, '..', 'block4', 'two_axes_per_cohort.pkl'))[acc]
        for t in ['fib', 'nas']: out[f'Ap_{t}_lfc'] = a0[f'A_{t}_lfc']; out[f'Ap_{t}_se'] = a0[f'A_{t}_se']
    fit(X, L, md, cov + list(MARKERS) + ['surgery_score', 'ieg', 'fib', 'nas'], False, 'S', out)
    fit(X, L, md, cov + list(MARKERS) + ['ieg', 'fib', 'nas'], False, 'Aols', out)
    T = pd.DataFrame(out); md['cohort'] = acc; md['patient_only_set'] = pat.values
    pickle.dump((T, md), open(cf, 'wb')); PER[acc] = T; SC.append(md)
    print(acc, 'n', len(md), '| patients only', n_pat, '| genes', len(T), 'pyDESeq2' if raw else 'OLS', '| rho(surgery score, NAS) %.2f' % stats.spearmanr(md.surgery_score, md.nas)[0], flush=True)
SCA = pd.concat(SC); SCA.index.name = 'sample'; SCA[['cohort', 'fib', 'nas', 'ieg', 'surgery_score', 'patient_only_set']].round(4).to_csv(f'{OUT}/Table_S1_surgery_score_per_sample.csv')


def bh(p):
    p = np.asarray(p, float); ok = ~np.isnan(p); q = np.full(p.shape, np.nan); o = np.argsort(p[ok]); r = p[ok][o] * ok.sum() / (np.arange(ok.sum()) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]; t = np.empty(ok.sum()); t[o] = np.minimum(r, 1); q[ok] = t; return q


def dl(key):
    b = pd.DataFrame({a: PER[a][key + '_lfc'] for a in COHORTS}); se = pd.DataFrame({a: PER[a][key + '_se'] for a in COHORTS}); k = b.notna().sum(1); ok = k >= 5; b, se, k = b[ok], se[ok], k[ok]
    w = 1 / se ** 2; mu = (w * b).sum(1) / w.sum(1); Q = (w * b.sub(mu, axis=0) ** 2).sum(1); tau = ((Q - (k - 1)) / (w.sum(1) - (w ** 2).sum(1) / w.sum(1))).clip(lower=0)
    ws = 1 / (se ** 2).add(tau, axis=0); mu = (ws * b).sum(1) / ws.sum(1); sem = np.sqrt(1 / ws.sum(1)); z = mu / sem; p = 2 * stats.norm.sf(z.abs())
    zc = b / se; same = (np.sign(zc).eq(np.sign(mu), axis=0) & zc.notna()).sum(1); nom = ((zc.abs() > 1.96) & np.sign(zc).eq(np.sign(mu), axis=0)).sum(1); q = pd.Series(bh(p), index=b.index)
    return pd.DataFrame({key + '_lfc': mu, key + '_z': z, key + '_q': q, key + '_robust': (q < 0.05) & (same >= k - 1) & (nom >= 3)})


KEYS = [f'{m_}_{t}' for m_ in ['R', 'Ap', 'S', 'Aols'] for t in ['fib', 'nas']]
T = pd.concat([dl(k) for k in KEYS], axis=1); T.insert(0, 'gene_name', NAMES.reindex(T.index))
for c in ['A_fib_z', 'A_nas_z', 'A_fib_robust', 'A_nas_robust', 'U_fib_robust', 'U_nas_robust']: T['primary_' + c] = D1[c].reindex(T.index)
opp = set(H1.index[(H1.surgery_DEX_padj < 0.05)]); T['changed_with_surgery_DEX'] = T.index.isin(opp)
T.round(5).to_csv(f'{OUT}/Table_S2_two_axes_sensitivity_per_gene.csv')
LAB = {'R': 'reference-based fractions (weighted NNLS), pyDESeq2', 'Ap': 'patients only (controls and explant F4 removed), marker-adjusted, pyDESeq2', 'S': 'marker-adjusted + surgery score, OLS', 'Aols': 'marker-adjusted, OLS (reference for S)'}
rows = []
for ax in ['fib', 'nas']:
    pr = T[f'primary_A_{ax}_robust'].fillna(False).astype(bool); pz = T[f'primary_A_{ax}_z']
    rows.append({'model': 'primary: marker-adjusted, pyDESeq2 (step 21)', 'axis': ax, 'robust genes': int(pr.sum())})
    for m_ in ['R', 'Ap', 'S', 'Aols']:
        z = T[f'{m_}_{ax}_z']; r_ = T[f'{m_}_{ax}_robust'].fillna(False); ok = z.notna() & pz.notna(); rho = stats.spearmanr(z[ok], pz[ok]); zp = z[pr].dropna()
        rows.append({'model': LAB[m_], 'axis': ax, 'robust genes': int(r_.sum()), 'rho z vs primary': round(rho[0], 3), 'primary-robust genes still robust': int((pr & r_).sum()), 'primary-robust: same sign': round(float((np.sign(zp) == np.sign(pz[zp.index])).mean()), 3) if len(zp) else np.nan,
                     'primary-robust: same sign and P<0.05': int(((np.sign(zp) == np.sign(pz[zp.index])) & (zp.abs() > 1.96)).sum()), 'primary-robust: median |z|': round(float(zp.abs().median()), 2) if len(zp) else np.nan})
S = pd.DataFrame(rows); S.to_csv(f'{OUT}/Table_S3_sensitivity_summary.csv', index=False); pd.set_option('display.width', 260, 'display.max_columns', 30); print(S.to_string(index=False), flush=True)
# the activity genes that move in the opposite direction with surgery + dexamethasone
pr = T.primary_A_nas_robust.fillna(False).astype(bool); rows = []
for nm, sel in [('activity-robust, changed with surgery+DEX', pr & T.changed_with_surgery_DEX), ('activity-robust, not changed with surgery+DEX', pr & ~T.changed_with_surgery_DEX)]:
    for m_ in ['Ap', 'S', 'R']:
        z = T.loc[sel, f'{m_}_nas_z'].dropna(); pz = T.loc[z.index, 'primary_A_nas_z']
        rows.append({'gene set': nm, 'genes': len(z), 'model': LAB[m_], 'same sign': round(float((np.sign(z) == np.sign(pz)).mean()), 3), 'same sign and P<0.05': int(((np.sign(z) == np.sign(pz)) & (z.abs() > 1.96)).sum()), 'median |z|': round(float(z.abs().median()), 2), 'still robust': int(T.loc[z.index, f'{m_}_nas_robust'].fillna(False).sum())})
S4 = pd.DataFrame(rows); S4.to_csv(f'{OUT}/Table_S4_surgery_sensitive_activity_genes.csv', index=False); print(S4.to_string(index=False), flush=True)
rows = []
for c, d in SCA.groupby('cohort'):
    r1 = stats.spearmanr(d.surgery_score, d.nas); r2 = stats.spearmanr(d.surgery_score, d.fib); dp = d[d.patient_only_set]; r3 = stats.spearmanr(dp.surgery_score, dp.nas)
    rows.append({'cohort': c, 'n': len(d), 'rho surgery score vs NAS': round(r1[0], 3), 'P': r1[1], 'rho vs fibrosis stage': round(r2[0], 3), 'P fib': r2[1], 'n patients only': len(dp), 'rho vs NAS, patients only': round(r3[0], 3), 'P patients only': r3[1],
                 'median score, controls': round(float(d.loc[d.fib == 0, 'surgery_score'].median()), 3) if (d.fib == 0).any() else np.nan, 'median score, patients': round(float(d.loc[d.fib >= 1, 'surgery_score'].median()), 3)})
S5 = pd.DataFrame(rows); S5.to_csv(f'{OUT}/Table_S5_surgery_score_vs_NAS_per_cohort.csv', index=False); print(S5.to_string(index=False), flush=True)
print('DONE', flush=True)
