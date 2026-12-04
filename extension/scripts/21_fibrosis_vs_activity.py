"""21 — Two axes of MASLD within lineages: fibrosis stage and disease activity (NAS), estimated jointly.

Per cohort:  expression ~ [sex] + IEG score + fibrosis stage (ordinal) + NAS            (U: not adjusted for composition)
             expression ~ [sex] + six composition scores + IEG score + fibrosis + NAS   (A: composition-adjusted)
pyDESeq2 on raw counts where available; OLS on log2(x+1) for cohorts that only provide normalised values.
Cohorts: GSE130970, GSE135251, GSE162694 (repo), GSE174478, GSE281797 (counts), GSE193066 (first biopsies), GSE192959, GSE193080.

Usage: python 21_fibrosis_vs_activity.py <repo_root> <geo_dir> <geo_series.pkl> <outdir>
"""
import os, sys, pickle, numpy as np, pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

ROOT, GEO, SERIES, OUT = sys.argv[1:5]
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
from common import MARKERS, inter  # noqa: E402

os.makedirs(OUT, exist_ok=True)
NCPU = min(16, os.cpu_count() or 1)
IEG = ['FOS', 'FOSB', 'JUN', 'JUNB', 'EGR1', 'EGR2', 'ATF3', 'NR4A1', 'IER2', 'ZFP36', 'DUSP1', 'KLF2', 'KLF6', 'BTG2', 'SOCS3', 'PPP1R15A']
Xd, keep = pd.read_pickle(inter('expr.pkl')); M = pd.read_pickle(inter('meta.pkl')); counts = pd.read_pickle(inter('counts.pkl'))
NAMES = keep.drop_duplicates('gene_id').set_index('gene_id').gene_name.astype(str)
sym2id = pd.Series(NAMES.index, index=NAMES.values); sym2id = sym2id[~sym2id.index.duplicated()]
REC = {r['accession']: r for r in pickle.load(open(SERIES, 'rb'))}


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
        if len(set(X.columns) & set(m.index)) < 10:   # match by GSM order when titles differ from column names
            m.index = X.columns[:len(m)] if len(m) == X.shape[1] else m.index
        return X, pd.DataFrame({'fib': m['fibrosis grade'].astype(float) + 1, 'nas': m['nafld activity_score'].astype(float), 'sexo': m['gender']}), True
    fn = {'GSE193066': 'GSE193066_NAFLD.HUn106.gct.gz', 'GSE192959': 'GSE192959_NAFLD.TUn48.gct.gz', 'GSE193080': 'GSE193080_NAFLD.KUTHn59.gct.gz'}[acc]
    X = pd.read_csv(f'{GEO}/{fn}', sep='\t', skiprows=2); X.index = X.gene_id.str.split(';').str[-1]; X = X.drop(columns=['gene_name', 'gene_id']); m = meta(acc)
    return X, pd.DataFrame({'fib': m['fibrosis stage'].astype(float) + 1, 'nas': m['nafld activity score'].astype(float), 'sexo': m['sex']}), False


def run(acc):
    X, m, raw = load(acc); X = to_ids(X); X = X.loc[:, ~X.columns.duplicated()]; m = m[~m.index.duplicated()]
    s = [c for c in X.columns if c in m.index and m.loc[c, ['fib', 'nas']].notna().all()]; X = X.loc[X.index.intersection(NAMES.index), s]; m = m.loc[s]
    X = X[X.median(axis=1) >= (10 if raw else 1)]; names = NAMES.reindex(X.index)
    if raw:
        X = X.round(); lg = np.log(X.replace(0, np.nan)); sf = np.exp(lg.sub(lg.mean(axis=1), axis=0).median()); L = np.log2(X / sf + 1)
    else:
        L = np.log2(X + 1)
    Z = ((L.T - L.mean(axis=1)) / L.std(axis=1).replace(0, 1)).T
    md = pd.DataFrame({ct: Z[names.str.match(p).values].mean() for ct, p in MARKERS.items()}); md['ieg'] = Z[names.isin(IEG).values].mean()
    md['fib'] = m.fib.values; md['nas'] = m.nas.values; cov = []
    sx = m.sexo.astype(str).str[0].str.upper()
    if set(sx) <= {'F', 'M'} and sx.nunique() == 2: md['sexo'] = sx.values; cov = ['sexo']
    out = {}
    for mod, extra in [('U', []), ('A', list(MARKERS))]:
        terms = cov + extra + ['ieg', 'fib', 'nas']
        if raw:
            dds = DeseqDataSet(counts=X.T.astype(int), metadata=md, design='~ ' + ' + '.join(terms), refit_cooks=False, quiet=True, n_cpus=NCPU); dds.deseq2()
            cols = list(dds.obsm['design_matrix'].columns)
            for term in ['fib', 'nas']:
                v = np.zeros(len(cols)); v[cols.index(term)] = 1
                st = DeseqStats(dds, contrast=v, cooks_filter=False, independent_filter=False, quiet=True, n_cpus=NCPU); st.summary()
                out[f'{mod}_{term}_lfc'] = st.results_df.log2FoldChange; out[f'{mod}_{term}_se'] = st.results_df.lfcSE
        else:
            Dm = pd.get_dummies(md[terms], drop_first=True).astype(float); Dm.insert(0, 'const', 1.0); Dv = Dm.values; Y = L.values.T
            XtXi = np.linalg.pinv(Dv.T @ Dv); B = XtXi @ Dv.T @ Y; Rr = Y - Dv @ B; df = Y.shape[0] - np.linalg.matrix_rank(Dv)
            se = np.sqrt((Rr ** 2).sum(0)[None, :] / df * np.diag(XtXi)[:, None])
            for term in ['fib', 'nas']:
                j = list(Dm.columns).index(term); out[f'{mod}_{term}_lfc'] = pd.Series(B[j], index=L.index); out[f'{mod}_{term}_se'] = pd.Series(se[j], index=L.index)
    T = pd.DataFrame(out)
    print(acc, 'n', len(s), 'genes', len(T), 'pyDESeq2' if raw else 'OLS', '| corr(fib, nas) %.2f' % np.corrcoef(md.fib, md.nas)[0, 1], '| sex' if cov else '', flush=True)
    S = md.copy(); S['cohort'] = acc
    return T, S


ALL, SC = {}, []
for acc in ['GSE130970', 'GSE135251', 'GSE162694', 'GSE174478', 'GSE281797', 'GSE193066', 'GSE192959', 'GSE193080']:
    ALL[acc], s_ = run(acc); SC.append(s_)
pd.concat(SC).round(4).to_csv(f'{OUT}/Table_D0_samples_scores.csv')
pickle.dump(ALL, open(f'{OUT}/two_axes_per_cohort.pkl', 'wb'))
