"""20 — Replication of the robust per-gene effects (step 19) in independent staged liver cohorts from GEO.

Cohorts (files downloaded from GEO supplementary files into <geo_dir>; sample metadata from the GEO series records):
    GSE276114  177 livers, F0-2 / F3 / F4, MASLD + viral + alcohol (expected counts, rounded)      pyDESeq2
    GSE174478   94 biopsies, NAFLD, F0-F4 (raw counts)                                             pyDESeq2
    GSE240729   67 FFPE biopsies, MASLD, F0-F4 (raw counts)                                        pyDESeq2
    GSE192959   48 biopsies at HCC ablation, NAFLD, mostly F3-F4 (normalised values, no raw counts) OLS on log2(x+1)
    GSE193080   59 FFPE tumour-adjacent livers, NAFLD, F0-F4 (normalised values)                    OLS on log2(x+1)
Same models as step 19: M1 = composition + ordinal stage + step(F4); M2 = M1 + IEG score.

Usage: python 20_replication_cohorts.py <repo_root> <geo_dir> <geo_series.pkl> <Table_R1_meta_per_gene.csv> <outdir>
"""
import os, sys, pickle, numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

ROOT, GEO, SERIES, R1, OUT = sys.argv[1:6]
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
from common import MARKERS  # noqa: E402

os.makedirs(OUT, exist_ok=True)
NCPU = min(16, os.cpu_count() or 1)
IEG = ['FOS', 'FOSB', 'JUN', 'JUNB', 'EGR1', 'EGR2', 'ATF3', 'NR4A1', 'IER2', 'ZFP36', 'DUSP1', 'KLF2', 'KLF6', 'BTG2', 'SOCS3', 'PPP1R15A']
D = pd.read_csv(R1, index_col=0)                      # discovery (step 19)
sym2id = D.reset_index().drop_duplicates('gene_name').set_index('gene_name').gene_id
REC = {r['accession']: r for r in pickle.load(open(SERIES, 'rb'))}


def meta(acc, key=lambda t: t):
    rows = {}
    for s in REC[acc]['samples']:
        d = {c['tag'].strip().lower(): c['value'] for c in s['characteristics']}; rows[key(s['title'])] = d
    return pd.DataFrame(rows).T


def load(acc):
    """Return counts (genes x samples, index = discovery gene_id), metadata with `orden`, optional covariates, raw flag."""
    if acc == 'GSE276114':
        X = pd.read_csv(f'{GEO}/GSE276114_raw.count.txt.gz', sep='\t', index_col=0); X = X.groupby(level=0).sum()
        X.index = sym2id.reindex(X.index).values; X = X[X.index.notna()].round()
        m = meta(acc); m['orden'] = m['disease group'].map({'F0-2': 2.0, 'F3': 4.0, 'F4': 5.0}); m['etiol'] = m['disease']; return X, m, ['etiol'], True
    if acc == 'GSE174478':
        X = pd.read_csv(f'{GEO}/GSE174478_raw_gene_counts_matrix.txt.gz', sep='\t', index_col=0)
        m = meta(acc, lambda t: t.split()[-1]); m['orden'] = m['fibrosis stage'].astype(float) + 1; m['sexo'] = m['sex']; return X, m, ['sexo'], True
    if acc == 'GSE240729':
        X = pd.read_csv(f'{GEO}/GSE240729_merged.counts.67samp.txt.gz', sep='\t', index_col=0); X.index = X.index.str.split('.').str[0]; X = X.groupby(level=0).sum()
        m = meta(acc, lambda t: 's' + t); m['orden'] = m['fibrosisscore'].str[1:].astype(float) + 1; return X, m, [], True
    fn = {'GSE192959': 'GSE192959_NAFLD.TUn48.gct.gz', 'GSE193080': 'GSE193080_NAFLD.KUTHn59.gct.gz'}[acc]
    X = pd.read_csv(f'{GEO}/{fn}', sep='\t', skiprows=2); X.index = X.gene_id.str.split(';').str[-1]; X = X.drop(columns=['gene_name', 'gene_id']); X = X.groupby(level=0).sum()
    m = meta(acc); m['orden'] = m['fibrosis stage'].astype(float) + 1; m['sexo'] = m['sex']; return X, m, ['sexo'], False


def run(acc):
    X, m, cov, raw = load(acc)
    X = X.groupby(level=0).sum(); X = X.loc[:, ~X.columns.duplicated()]; m = m[~m.index.duplicated()]
    s = [c for c in X.columns if c in m.index and pd.notna(m.loc[c, 'orden'])]; X = X.loc[X.index.intersection(D.index), s]; m = m.loc[s]
    X = X[X.median(axis=1) >= (10 if raw else 1)]
    names = D.gene_name.reindex(X.index).astype(str)
    if raw:
        lg = np.log(X.replace(0, np.nan)); sf = np.exp(lg.sub(lg.mean(axis=1), axis=0).median()); L = np.log2(X / sf + 1)
    else:
        L = np.log2(X + 1)
    Z = ((L.T - L.mean(axis=1)) / L.std(axis=1).replace(0, 1)).T
    md = pd.DataFrame({ct: Z[names.str.match(p).values].mean() for ct, p in MARKERS.items()}); md['ieg'] = Z[names.isin(IEG).values].mean()
    md['orden'] = m.orden.astype(float).values; md['step'] = (md.orden >= 5).astype(float)
    cov = [c for c in cov if m[c].nunique() > 1]
    for c in cov: md[c] = m[c].astype(str).str.replace(r'\W', '', regex=True).values
    out = {}
    for mod, extra in [('M1', []), ('M2', ['ieg'])]:
        terms = cov + list(MARKERS) + extra + ['orden', 'step']
        if raw:
            dds = DeseqDataSet(counts=X.T.astype(int), metadata=md, design='~ ' + ' + '.join(terms), refit_cooks=False, quiet=True, n_cpus=NCPU); dds.deseq2()
            cols = list(dds.obsm['design_matrix'].columns)
            for term in ['orden', 'step']:
                v = np.zeros(len(cols)); v[cols.index(term)] = 1
                st = DeseqStats(dds, contrast=v, cooks_filter=False, independent_filter=False, quiet=True, n_cpus=NCPU); st.summary()
                out[f'{mod}_{term}_lfc'] = st.results_df.log2FoldChange; out[f'{mod}_{term}_se'] = st.results_df.lfcSE
        else:
            Dm = pd.get_dummies(md[terms], drop_first=True).astype(float); Dm.insert(0, 'const', 1.0); Dv = Dm.values; Y = L.values.T
            XtXi = np.linalg.pinv(Dv.T @ Dv); B = XtXi @ Dv.T @ Y; Rr = Y - Dv @ B; df = Y.shape[0] - np.linalg.matrix_rank(Dv)
            se = np.sqrt((Rr ** 2).sum(0)[None, :] / df * np.diag(XtXi)[:, None])
            for term in ['orden', 'step']:
                j = list(Dm.columns).index(term); out[f'{mod}_{term}_lfc'] = pd.Series(B[j], index=L.index); out[f'{mod}_{term}_se'] = pd.Series(se[j], index=L.index)
    T = pd.DataFrame(out); T.insert(0, 'gene_name', names)
    T.round(5).to_csv(f'{OUT}/Table_R5_{acc}_per_gene.csv')
    S = md[['ieg', 'orden']].copy(); S['cohort'] = acc; S['sample'] = S.index
    print(acc, 'n', len(s), 'genes', len(T), 'F4', int(md.step.sum()), 'method', 'pyDESeq2' if raw else 'OLS', flush=True)
    return T, S


ALL, SC = {}, []
for acc in ['GSE276114', 'GSE174478', 'GSE240729', 'GSE192959', 'GSE193080']:
    ALL[acc], s_ = run(acc); SC.append(s_)
pd.concat(SC).round(4).to_csv(f'{OUT}/Table_R6_IEG_score_per_sample_replication.csv', index=False)
pickle.dump(ALL, open(f'{OUT}/replication_per_cohort.pkl', 'wb'))
