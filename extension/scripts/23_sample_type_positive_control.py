"""23 — Positive control for the sample-type artefact.

Two independent paired human liver datasets in which only the sampling condition changes within a patient:
    GSE151648  needle biopsies before and after reperfusion of a liver graft (40 patients)             -> reperfusion signature
    GSE320593  paired non-surgical and surgical liver biopsies, with or without perioperative dexamethasone -> surgery signature
Paired pyDESeq2 (design ~ patient + condition). The signatures are then compared with
    (a) the per-cohort F4 step and ordinal trend of the staged cohorts (step 19/20),
    (b) the two disease axes (step 21),
and used to score every sample of the staged cohorts (F4 against F0-F3).

Usage: python 23_sample_type_positive_control.py <repo_root> <geo_dir> <geo_series.pkl> <ctrl_dir> <Table_R8.csv> <Table_D1.csv> <outdir>
"""
import os, sys, pickle, warnings, numpy as np, pandas as pd
from scipy import stats
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
warnings.filterwarnings('ignore')

ROOT, GEO, SERIES, CTRL, R8F, D1F, OUT = sys.argv[1:8]
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
from common import inter  # noqa: E402

os.makedirs(OUT, exist_ok=True)
NCPU = min(16, os.cpu_count() or 1)
IEG = ['FOS', 'FOSB', 'JUN', 'JUNB', 'EGR1', 'EGR2', 'ATF3', 'NR4A1', 'IER2', 'ZFP36', 'DUSP1', 'KLF2', 'KLF6', 'BTG2', 'SOCS3', 'PPP1R15A']
Xd, keep = pd.read_pickle(inter('expr.pkl')); M = pd.read_pickle(inter('meta.pkl')); counts = pd.read_pickle(inter('counts.pkl'))
NAMES = keep.drop_duplicates('gene_id').set_index('gene_id').gene_name.astype(str)
sym2id = pd.Series(NAMES.index, index=NAMES.values); sym2id = sym2id[~sym2id.index.duplicated()]
REC = {r['accession']: r for r in pickle.load(open(SERIES, 'rb'))}
B7 = pickle.load(open(os.path.join(CTRL, '..', 'geo_b7.pkl'), 'rb'))


def to_ids(X):
    idx = pd.Index(X.index.astype(str))
    if idx.str.startswith('ENSG').mean() > 0.5: X.index = idx.str.split('.').str[0]
    else: X.index = sym2id.reindex(idx).values; X = X[X.index.notna()]
    return X.groupby(level=0).sum()


def lognorm(X):
    lg = np.log(X.replace(0, np.nan)); sf = np.exp(lg.sub(lg.mean(axis=1), axis=0).median()); return np.log2(X / sf + 1)


def paired(X, md, label):
    """md: index = samples, columns patient, cond (0/1). Returns per-gene table."""
    keep_p = md.groupby('patient').cond.nunique(); md = md[md.patient.isin(keep_p.index[keep_p == 2])]; md = md[md.groupby('patient').cond.transform('size') == 2]
    X = X[md.index]; X = X[X.median(axis=1) >= 10].round().astype(int); md = md.copy(); md['patient'] = 'p' + md.patient.astype(str); md['cond'] = md.cond.astype(float)
    dds = DeseqDataSet(counts=X.T, metadata=md[['patient', 'cond']], design='~ patient + cond', refit_cooks=False, quiet=True, n_cpus=NCPU); dds.deseq2()
    cols = list(dds.obsm['design_matrix'].columns); v = np.zeros(len(cols)); v[cols.index('cond')] = 1
    st = DeseqStats(dds, contrast=v, cooks_filter=False, independent_filter=False, quiet=True, n_cpus=NCPU); st.summary(); r = st.results_df
    L = lognorm(X.astype(float)); Z = ((L.T - L.mean(axis=1)) / L.std(axis=1).replace(0, 1)).T; ieg = Z[NAMES.reindex(Z.index).isin(IEG).values].mean()
    S = md.assign(ieg=ieg.values, dataset=label)
    print(label, '| pairs', md.patient.nunique(), '| genes', len(r), '| FDR<0.05 up', int(((r.padj < 0.05) & (r.log2FoldChange > 0)).sum()), 'down', int(((r.padj < 0.05) & (r.log2FoldChange < 0)).sum()), flush=True)
    return pd.DataFrame({f'{label}_lfc': r.log2FoldChange, f'{label}_stat': r.stat, f'{label}_padj': r.padj}), S


# ---------- control datasets ----------
X1 = to_ids(pd.read_csv(f'{CTRL}/GSE151648_liver-iri-counts.txt.gz', sep='\t', index_col=0)); X1 = X1.loc[X1.index.intersection(NAMES.index)]
m1 = pd.DataFrame({s['title']: {c['tag']: c['value'] for c in s['characteristics']} for s in B7['GSE151648']['samples']}).T
m1['patient'] = m1.index.str.split('-').str[0]; m1['cond'] = (m1.timepoint == 'Post-transplant').astype(int); m1 = m1.loc[[c for c in X1.columns if c in m1.index]]
X2 = to_ids(pd.read_csv(f'{CTRL}/GSE320593_liver.counts.csv.gz', index_col=0)); X2 = X2.loc[X2.index.intersection(NAMES.index)]
sm = pd.read_pickle(f'{CTRL}/GSE320593_liver_samples.pkl'); sm['lib'] = sm['!Sample_description'].str[0].str.replace('Library name: ', '').str.strip(); sm = sm.set_index('lib')
m2 = pd.DataFrame({'patient': sm.title.str.split('_').str[0], 'cond': (~sm.title.str.contains('non-surgical')).astype(int), 'dex': np.where(sm.title.str.endswith('NO_DEX'), 'NO_DEX', 'DEX')}); m2 = m2.loc[[c for c in X2.columns if c in m2.index]]
print('GSE151648 samples', len(m1), m1.cond.value_counts().to_dict(), '| GSE320593 liver samples', len(m2), m2.groupby(['dex', 'cond']).size().to_dict(), flush=True)

SIG, SS = [], []
for lab, X, md in [('reperfusion', X1, m1), ('surgery_noDEX', X2, m2[m2.dex == 'NO_DEX']), ('surgery_DEX', X2, m2[m2.dex == 'DEX'])]:
    t, s = paired(X, md[['patient', 'cond']], lab); SIG.append(t); SS.append(s)
SIG = pd.concat(SIG, axis=1); SIG.insert(0, 'gene_name', NAMES.reindex(SIG.index)); SIG['IEG_set'] = SIG.gene_name.isin(IEG)
SS = pd.concat(SS); SS.index.name = 'sample'; SS.round(4).to_csv(f'{OUT}/Table_H2_IEG_score_per_sample_controls.csv')
LABS = ['reperfusion', 'surgery_noDEX', 'surgery_DEX']
rows = []
for lab in LABS:
    d = SS[SS.dataset == lab].reset_index().pivot(index='patient', columns='cond', values='ieg').dropna(); w = stats.wilcoxon(d[1.0], d[0.0]); g = SIG[SIG.IEG_set]
    rows.append({'control': lab, 'pairs': len(d), 'patients with higher IEG score in exposed sample': int((d[1.0] > d[0.0]).sum()), 'median paired difference (z)': round(float((d[1.0] - d[0.0]).median()), 3), 'Wilcoxon P': w.pvalue,
                 'IEG genes up at FDR<0.05': f"{int(((g[lab + '_padj'] < 0.05) & (g[lab + '_lfc'] > 0)).sum())}/{int(g[lab + '_lfc'].notna().sum())}",
                 'genes up FDR<0.05': int(((SIG[lab + '_padj'] < 0.05) & (SIG[lab + '_lfc'] > 0)).sum()), 'genes down FDR<0.05': int(((SIG[lab + '_padj'] < 0.05) & (SIG[lab + '_lfc'] < 0)).sum())})
H2 = pd.DataFrame(rows); pd.set_option('display.width', 260, 'display.max_columns', 30); print(H2.to_string(index=False), flush=True)
a, b = SIG.reperfusion_stat, SIG.surgery_noDEX_stat; ok = a.notna() & b.notna(); print('reperfusion vs surgery_noDEX signature: rho %.3f P %.2g n %d' % (*stats.spearmanr(a[ok], b[ok]), ok.sum()))
a, b = SIG.surgery_DEX_stat, SIG.surgery_noDEX_stat; ok = a.notna() & b.notna(); print('surgery_DEX vs surgery_noDEX signature: rho %.3f P %.2g n %d' % (*stats.spearmanr(a[ok], b[ok]), ok.sum()))

# ---------- (a) against per-cohort F4 step / trend, (b) against the two axes ----------
R8 = pd.read_csv(R8F, index_col=0); D1 = pd.read_csv(D1F, index_col=0)
COH = ['GSE162694', 'GSE276114', 'GSE193080', 'GSE192959', 'GSE135251', 'GSE130970', 'GSE174478', 'GSE240729']
TYPE = {'GSE162694': 'F4 from explants/surgery', 'GSE276114': 'F4 from explants/surgery', 'GSE193080': 'surgical, tumour-adjacent', 'GSE192959': 'biopsy at HCC ablation',
        'GSE135251': 'needle biopsy', 'GSE130970': 'needle biopsy', 'GSE174478': 'needle biopsy', 'GSE240729': 'needle biopsy (FFPE)'}
rows = []
for lab in LABS:
    sg = SIG[lab + '_stat'].dropna(); top = SIG[(SIG[lab + '_padj'] < 0.05) & (SIG[lab + '_lfc'] > 0)].sort_values(lab + '_stat', ascending=False).head(200).index
    for c in COH:
        for eff in ['step', 'orden']:
            z = R8[f'M1_{eff}_z_{c}']; ok = sg.index.intersection(z.dropna().index); r = stats.spearmanr(sg[ok], z[ok]); zt = z.reindex(top).dropna()
            rows.append({'control signature': lab, 'cohort': c, 'F4 sample type': TYPE[c], 'effect': 'F4 step' if eff == 'step' else 'ordinal trend', 'genes': len(ok), 'Spearman rho': round(r[0], 3), 'P': r[1],
                         'top-200 up genes: median z': round(float(zt.median()), 2), 'top-200: share z>0': round(float((zt > 0).mean()), 3), 'top-200: sign test P': stats.binomtest(int((zt > 0).sum()), len(zt)).pvalue})
    for ax in ['U_fib_z', 'U_nas_z', 'A_fib_z', 'A_nas_z']:
        z = D1[ax]; ok = sg.index.intersection(z.dropna().index); r = stats.spearmanr(sg[ok], z[ok]); zt = z.reindex(top).dropna()
        rows.append({'control signature': lab, 'cohort': '8-cohort meta', 'F4 sample type': '', 'effect': ax, 'genes': len(ok), 'Spearman rho': round(r[0], 3), 'P': r[1],
                     'top-200 up genes: median z': round(float(zt.median()), 2), 'top-200: share z>0': round(float((zt > 0).mean()), 3), 'top-200: sign test P': stats.binomtest(int((zt > 0).sum()), len(zt)).pvalue})
H3 = pd.DataFrame(rows); H3.to_csv(f'{OUT}/Table_H3_control_signature_vs_F4_step_and_axes.csv', index=False)
print(H3[H3.effect.isin(['F4 step'])].drop(columns=['genes']).to_string(index=False)); print(H3[~H3.effect.isin(['F4 step'])].drop(columns=['genes', 'F4 sample type']).to_string(index=False), flush=True)

# overlap of robust activity / fibrosis genes with the control signatures
rows = []
for lab in LABS:
    sigup = set(SIG.index[(SIG[lab + '_padj'] < 0.05) & (SIG[lab + '_lfc'] > 0)]); sigdn = set(SIG.index[(SIG[lab + '_padj'] < 0.05) & (SIG[lab + '_lfc'] < 0)]); uni = set(SIG.index[SIG[lab + '_lfc'].notna()]) & set(D1.index)
    for ax in ['U_fib', 'A_fib', 'U_nas', 'A_nas']:
        for dr, sgn in [('up', 1), ('down', -1)]:
            rob = set(D1.index[D1[ax + '_robust'].astype(bool) & (np.sign(D1[ax + '_z']) == sgn)]) & uni; same = sigup if sgn > 0 else sigdn; k = len(rob & same); n = len(same & uni)
            p = stats.hypergeom.sf(k - 1, len(uni), n, len(rob)) if len(rob) else np.nan
            rows.append({'control signature': lab, 'axis set': f'{ax} robust {dr}', 'genes in set': len(rob), 'also changed same direction in control': k, 'share': round(k / max(len(rob), 1), 3), 'expected share': round(n / len(uni), 3), 'hypergeometric P': p})
H5 = pd.DataFrame(rows); H5.to_csv(f'{OUT}/Table_H5_axis_genes_in_control_signatures.csv', index=False); print(H5.to_string(index=False), flush=True)
SIG.round(5).to_csv(f'{OUT}/Table_H1_control_signatures_per_gene.csv')


# ---------- sample-level score in the staged cohorts ----------
def meta(acc, key=lambda t: t):
    return pd.DataFrame({key(s['title']): {c['tag'].strip().lower(): c['value'] for c in s['characteristics']} for s in REC[acc]['samples']}).T


def load(acc):
    if acc in ('GSE130970', 'GSE135251', 'GSE162694'):
        s = M.index[M.cohorte == acc]; return counts[acc].loc[:, s], M.loc[s, 'orden'].astype(float), True
    if acc == 'GSE276114':
        X = pd.read_csv(f'{GEO}/GSE276114_raw.count.txt.gz', sep='\t', index_col=0); m = meta(acc); return X, m['disease group'].map({'F0-2': 2.0, 'F3': 4.0, 'F4': 5.0}), True
    if acc == 'GSE174478':
        X = pd.read_csv(f'{GEO}/GSE174478_raw_gene_counts_matrix.txt.gz', sep='\t', index_col=0); m = meta(acc, lambda t: t.split()[-1]); return X, m['fibrosis stage'].astype(float) + 1, True
    if acc == 'GSE240729':
        X = pd.read_csv(f'{GEO}/GSE240729_merged.counts.67samp.txt.gz', sep='\t', index_col=0); m = meta(acc, lambda t: 's' + t); return X, m['fibrosisscore'].str[1:].astype(float) + 1, True
    fn = {'GSE192959': 'GSE192959_NAFLD.TUn48.gct.gz', 'GSE193080': 'GSE193080_NAFLD.KUTHn59.gct.gz'}[acc]
    X = pd.read_csv(f'{GEO}/{fn}', sep='\t', skiprows=2); X.index = X.gene_id.str.split(';').str[-1]; X = X.drop(columns=['gene_name', 'gene_id']); m = meta(acc); return X, m['fibrosis stage'].astype(float) + 1, False


SETS = {}
for lab in LABS:
    up = SIG[(SIG[lab + '_padj'] < 0.05) & (SIG[lab + '_lfc'] > 0)].sort_values(lab + '_stat', ascending=False)
    SETS[lab] = up.head(100).index.tolist(); SETS[lab + '_noIEG'] = up[~up.IEG_set].head(100).index.tolist()
rows, per = [], []
for c in COH:
    X, o, raw = load(c); X = to_ids(X); X = X.loc[:, ~X.columns.duplicated()]; o = o[~o.index.duplicated()]; s = [x for x in X.columns if x in o.index and pd.notna(o[x])]; X = X.loc[X.index.intersection(NAMES.index), s]; o = o[s]
    X = X[X.median(axis=1) >= (10 if raw else 1)]; L = lognorm(X.round()) if raw else np.log2(X + 1); Z = ((L.T - L.mean(axis=1)) / L.std(axis=1).replace(0, 1)).T
    sc = pd.DataFrame({k: Z.reindex(v).dropna().mean() for k, v in SETS.items()}); sc['stage_order'] = o.values; sc['F4'] = (o.values == 5).astype(int); sc['cohort'] = c; per.append(sc)
    for k in SETS:
        a_, b_ = sc.loc[sc.F4 == 1, k], sc.loc[sc.F4 == 0, k]
        if len(a_) < 2: continue
        u = stats.mannwhitneyu(a_, b_, alternative='two-sided')
        rows.append({'cohort': c, 'F4 sample type': TYPE[c], 'score': k, 'n F4': len(a_), 'n F0-F3': len(b_), 'AUC F4 vs F0-F3': round(u.statistic / (len(a_) * len(b_)), 3), 'Mann-Whitney P': u.pvalue,
                     'median F4': round(float(a_.median()), 3), 'median F0-F3': round(float(b_.median()), 3)})
PERS = pd.concat(per); PERS.index.name = 'sample'; PERS.round(4).to_csv(f'{OUT}/Table_H6_control_scores_per_sample_staged_cohorts.csv')
H4 = pd.DataFrame(rows); H4.to_csv(f'{OUT}/Table_H4_control_score_F4_vs_rest.csv', index=False); H2.to_csv(f'{OUT}/Table_H2b_control_validation_summary.csv', index=False)
print(H4[H4.score.isin(['reperfusion', 'surgery_noDEX', 'reperfusion_noIEG'])].sort_values(['score', 'cohort']).to_string(index=False), flush=True)
