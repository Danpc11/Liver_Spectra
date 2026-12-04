"""43 — Are there patients shared between cohorts?

A person carries the same germline variants in every sample, so genes whose expression is set by common deletions and strong
cis-eQTLs keep their level between two biopsies of that person whatever the disease state. Procedure:
    (1) Genotype-like genes are learned from two paired trial cohorts (GSE150026, GSE175448): test-retest correlation of the
        within-cohort z above a threshold in both.
    (2) Identity score of two samples: their Pearson correlation across the autosomal genotype-like genes minus the hubness of
        the samples. The threshold sits just below the weakest same-patient pair of the two trial cohorts. The 58 labelled pairs of
        GSE193066 (FFPE), which played no part in the selection, are then scored one by one.
    (3) Every pair of samples that is not a pair by design is scored, between and within cohorts.
Cohorts: the eight discovery cohorts, the three external cohorts (GSE225740, GSE240729, GSE276114) and the three paired cohorts.

Usage: python 43_shared_patients_check.py <repo_root> <geo_dir> <geo_series.pkl> <metadata_dir> <GSE150026_normalizedReadCounts.txt.gz> <outdir> [Table_W6_untreated_pairs_per_patient.csv] [r_min=0.8]
Output: Table_K1 ... Table_K6 (K5: identity of each labelled pair of GSE193066; K6: measurement model of script 34 on the pairs whose identity holds)
"""
import os, sys
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
import pyannotables as pa
from ext_common import COHORTS, NAMES, GEO, REC, sym2id, meta, to_ids, lognorm, size_factor_log, zmat

META, TESA, OUT = sys.argv[4:7]; W6 = sys.argv[7] if len(sys.argv) > 7 else None; RMIN = float(sys.argv[8]) if len(sys.argv) > 8 else 0.8; os.makedirs(OUT, exist_ok=True)

# ---------- expression per cohort (log2, genes as Ensembl ids) ----------
E, PAIRED = {}, {}
for acc in COHORTS: E[acc] = lognorm(acc)[0]
X = pd.read_csv(f'{GEO}/GSE193066_NAFLD.HUn164.gct.gz', sep='\t', skiprows=2); X.index = X.gene_id.str.split(';').str[-1]; X = X.drop(columns=['gene_name', 'gene_id']); X = to_ids(X); X = X.loc[X.index.intersection(NAMES.index)]; X = X[X.median(axis=1) >= 1]
first = {s: (s[:-2] + '_1' if s[:-2] + '_1' in X.columns else s[:-2]) for s in X.columns if s.endswith('_2')}; b = [s for s in first if first[s] in X.columns]; E['GSE193066 (164 biopsies)'] = np.log2(X + 1); PAIRED['GSE193066 (164 biopsies)'] = ([first[s] for s in b], b); del E['GSE193066']
X = pd.read_csv(f'{GEO}/GSE175448_Centaur_rawReadCount.txt.gz', sep='\t', index_col=0).iloc[:, 7:]; ds = pd.read_csv(f'{META}/GSE175448_sample_descriptions.csv', index_col=0); X = X[[c for c in X.columns if c in ds.index]]
ds['pat'] = ds.description.str.split('_').str[0]; ds['t'] = np.where(ds.description.str.contains('Baseline'), 0, 1); pv = ds.reset_index().pivot(index='pat', columns='t', values='title').dropna(); E['GSE175448'] = size_factor_log(X); PAIRED['GSE175448'] = (pv[0].tolist(), pv[1].tolist())
X = pd.read_csv(TESA, sep='\t', index_col=0); X = X[X.median(axis=1) >= 10]; pats = sorted({c.rsplit('_', 1)[0] for c in X.columns}); pp = [p for p in pats if p + '_pre' in X.columns and p + '_post' in X.columns]; E['GSE150026'] = np.log2(X + 1); PAIRED['GSE150026'] = ([p + '_pre' for p in pp], [p + '_post' for p in pp])
T = pa.tables()['homo_sapiens-GRCh38-ensembl100']; T = T[~T.index.duplicated()]; ent = T['Entrez'].dropna(); e2g = pd.Series(ent.index, index=pd.to_numeric(ent, errors='coerce').astype('Int64').astype(str).values); e2g = e2g[~e2g.index.duplicated()]
X = pd.read_csv(f'{GEO}/GSE225740_NAFLD_RNA_counts.csv.gz', index_col=0); X.index = e2g.reindex(X.index.astype(str)).values; X = X[X.index.notna()].groupby(level=0).sum(); X.columns = ['GSE225740_' + str(c) for c in X.columns]; E['GSE225740'] = size_factor_log(X)
X = pd.read_csv(f'{GEO}/GSE240729_merged.counts.67samp.txt.gz', sep='\t', index_col=0); X.index = X.index.str.split('.').str[0]; E['GSE240729'] = size_factor_log(X.groupby(level=0).sum())
X = pd.read_csv(f'{GEO}/GSE276114_raw.count.txt.gz', sep='\t', index_col=0); X = X.groupby(level=0).sum(); X.index = sym2id.reindex(X.index).values; E['GSE276114'] = size_factor_log(X[X.index.notna()].round().groupby(level=0).sum())
Z = {k: zmat(v) for k, v in E.items()}; print({k: v.shape for k, v in E.items()}, flush=True)

# ---------- (1) genotype-like genes ----------
common = set.intersection(*[set(z.index) for z in Z.values()]); common = sorted(common)


def retest(name):
    a, b_ = PAIRED[name]; A, B = Z[name].loc[common, a].values, Z[name].loc[common, b_].values; A = A - A.mean(1, keepdims=True); B = B - B.mean(1, keepdims=True)
    return pd.Series((A * B).sum(1) / np.sqrt((A ** 2).sum(1) * (B ** 2).sum(1)), index=common)


r1, r2 = retest('GSE150026'), retest('GSE175448'); chrom = T['Chromosome'].astype(str); auto = set(chrom.index[~chrom.isin(['X', 'Y', 'MT'])])
sel = [g for g in common if r1[g] >= RMIN and r2[g] >= RMIN and g in auto]      # autosomal only: sex-linked genes would make any two people of the same sex look alike
K4 = pd.DataFrame({'gene_name': NAMES.reindex(sel), 'chromosome': chrom.reindex(sel), 'test-retest GSE150026': r1[sel].round(3), 'test-retest GSE175448': r2[sel].round(3)}); K4.to_csv(f'{OUT}/Table_K4_genotype_like_genes.csv')
print('genes in every cohort', len(common), '| autosomal genotype-like genes', len(sel), flush=True)


# ---------- (2) identity score ----------
# Pearson r of two samples across the genes, minus the larger of the two samples' "hubness" (mean of each sample's ten largest r
# with any other sample, designed partner excluded). Some samples resemble many others (common haplotypes, FFPE noise); r alone
# then gives false matches, the excess over hubness does not.
lab = [(k, c) for k in Z for c in Z[k].columns]; ix = {l: i for i, l in enumerate(lab)}; A = np.hstack([Z[k].loc[sel].values for k in Z]); A = (A - A.mean(0)) / A.std(0); C = A.T @ A / len(sel); np.fill_diagonal(C, -9); n = len(lab)
partner = {}
for k, (a, b_) in PAIRED.items():
    for x, y in zip(a, b_): partner[ix[(k, x)]] = ix[(k, y)]; partner[ix[(k, y)]] = ix[(k, x)]
Cx = C.copy()
for i, j in partner.items(): Cx[i, j] = -9
hub = np.sort(Cx, axis=1)[:, ::-1][:, :10].mean(1); S = C - np.maximum(hub[:, None], hub[None, :]); best = Cx.argmax(1)
rows = []
for k, (a, b_) in PAIRED.items():
    sc = np.array([S[ix[(k, x)], ix[(k, y)]] for x, y in zip(a, b_)]); r_ = np.array([C[ix[(k, x)], ix[(k, y)]] for x, y in zip(a, b_)])
    rows.append({'cohort': k, 'role': 'not used to select the genes (FFPE)' if k.startswith('GSE193066') else 'used to select the genes', 'labelled same-patient pairs': len(sc), 'r: median (min)': '%.2f (%.2f)' % (np.median(r_), r_.min()), 'identity score: median (min)': '%.2f (%.2f)' % (np.median(sc), sc.min()), '_min': sc.min()})
K1 = pd.DataFrame(rows); THR = round(float(K1.loc[~K1.cohort.str.startswith('GSE193066'), '_min'].min()) - 0.04, 2)       # just below the weakest same-patient pair of the two trial cohorts
K1['pairs with identity score above the threshold'] = [('%d/%d' % (sum(S[ix[(k, x)], ix[(k, y)]] > THR for x, y in zip(*PAIRED[k])), len(PAIRED[k][0]))) for k in K1.cohort]
K1.drop(columns='_min').to_csv(f'{OUT}/Table_K1_detector_validation.csv', index=False); pd.set_option('display.width', 250, 'display.max_colwidth', 60); print(K1.drop(columns='_min').T.to_string()); print('threshold on the identity score: %.2f' % THR, flush=True)

# ---------- (3) every pair of samples that is not a pair by design ----------
Sx = S.copy()
for i, j in partner.items(): Sx[i, j] = -9
coh = np.array([l[0] for l in lab]); names = list(Z); rows = []
for i, a in enumerate(names):
    for b_ in names[i:]:
        sub = Sx[np.ix_(coh == a, coh == b_)]; v = sub[np.triu_indices(len(sub), 1)] if a == b_ else sub.ravel()
        rows.append({'cohort A': a, 'cohort B': b_ if a != b_ else '(within cohort, pairs by design excluded)', 'sample pairs': len(v), 'largest identity score': round(float(v.max()), 3), 'pairs above the threshold': int((v > THR).sum())})
K2 = pd.DataFrame(rows); K2.to_csv(f'{OUT}/Table_K2_cohort_pairs_summary.csv', index=False)
iu = np.triu_indices(n, 1); sv = Sx[iu]; o = np.argsort(-sv)[:60]
K3 = pd.DataFrame([{'cohort A': lab[iu[0][q]][0], 'sample A': lab[iu[0][q]][1], 'cohort B': lab[iu[1][q]][0], 'sample B': lab[iu[1][q]][1], 'r': round(C[iu[0][q], iu[1][q]], 3), 'identity score': round(sv[q], 3),
                    'each is the other\'s best match': bool(best[iu[0][q]] == iu[1][q] and best[iu[1][q]] == iu[0][q]), 'above the threshold': bool(sv[q] > THR)} for q in o]); K3.to_csv(f'{OUT}/Table_K3_candidate_shared_samples.csv', index=False)
btw = K2[~K2['cohort B'].str.startswith('(')]; print('between cohorts: pairs above the threshold %d; largest identity score %.3f' % (btw['pairs above the threshold'].sum(), btw['largest identity score'].max()))
print(btw.sort_values('largest identity score', ascending=False).head(6).to_string(index=False)); print(K2[K2['cohort B'].str.startswith('(')].drop(columns='cohort B').to_string(index=False)); print(K3[K3['above the threshold']].to_string(index=False), flush=True)

# ---------- labelled pairs of GSE193066, one by one ----------
k = 'GSE193066 (164 biopsies)'; a, b_ = PAIRED[k]; rows = []
for x, y in zip(a, b_):
    i, j = ix[(k, x)], ix[(k, y)]; bi, bj = lab[Cx[i].argmax()], lab[Cx[j].argmax()]
    rows.append({'patient': y[:-2], 'r between the two labelled biopsies': round(C[i, j], 3), 'identity score': round(S[i, j], 3), 'identity supported': bool(S[i, j] > THR), 'best other match of the first biopsy': f'{bi[1]} ({Sx[i].max():.2f})', 'best other match of the second biopsy': f'{bj[1]} ({Sx[j].max():.2f})',
                 'another sample matches above the threshold': bool(max(Sx[i].max(), Sx[j].max()) > THR)})
K5 = pd.DataFrame(rows).sort_values('identity score'); K5.to_csv(f'{OUT}/Table_K5_GSE193066_pairs_identity.csv', index=False)
print('GSE193066 labelled pairs: identity supported %d/%d; another sample matches one of the two biopsies above the threshold in %d' % (K5['identity supported'].sum(), len(K5), K5['another sample matches above the threshold'].sum())); print(K5.head(12).to_string(index=False))

# ---------- sensitivity of the measurement model to the identity of the pairs (needs Table_W6 of script 34) ----------
if W6:
    from scipy import stats as st_
    w = pd.read_csv(W6, index_col=0); K5i = K5.set_index('patient'); zero = K5i.index[K5i['r between the two labelled biopsies'] < 0.1]; rows = []
    for nm, ii in [('all labelled pairs', w.index), ('without the pairs with r < 0.1 (%s)' % ', '.join(zero), w.index.difference(zero)), ('identity supported', K5i.index[K5i['identity supported']])]:
        d = w.loc[w.index.intersection(ii)]; sp = lambda a, b: '%.2f (P %.2g)' % st_.spearmanr(d[a], d[b]); pr = lambda a, b: st_.pearsonr(d[a], d[b])[0]; s2 = pr('C0', 'S1') * pr('S0', 'C1') / (pr('C0', 'S0') * pr('C1', 'S1')); s_ = np.sqrt(s2) if s2 > 0 else np.nan
        rows.append({'pairs': nm, 'n': len(d), 'composition score, first vs second biopsy': sp('C0', 'C1'), 'hepatocyte contrast H': sp('H0', 'H1'), 'inflammatory-matrix I': sp('I0', 'I1'), 'fibrosis stage': sp('S0', 'S1'), 'NAS': sp('N0', 'N1'),
                     'composition at first biopsy vs stage at second': sp('C0', 'S1'), 'stability (composition, stage)': round(s_, 2), 'reliability of the composition score': round(pr('C0', 'C1') / s_, 2), 'reliability of stage': round(pr('S0', 'S1') / s_, 2)})
    K6 = pd.DataFrame(rows); K6.to_csv(f'{OUT}/Table_K6_measurement_model_sensitivity_to_pair_identity.csv', index=False); print(K6.T.to_string())
print('DONE')
