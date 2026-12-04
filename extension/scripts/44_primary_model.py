"""44 — Primary model: two axes with the long-gene index as covariate and without marker genes among the tested genes.

Per cohort:  expression ~ [sex] + IEG score + long-gene index + fibrosis stage + NAS                           (U)
             expression ~ [sex] + six composition scores + IEG score + long-gene index + fibrosis stage + NAS  (A)
pyDESeq2 on raw counts (GSE130970, GSE135251, GSE162694, GSE174478, GSE281797); linear model with limma-style moderated
variance on log2 values for the cohorts deposited only as normalised values (GSE193066 first biopsies, GSE192959, GSE193080).
Differences from step 21:
    (1) the long-gene index (mean z of the top length decile minus the bottom decile, standardised) is a covariate in both models;
    (2) the genes that define the composition and IEG scores are fitted (they are needed for dispersion estimates) but are not
        tested: they are removed before the meta-analysis and its FDR;
    (3) the three cohorts without counts use moderated standard errors.
The output has the same keys as two_axes_per_cohort.pkl of step 21 (U_fib, U_nas, A_fib, A_nas with _lfc and _se), so steps 21b
and 31 to 43 run on it unchanged. One file per cohort is written as soon as it finishes; finished cohorts are not run again.

Usage: python 44_primary_model.py <repo_root> <geo_dir> <geo_series.pkl> <outdir> [n_cpus]
Output: primary_per_cohort.pkl, per_cohort/<GSE>.pkl, Table_PM0_sample_covariates.csv, Table_PM1_meta_per_gene.csv.gz, Table_PM2_counts.csv
"""
import os, sys, pickle
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats, special
import pyannotables as pa
from ext_common import COHORTS, NAMES, MARKERS, IEG, load, to_ids, zmat, dl_meta

OUT = sys.argv[4]; NCPU = int(sys.argv[5]) if len(sys.argv) > 5 else min(16, os.cpu_count() or 1); os.makedirs(f'{OUT}/per_cohort', exist_ok=True)
T = pa.tables()['homo_sapiens-GRCh38-ensembl100']; T = T[~T.index.duplicated()]; GLEN = (T['End'] - T['Start']).astype(float)
names_all = NAMES.astype(str); NOT_TESTED = set(names_all.index[np.any([names_all.str.match(p).values for p in MARKERS.values()], axis=0) | names_all.isin(IEG).values])


def trigamma_inv(x):
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = special.polygamma(1, y); d = tri * (1 - tri / x) / special.polygamma(2, y); y = y + d
        if abs(d / y) < 1e-8: break
    return y


def moderated_fit(L, Dm, want):
    Dv = Dm.values.astype(float); Y = L.values.T; XtXi = np.linalg.pinv(Dv.T @ Dv); B = XtXi @ Dv.T @ Y; df = Y.shape[0] - np.linalg.matrix_rank(Dv); s2 = ((Y - Dv @ B) ** 2).sum(0) / df
    e = np.log(s2) - special.digamma(df / 2) + np.log(df / 2); em = e.mean(); ev = ((e - em) ** 2).sum() / (len(e) - 1) - special.polygamma(1, df / 2)
    if ev > 0: d0 = 2 * trigamma_inv(ev); s02 = np.exp(em + special.digamma(d0 / 2) - np.log(d0 / 2)); sp = (d0 * s02 + df * s2) / (d0 + df)
    else: sp = np.full_like(s2, np.exp(em))
    return {t: (pd.Series(B[list(Dm.columns).index(t)], index=L.index), pd.Series(np.sqrt(sp * XtXi[list(Dm.columns).index(t), list(Dm.columns).index(t)]), index=L.index)) for t in want}


def run(acc):
    X, m, raw = load(acc); X = to_ids(X); X = X.loc[:, ~X.columns.duplicated()]; m = m[~m.index.duplicated()]
    s = [c for c in X.columns if c in m.index and m.loc[c, ['fib', 'nas']].notna().all()]; X = X.loc[X.index.intersection(NAMES.index), s]; m = m.loc[s]; X = X[X.median(axis=1) >= (10 if raw else 1)]; names = NAMES.reindex(X.index).astype(str)
    if raw:
        X = X.round(); lg = np.log(X.replace(0, np.nan)); sf = np.exp(lg.sub(lg.mean(axis=1), axis=0).median()); L = np.log2(X / sf + 1)
    else:
        L = np.log2(X + 1)
    Z = zmat(L); md = pd.DataFrame({ct: Z[names.str.match(p).values].mean() for ct, p in MARKERS.items()}); md['ieg'] = Z[names.isin(IEG).values].mean()
    g = GLEN.reindex(Z.index).dropna(); g = g[~g.index.isin(NOT_TESTED)]; lgi = Z.loc[g.index[g >= g.quantile(.9)]].mean() - Z.loc[g.index[g <= g.quantile(.1)]].mean(); md['lgi'] = (lgi - lgi.mean()) / lgi.std()
    md['fib'] = m.fib.values; md['nas'] = m.nas.values; cov = []; sx = m.sexo.astype(str).str[0].str.upper()
    if set(sx) <= {'F', 'M'} and sx.nunique() == 2: md['sexo'] = sx.values; cov = ['sexo']
    out = {}
    for mod, extra in [('U', []), ('A', list(MARKERS))]:
        terms = cov + extra + ['ieg', 'lgi', 'fib', 'nas']
        if raw:
            from pydeseq2.dds import DeseqDataSet
            from pydeseq2.ds import DeseqStats
            dds = DeseqDataSet(counts=X.T.astype(int), metadata=md, design='~ ' + ' + '.join(terms), refit_cooks=False, quiet=True, n_cpus=NCPU); dds.deseq2(); cols = list(dds.obsm['design_matrix'].columns)
            for term in ['fib', 'nas']:
                v = np.zeros(len(cols)); v[cols.index(term)] = 1; st = DeseqStats(dds, contrast=v, cooks_filter=False, independent_filter=False, quiet=True, n_cpus=NCPU); st.summary()
                out[f'{mod}_{term}_lfc'] = st.results_df.log2FoldChange; out[f'{mod}_{term}_se'] = st.results_df.lfcSE
        else:
            Dm = pd.get_dummies(md[terms], drop_first=True).astype(float); Dm.insert(0, 'const', 1.0); fit = moderated_fit(L, Dm, ['fib', 'nas'])
            for term in ['fib', 'nas']: out[f'{mod}_{term}_lfc'], out[f'{mod}_{term}_se'] = fit[term]
    R = pd.DataFrame(out); R = R[~R.index.isin(NOT_TESTED)]; md['cohort'] = acc
    print(acc, 'n', len(s), '| genes fitted', len(X), 'tested', len(R), '|', 'pyDESeq2' if raw else 'moderated linear model', '| rho(LGI, NAS) %.2f, rho(LGI, stage) %.2f' % (stats.spearmanr(md.lgi, md.nas)[0], stats.spearmanr(md.lgi, md.fib)[0]), flush=True)
    return R, md


PER, SC = {}, []
for acc in COHORTS:
    f = f'{OUT}/per_cohort/{acc}.pkl'
    if not os.path.exists(f):
        r = run(acc); pickle.dump(r, open(f + '.tmp', 'wb')); os.replace(f + '.tmp', f)
    PER[acc], md = pickle.load(open(f, 'rb')); SC.append(md)
pickle.dump(PER, open(f'{OUT}/primary_per_cohort.pkl', 'wb')); pd.concat(SC).round(4).to_csv(f'{OUT}/Table_PM0_sample_covariates.csv')

RES = {k: dl_meta(PER, k, COHORTS) for k in ['U_fib', 'U_nas', 'A_fib', 'A_nas']}; G = pd.DataFrame({'gene_name': NAMES.reindex(RES['U_fib'].index)})
for k, r in RES.items():
    for c in ['lfc', 'z', 'q', 'same_sign', 'nominal', 'robust']: G[f'{k}_{c}'] = r[c]
G.round(5).to_csv(f'{OUT}/Table_PM1_meta_per_gene.csv.gz')
lab = {'U_fib': 'fibrosis stage, not adjusted for composition', 'U_nas': 'NAS, not adjusted for composition', 'A_fib': 'fibrosis stage, composition-adjusted', 'A_nas': 'NAS, composition-adjusted (activity axis)'}
C = pd.DataFrame([{'axis': lab[k], 'genes tested': len(r), 'FDR < 0.05': int((r.q < 0.05).sum()), 'robust': int(r.robust.sum()), 'robust up': int((r.robust & (r.z > 0)).sum()), 'robust down': int((r.robust & (r.z < 0)).sum())} for k, r in RES.items()])
C.to_csv(f'{OUT}/Table_PM2_counts.csv', index=False); print(C.to_string(index=False)); print('genes not tested (markers and IEG):', len(NOT_TESTED)); print('DONE')
