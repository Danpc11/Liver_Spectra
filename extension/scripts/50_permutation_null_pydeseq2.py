"""50 — Permutation null of the activity axis with the fits of the primary model itself (pyDESeq2 where there are counts).

Step 48 gives the null for the linear version of the primary model. Here every permutation refits the composition-adjusted model
of step 44 (pyDESeq2 in the five cohorts with counts, moderated linear model in the other three) after permuting NAS among the
patients of the same cohort and the same fibrosis stage, which keeps the relation of NAS with stage. The observed count is that
of step 44. One file per permutation is written, so the run can be stopped and resumed, and more permutations can be added.

Two nulls (argument 8):
    stage      NAS is permuted among patients of the same cohort and stage. It keeps the relation of NAS with stage and breaks its
               relation with the other covariates of the model (sex, composition scores, IEG, long-gene index). It is a control
               of exchange within stage.
    residual   NAS is regressed, within the cohort, on every other term of the adjusted model; the residuals are permuted and
               added back to the fitted values. NAS keeps its dependence on stage and on the covariates and loses only what is
               left of its relation with expression. This is the null for the inference of the adjusted model.

Usage: python 50_permutation_null_pydeseq2.py <repo_root> <geo_dir> <geo_series.pkl> <primary_per_cohort.pkl> <outdir> [n_permutations=30] [n_cpus] [null=stage|residual]
Output: perm/perm_NNN.pkl and Table_RV5_permutation_null_pydeseq2.csv (stage); perm_residual/ and Table_RV6_permutation_null_covariate_preserving.csv (residual)
"""
import os, sys, pickle
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import special
import pyannotables as pa
from ext_common import COHORTS, NAMES, MARKERS, IEG, load, to_ids, zmat, dl_meta

PER = pickle.load(open(sys.argv[4], 'rb')); OUT = sys.argv[5]; NPERM = int(sys.argv[6]) if len(sys.argv) > 6 else 30; NCPU = int(sys.argv[7]) if len(sys.argv) > 7 else min(16, os.cpu_count() or 1); NULL = sys.argv[8] if len(sys.argv) > 8 else 'stage'; assert NULL in ('stage', 'residual'); PD = 'perm' if NULL == 'stage' else 'perm_residual'; TAB = 'Table_RV5_permutation_null_pydeseq2.csv' if NULL == 'stage' else 'Table_RV6_permutation_null_covariate_preserving.csv'; os.makedirs(f'{OUT}/{PD}', exist_ok=True)
T = pa.tables()['homo_sapiens-GRCh38-ensembl100']; T = T[~T.index.duplicated()]; GLEN = (T['End'] - T['Start']).astype(float)
names_all = NAMES.astype(str); NOT_TESTED = set(names_all.index[np.any([names_all.str.match(p).values for p in MARKERS.values()], axis=0) | names_all.isin(IEG).values])


def trigamma_inv(x):
    y = 0.5 + 1 / x
    for _ in range(50):
        d = special.polygamma(1, y) * (1 - special.polygamma(1, y) / x) / special.polygamma(2, y); y += d
        if abs(d / y) < 1e-8: break
    return y


def prepare(acc):
    X, m, raw = load(acc); X = to_ids(X); X = X.loc[:, ~X.columns.duplicated()]; m = m[~m.index.duplicated()]
    s = [c for c in X.columns if c in m.index and m.loc[c, ['fib', 'nas']].notna().all()]; X = X.loc[X.index.intersection(NAMES.index), s]; m = m.loc[s]; X = X[X.median(axis=1) >= (10 if raw else 1)]; names = NAMES.reindex(X.index).astype(str)
    if raw: X = X.round(); lg = np.log(X.replace(0, np.nan)); sf = np.exp(lg.sub(lg.mean(axis=1), axis=0).median()); L = np.log2(X / sf + 1)
    else: L = np.log2(X + 1)
    Z = zmat(L); md = pd.DataFrame({ct: Z[names.str.match(p).values].mean() for ct, p in MARKERS.items()}); md['ieg'] = Z[names.isin(IEG).values].mean()
    g = GLEN.reindex(Z.index).dropna(); g = g[~g.index.isin(NOT_TESTED)]; lgi = Z.loc[g.index[g >= g.quantile(.9)]].mean() - Z.loc[g.index[g <= g.quantile(.1)]].mean(); md['lgi'] = (lgi - lgi.mean()) / lgi.std(); md['fib'] = m.fib.values; md['nas'] = m.nas.values; cov = []
    sx = m.sexo.astype(str).str[0].str.upper()
    if set(sx) <= {'F', 'M'} and sx.nunique() == 2: md['sexo'] = sx.values; cov = ['sexo']
    return X, L, md, cov + list(MARKERS) + ['ieg', 'lgi', 'fib', 'nas'], raw


DATA = {acc: prepare(acc) for acc in COHORTS}


def fit(acc, nas):
    X, L, md, terms, raw = DATA[acc]; md = md.copy(); md['nas'] = nas
    if raw:
        from pydeseq2.dds import DeseqDataSet
        from pydeseq2.ds import DeseqStats
        dds = DeseqDataSet(counts=X.T.astype(int), metadata=md, design='~ ' + ' + '.join(terms), refit_cooks=False, quiet=True, n_cpus=NCPU); dds.deseq2(); cols = list(dds.obsm['design_matrix'].columns); v = np.zeros(len(cols)); v[cols.index('nas')] = 1
        st = DeseqStats(dds, contrast=v, cooks_filter=False, independent_filter=False, quiet=True, n_cpus=NCPU); st.summary(); R = pd.DataFrame({'P_nas_lfc': st.results_df.log2FoldChange, 'P_nas_se': st.results_df.lfcSE})
    else:
        Dm = pd.get_dummies(md[terms], drop_first=True).astype(float); Dm.insert(0, 'const', 1.0); Dv = Dm.values; Y = L.values.T; XtXi = np.linalg.pinv(Dv.T @ Dv); B = XtXi @ Dv.T @ Y; df = Y.shape[0] - np.linalg.matrix_rank(Dv); s2 = ((Y - Dv @ B) ** 2).sum(0) / df
        e = np.log(s2) - special.digamma(df / 2) + np.log(df / 2); ev = ((e - e.mean()) ** 2).sum() / (len(e) - 1) - special.polygamma(1, df / 2)
        if ev > 0: d0 = 2 * trigamma_inv(ev); s02 = np.exp(e.mean() + special.digamma(d0 / 2) - np.log(d0 / 2)); sp = (d0 * s02 + df * s2) / (d0 + df)
        else: sp = np.full_like(s2, np.exp(e.mean()))
        j = list(Dm.columns).index('nas'); R = pd.DataFrame({'P_nas_lfc': B[j], 'P_nas_se': np.sqrt(sp * XtXi[j, j])}, index=L.index)
    return R[~R.index.isin(NOT_TESTED)]


obs = dl_meta(PER, 'A_nas', COHORTS); rows = [{'labels': 'observed (step 44)', 'robust genes': int(obs.robust.sum()), 'genes with FDR < 0.05': int((obs.q < 0.05).sum())}]
for i in range(1, NPERM + 1):
    f = f'{OUT}/{PD}/perm_{i:03d}.pkl'
    if not os.path.exists(f):
        rng = np.random.default_rng(20261204 + i); P_ = {}
        for acc in COHORTS:
            md = DATA[acc][2]; nas = md.nas.values.copy()
            if NULL == 'stage':
                for s_ in np.unique(md.fib.values): k = np.where(md.fib.values == s_)[0]; nas[k] = nas[rng.permutation(k)]
            else:
                Dc = pd.get_dummies(md[[t for t in DATA[acc][3] if t != 'nas']], drop_first=True).astype(float); Dc.insert(0, 'const', 1.0); fitted = Dc.values @ np.linalg.lstsq(Dc.values, nas.astype(float), rcond=None)[0]; res = nas - fitted; nas = fitted + res[rng.permutation(len(res))]
            P_[acc] = fit(acc, nas)
        r = dl_meta(P_, 'P_nas', COHORTS); pickle.dump((int(r.robust.sum()), int((r.q < 0.05).sum())), open(f + '.tmp', 'wb')); os.replace(f + '.tmp', f)
    a, b = pickle.load(open(f, 'rb')); rows.append({'labels': 'permutation %d' % i, 'robust genes': a, 'genes with FDR < 0.05': b}); print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(f'{OUT}/{TAB}', index=False)
R5 = pd.DataFrame(rows); p = R5['robust genes'][1:]; print('observed robust %d | %d permutations (%s null): median %g, maximum %d' % (R5.iloc[0, 1], len(p), NULL, p.median(), p.max())); print('DONE')
