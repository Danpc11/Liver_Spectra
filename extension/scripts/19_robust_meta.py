"""19 — Robust per-gene stage effects: per-cohort pyDESeq2 models and random-effects meta-analysis.

For each cohort separately (no cross-cohort batch correction of the response):
    M1: counts ~ [sex] + six composition scores + ordinal stage + step(F4)
    M2: M1 + immediate-early-gene (IEG) score
Per-cohort Wald log2 fold changes and standard errors of `orden` (trend per stage) and `step` (extra change at F4)
are combined by DerSimonian-Laird random effects. Leave-one-cohort-out (LOCO) and sign consistency are reported.

Usage: python 19_robust_meta.py <repo_root> <outdir>     (needs results/intermediate from step 01)
Outputs: Table_R1_meta_per_gene.csv, Table_R0_models.csv
(Table_R2 and Table_R3 in results/block1 were derived from Table_R1 in the recorded session; see asrun/session_record.ipynb.)
"""
import os, sys, numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

ROOT, OUT = sys.argv[1], sys.argv[2]
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
from common import MARKERS, COHORTS, inter, tab  # noqa: E402

os.makedirs(OUT, exist_ok=True)
NCPU = min(16, os.cpu_count() or 1)
IEG = ['FOS', 'FOSB', 'JUN', 'JUNB', 'EGR1', 'EGR2', 'ATF3', 'NR4A1', 'IER2', 'ZFP36', 'DUSP1', 'KLF2', 'KLF6', 'BTG2', 'SOCS3', 'PPP1R15A']
YAP = ['CCN1', 'CCN2', 'ANKRD1', 'AMOTL2', 'AXL', 'LATS2', 'TEAD1', 'TEAD4', 'CRIM1', 'F3', 'GADD45B', 'SERPINE1', 'TGFB2', 'THBS1', 'DKK1', 'WWC1', 'AJUBA']

X, keep = pd.read_pickle(inter('expr.pkl')); A = pd.read_pickle(inter('expr_adj.pkl')); M = pd.read_pickle(inter('meta.pkl'))
counts = pd.read_pickle(inter('counts.pkl'))
names = keep.set_index('gene_id').gene_name.astype(str).reindex(A.index)
Az = ((A.T - A.mean(axis=1)) / A.std(axis=1).replace(0, 1)).T
comp = pd.DataFrame({ct: Az[names.str.match(p).values].mean() for ct, p in MARKERS.items()})
is_marker = pd.Series(False, index=A.index)
for p in MARKERS.values(): is_marker |= names.str.match(p).values
comp['ieg'] = Az[names.isin(IEG).values].mean()
CC = list(MARKERS)


def fit(c, with_ieg):
    s = M.index[(M.cohorte == c) & (M.estadio != 'Control')]
    md = comp.loc[s].copy(); md['orden'] = M.loc[s, 'orden'].astype(float); md['step'] = (M.loc[s, 'orden'] >= 5).astype(float)
    terms = CC + (['ieg'] if with_ieg else []) + ['orden', 'step']
    if set(M.loc[s, 'sexo']) <= {'F', 'M'} and M.loc[s, 'sexo'].nunique() == 2:
        md['sexo'] = M.loc[s, 'sexo'].values; terms = ['sexo'] + terms
    cnt = counts[c].loc[keep.gene_id, s].T.astype(int)
    dds = DeseqDataSet(counts=cnt, metadata=md, design='~ ' + ' + '.join(terms), refit_cooks=False, quiet=True, n_cpus=NCPU)
    dds.deseq2()
    cols = list(dds.obsm['design_matrix'].columns); out = {}
    for term in ['orden', 'step']:
        v = np.zeros(len(cols)); v[cols.index(term)] = 1
        st = DeseqStats(dds, contrast=v, cooks_filter=False, independent_filter=False, quiet=True, n_cpus=NCPU); st.summary()
        r = st.results_df; out[term] = (r.log2FoldChange, r.lfcSE)
    return out, len(s), int(md.step.sum())


def dl(B, S):
    """DerSimonian-Laird random effects over columns; NaN-tolerant. Returns beta, se, p, I2."""
    W = 1 / S ** 2; k = (~np.isnan(B)).sum(1)
    bf = np.nansum(W * B, 1) / np.nansum(W, 1)
    Q = np.nansum(W * (B - bf[:, None]) ** 2, 1)
    Cc = np.nansum(W, 1) - np.nansum(W ** 2, 1) / np.nansum(W, 1)
    tau2 = np.clip((Q - (k - 1)) / Cc, 0, None)
    Wr = 1 / (S ** 2 + tau2[:, None]); b = np.nansum(Wr * B, 1) / np.nansum(Wr, 1); se = np.sqrt(1 / np.nansum(Wr, 1))
    I2 = np.clip((Q - (k - 1)) / np.where(Q > 0, Q, np.nan), 0, None)
    return b, se, 2 * stats.norm.sf(np.abs(b / se)), I2


R = pd.DataFrame({'gene_name': names, 'composition_marker': is_marker, 'IEG_set': names.isin(IEG).values, 'YAP_TAZ_set': names.isin(YAP).values})
info = []
for mod, with_ieg in [('M1', False), ('M2', True)]:
    res = {}
    for c in COHORTS:
        res[c], n, nf4 = fit(c, with_ieg); info.append({'model': mod, 'cohort': c, 'n': n, 'n_F4': nf4}); print(mod, c, 'n', n, 'F4', nf4, flush=True)
    for term in ['orden', 'step']:
        B = np.column_stack([res[c][term][0].reindex(R.index).values for c in COHORTS]); S = np.column_stack([res[c][term][1].reindex(R.index).values for c in COHORTS])
        for j, c in enumerate(COHORTS): R[f'{mod}_{term}_lfc_{c}'] = B[:, j]; R[f'{mod}_{term}_se_{c}'] = S[:, j]
        b, se, p, I2 = dl(B, S); ok = ~np.isnan(p); q = np.full(len(p), np.nan); q[ok] = multipletests(p[ok], method='fdr_bh')[1]
        R[f'{mod}_{term}_meta_lfc'] = b; R[f'{mod}_{term}_meta_se'] = se; R[f'{mod}_{term}_meta_p'] = p; R[f'{mod}_{term}_meta_q'] = q; R[f'{mod}_{term}_I2'] = I2
        R[f'{mod}_{term}_same_sign_all'] = (np.sign(B) == np.sign(b)[:, None]).all(1)
        loco = []
        for j in range(len(COHORTS)):
            kk = [i for i in range(len(COHORTS)) if i != j]; bj, sj, pj, _ = dl(B[:, kk], S[:, kk]); loco.append((pj < 0.05) & (np.sign(bj) == np.sign(b)))
        R[f'{mod}_{term}_LOCO_all'] = np.all(loco, axis=0)
        z = B / S; big = [COHORTS.index('GSE135251'), COHORTS.index('GSE162694')]   # the two cohorts with >= 12 F4 biopsies
        R[f'{mod}_{term}_both_large_cohorts'] = ((2 * stats.norm.sf(np.abs(z[:, big])) < 0.05).all(1)) & (np.sign(B[:, big]) == np.sign(b)[:, None]).all(1)

# robust calls
for mod in ['M1', 'M2']:
    R[f'{mod}_trend_robust'] = (R[f'{mod}_orden_meta_q'] < 0.05) & R[f'{mod}_orden_same_sign_all'] & R[f'{mod}_orden_LOCO_all']
    R[f'{mod}_step_robust'] = (R[f'{mod}_step_meta_q'] < 0.05) & R[f'{mod}_step_both_large_cohorts']
R.round(5).to_csv(os.path.join(OUT, 'Table_R1_meta_per_gene.csv'))
pd.DataFrame(info).to_csv(os.path.join(OUT, 'Table_R0_models.csv'), index=False)
