"""32 — Activity axis re-estimated with a gene-length covariate.

Module M4 of the activity axis is made of long genes and follows a long-gene index built without its own genes. This step tests
whether the NAS association of the activity genes is explained by that technical axis.

Per cohort (8 cohorts), OLS on log2 normalised expression, then DerSimonian-Laird meta-analysis (ext_common.dl_meta):
    M   : expr ~ [sex] + six marker composition scores + IEG + fibrosis + NAS            (OLS version of the primary model)
    ML  : M + long-gene index (LGI = mean z of the top length decile - mean z of the bottom decile of expressed genes)
Length-adjusted activity set = robust genes of the primary pyDESeq2 analysis that keep sign and FDR < 0.05 for NAS in model ML.
The primary analysis with pyDESeq2 and this covariate is still to be run (see extension/README.md).

Usage: python 32_activity_axis_length_adjusted.py <repo_root> <geo_dir> <geo_series.pkl> <two_axes_per_cohort.pkl> <activity_modules.pkl> <outdir>
Output: Table_Y1_activity_genes_length_adjusted.csv, Table_Y2_activity_v2_summary_by_module.csv, lgi_per_sample.csv, activity_v2_sets.pkl
"""
import os, sys, pickle
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
import pyannotables as pa
from ext_common import COHORTS, NAMES, MARKERS, dl_meta, ols_genes, design_covariates

PER0 = pickle.load(open(sys.argv[4], 'rb')); MODS = pickle.load(open(sys.argv[5], 'rb'))['MOD']; OUT = sys.argv[6]; os.makedirs(OUT, exist_ok=True)
T = pa.tables()['homo_sapiens-GRCh38-ensembl100']; T = T[~T.index.duplicated()]; GLEN = (T['End'] - T['Start']).astype(float)

PER, LG = {}, []
for acc in COHORTS:
    L, Z, md, cov = design_covariates(acc)
    g = GLEN.reindex(Z.index).dropna(); md['lgi'] = Z.loc[g.index[g >= g.quantile(.9)]].mean() - Z.loc[g.index[g <= g.quantile(.1)]].mean(); md['lgi'] = (md.lgi - md.lgi.mean()) / md.lgi.std()
    res = {}
    for mod, extra in [('M', []), ('ML', ['lgi'])]:
        o = ols_genes(L, md, cov + list(MARKERS) + extra + ['ieg', 'fib', 'nas'], ['fib', 'nas'])
        for t in o: res[f'{mod}_{t}_lfc'], res[f'{mod}_{t}_se'] = o[t]
    PER[acc] = pd.DataFrame(res); md['cohort'] = acc; LG.append(md[['lgi', 'fib', 'nas', 'cohort']])
    print(acc, 'n', len(md), '| rho(LGI, NAS) %.2f' % stats.spearmanr(md.lgi, md.nas)[0], flush=True)
pd.concat(LG).round(4).to_csv(f'{OUT}/lgi_per_sample.csv')

A0 = dl_meta(PER0, 'A_nas', COHORTS); M = dl_meta(PER, 'M_nas', COHORTS); ML = dl_meta(PER, 'ML_nas', COHORTS)
orig = A0.index[A0.robust]; mod_of = {g: f'M{i}' for i, gs in MODS.items() for g in gs}
Y = pd.DataFrame({'gene_name': NAMES.reindex(orig), 'module': [mod_of.get(g, 'unassigned') for g in orig], 'genomic_length_kb': (GLEN.reindex(orig) / 1e3).round(1),
                  'deseq2_z': A0.z.reindex(orig), 'ols_z': M.z.reindex(orig), 'ols_lgi_z': ML.z.reindex(orig), 'ols_lgi_q': ML.q.reindex(orig), 'ols_lgi_robust': ML.robust.reindex(orig)})
Y['v2'] = (np.sign(Y.ols_lgi_z) == np.sign(Y.deseq2_z)) & (Y.ols_lgi_q < 0.05)
Y.round(4).to_csv(f'{OUT}/Table_Y1_activity_genes_length_adjusted.csv')
summ = Y.groupby('module').agg(genes=('v2', 'size'), kept_v2=('v2', 'sum'), median_z_before=('ols_z', 'median'), median_z_after=('ols_lgi_z', 'median'), median_length_kb=('genomic_length_kb', 'median')).round(2)
summ.to_csv(f'{OUT}/Table_Y2_activity_v2_summary_by_module.csv'); print(summ.to_string())
print('original', len(orig), '| length-adjusted', int(Y.v2.sum()), '| robust for NAS with OLS: model M', int(M.robust.sum()), '| model ML', int(ML.robust.sum()))


def sets_for(cohorts):
    a = dl_meta(PER0, 'A_nas', cohorts); l = dl_meta(PER, 'ML_nas', cohorts); f = dl_meta(PER0, 'U_fib', cohorts)
    ok = a.robust & (np.sign(l.z.reindex(a.index)) == np.sign(a.z)) & (l.q.reindex(a.index) < 0.05)
    return {'A_up': list(a.index[ok & (a.z > 0)]), 'A_dn': list(a.index[ok & (a.z < 0)]), 'A_up_v1': list(a.index[a.robust & (a.z > 0)]), 'A_dn_v1': list(a.index[a.robust & (a.z < 0)]),
            'C_up': list(f.index[f.robust & (f.z > 0)]), 'C_dn': list(f.index[f.robust & (f.z < 0)])}


S = {'S8': sets_for(COHORTS), 'S7': sets_for([c for c in COHORTS if c != 'GSE193066'])}
print({k: {kk: len(v) for kk, v in d.items()} for k, d in S.items()}); pickle.dump(S, open(f'{OUT}/activity_v2_sets.pkl', 'wb')); print('DONE')
