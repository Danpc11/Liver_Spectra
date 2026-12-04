"""31 — Co-expression modules of the activity axis.

The robust composition-adjusted NAS genes (step 21b) are clustered on their mean within-cohort correlation in seven cohorts with
sex annotation (Ward linkage, four clusters). Modules are named by rule (direction and size); Table_X1b gives their content (gene families, gene length, hub genes).
With the per-cohort coefficients of step 21 the four were: secreted-protein (M1), lipid-metabolic (M2), inflammatory-matrix (M3), long-gene (M4). Average linkage recovers M1-M3 (sensitivity table).

Usage: python 31_activity_modules.py <repo_root> <geo_dir> <geo_series.pkl> <two_axes_per_cohort.pkl> <outdir> [CollecTRI_regulons.csv]
Output: Table_X1_activity_modules_genes.csv, Table_X1b_module_summary.csv, Table_X1c_clustering_sensitivity.csv, activity_modules.pkl
"""
import os, sys, pickle
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import linkage, fcluster
from ext_common import COHORTS, NAMES, load, to_ids, dl_meta

PER = pickle.load(open(sys.argv[4], 'rb')); OUT = sys.argv[5]; os.makedirs(OUT, exist_ok=True); CT = sys.argv[6] if len(sys.argv) > 6 else None
SEVEN = ['GSE130970', 'GSE162694', 'GSE174478', 'GSE281797', 'GSE193066', 'GSE192959', 'GSE193080']
NAME = {1: 'M1 (mostly down, smaller)', 2: 'M2 (mostly up, larger)', 3: 'M3 (mostly up, smaller)', 4: 'M4 (mostly down, larger)'}      # named by rule; the content of each module is in Table_X1b
import re, pyannotables as pa
_T = pa.tables()['homo_sapiens-GRCh38-ensembl100']; _T = _T[~_T.index.duplicated()]; GLEN = (_T['End'] - _T['Start']).astype(float)
FAM = {'ribosomal and translation': r'^(RP[LS][0-9]|RPLP|EEF1|EIF[3-4]|UBA52|RACK1|NACA|BTF3)', 'immune and matrix': r'^(CD[0-9]+[A-Z]?$|HLA-|CXCL|CCL[0-9]|CCR[0-9]|IL[0-9]+R|TNF|LCP|FCGR|C1Q|TLR[0-9]|IRF|STAT[1-6]|IFI|GBP[1-7]|TREM|S100A|COL[0-9]+A|MMP[0-9]|TIMP[1-4]|LAM[ABC][0-9]|ITGA|ITGB|THBS|SERPINE|PDGF|TGFB|LGALS|ANXA|VIM$|TNC$)',
       'hepatocyte metabolism': r'^(CYP[0-9]|APO[A-Z]|UGT[12]|SLC2[257]A|SLCO1|ADH[1-7]|ALDH|HSD|AKR1|ACS[LMS]|ACA[ACDT]|ACOX|ACOT|CPT[12]|FASN$|SCD$|DGAT|GPAM|GPD1|PKLR|PCK|G6PC|ME[1-3]$|ELOVL|FADS|PPAR|EHHADH|HADH|CES[12]|PNPLA|PLIN|LPIN|MOGAT|AGPAT|FABP|INSIG|SREBF|TM6SF2)'}

E = {}
for acc in SEVEN:
    X, m, raw = load(acc); X = to_ids(X.copy()); X = X.loc[:, ~X.columns.duplicated()]
    L = np.log2(X / X.sum() * 1e6 + 1) if raw else np.log2(X + 1); E[acc] = L[L.mean(1) > 1]
a = dl_meta(PER, 'A_nas', COHORTS); up = set(a.index[a.robust & (a.z > 0)]); genes = sorted(a.index[a.robust]); common = [g for g in genes if all(g in E[c].index for c in E)]
R = sum(np.corrcoef(E[c].loc[common].values) for c in E) / len(E); Zl = linkage(R, method='ward'); cl = pd.Series(fcluster(Zl, 4, 'maxclust'), index=common)
# label clusters by content so that the numbering does not depend on the order returned by the clustering
frac_up = cl.groupby(cl).apply(lambda s: np.mean([g in up for g in s.index])); size = cl.value_counts()
downs = sorted([c for c in size.index if frac_up[c] < .5], key=lambda c: size[c]); ups = sorted([c for c in size.index if frac_up[c] >= .5], key=lambda c: -size[c])
relabel = {downs[0]: 1, ups[0]: 2, ups[1]: 3, downs[1]: 4}; cl = cl.map(relabel); MOD = {i: list(cl.index[cl == i]) for i in range(1, 5)}
print('activity genes', len(genes), '| clustered', len(common), '| module sizes', {NAME[i]: len(MOD[i]) for i in MOD})
pd.DataFrame([{'module': NAME[i], 'gene': NAMES.get(g, g), 'gene_id': g, 'direction': 'up' if g in up else 'down'} for i in MOD for g in MOD[i]]).to_csv(f'{OUT}/Table_X1_activity_modules_genes.csv', index=False)

rows = []
ct = pd.read_csv(CT) if CT else None; bg = set(NAMES.reindex(E['GSE130970'].index).dropna().values)
for i in MOD:
    nm = NAMES.reindex(MOD[i]).values; idx = (cl == i).values; cen = pd.Series(R[np.ix_(idx, idx)].mean(1), index=NAMES.reindex(cl.index[idx]).values).sort_values(ascending=False); enr = []
    if ct is not None:
        for tf, t in ct[ct.target.isin(bg)].groupby('source'):
            tg = set(t.target)
            if len(tg) < 15: continue
            k = len(set(nm) & tg)
            if k >= 4: enr.append((tf, k, stats.fisher_exact([[k, len(nm) - k], [len(tg) - k, len(bg) - len(tg) - len(nm) + k]], alternative='greater')[1]))
    nms = pd.Series(nm).dropna().astype(str)
    rows.append({'module': NAME[i], 'genes': len(MOD[i]), 'share up': round(np.mean([g in up for g in MOD[i]]), 2), **{f'{k} genes (%)': round(100 * nms.str.match(p).mean(), 1) for k, p in FAM.items()}, 'median genomic length (kb)': round(GLEN.reindex(MOD[i]).median() / 1e3, 1), 'hub genes': ', '.join(cen.index[:20]),
                 'CollecTRI regulons (targets in module, P)': '; '.join('%s (%d, %.1e)' % e for e in sorted(enr, key=lambda x: x[2])[:6])})
pd.DataFrame(rows).to_csv(f'{OUT}/Table_X1b_module_summary.csv', index=False)

sens = []
for meth, Zm in [('ward', Zl), ('average', linkage(R, method='average', metric='correlation'))]:
    for k in [4, 6]:
        c2 = pd.Series(fcluster(Zm, k, 'maxclust'), index=common)
        for j in sorted(c2.unique()):
            g = set(c2.index[c2 == j]); sens.append({'linkage': meth, 'clusters': k, 'cluster size': len(g), **{NAME[i]: len(g & set(MOD[i])) for i in MOD}})
pd.DataFrame(sens).to_csv(f'{OUT}/Table_X1c_clustering_sensitivity.csv', index=False)
pickle.dump({'MOD': MOD, 'cl': cl, 'names': NAME}, open(f'{OUT}/activity_modules.pkl', 'wb')); print('DONE')
