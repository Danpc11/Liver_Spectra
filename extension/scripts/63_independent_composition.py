"""63 — An independent measurement of composition: single-nucleus RNA-seq.

The composition scores of the primary model are means of marker genes in bulk tissue. This step measures composition with data
that do not pass through those scores, prepared by 63a_single_nucleus_reference.py:
    reference   GSE212837 (Wang et al. 2023; 128,851 nuclei of 12 human livers, labelled by the authors): expression profile of
                five classes (hepatocyte, cholangiocyte, endothelium, stellate cell, immune) and 60 marker genes per class
                taken from the data (largest fold over the other classes);
    by stage    GSE202379 (Gribben et al. 2024; 59 samples, SAF score per patient): every nucleus labelled by correlation with
                the reference profiles, immune nuclei split into myeloid and lymphoid with canonical genes.
    (1) Nuclei counted by class and fibrosis stage, per patient (samples of one patient added). Patients with a SAF score, and
        explants at end stage as F4; healthy donors apart. Spearman correlation with stage; the same among non-hepatocyte nuclei,
        which does not depend on how many hepatocyte nuclei a preparation yields. Direction compared with the bulk marker scores.
    (2) Where the genes of the two components are expressed: class with the highest expression in the reference for the robust
        genes of the composition and activity components, up and down.
    (3) Within hepatocytes: pseudobulk of the hepatocyte nuclei of each patient; score of the activity genes and of the
        composition genes whose highest expression is in hepatocytes; relation with the SAF activity grade and the stage. A stage
        effect that stays inside one cell class is a change within the cell, not of composition.
    (4) Bulk cohorts: fractions of the five classes estimated by non-negative least squares on the reference markers; correlation
        with the marker scores of the primary model; and the per-gene linear models of step 59 (8 cohorts) with the estimated
        fractions in place of the marker scores. Reference markers are fitted and not tested.
The nuclei of GSE202379 were prepared in batches and the yield of hepatocyte nuclei differs between preparations; proportions
of nuclei are not proportions of cells or of tissue volume.

Usage: python 63_independent_composition.py <repo_root> <geo_dir> <geo_series.pkl> <primary Table_D1> <dir with the tables of 63a> <outdir>
Output: Table_SN1_nuclei_by_patient.csv, Table_SN2_nuclei_by_stage.csv, Table_SN3_expression_class_of_component_genes.csv,
        Table_SN4_within_hepatocytes.csv, Table_SN5_bulk_fractions_vs_marker_scores.csv, Table_SN6_attenuation_with_estimated_fractions.csv,
        Table_SN7_bulk_fractions_per_patient.csv, Table_SN8_hepatocyte_scores_per_patient.csv
"""
import os, sys, json, warnings
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from scipy.optimize import nnls
from ext_common import COHORTS, MARKERS, IEG, NAMES, design_covariates, dl_meta, ols_genes
warnings.filterwarnings('ignore')
G = pd.read_csv(sys.argv[4], index_col=0); SN, OUT = sys.argv[5:7]; os.makedirs(OUT, exist_ok=True); pd.set_option('display.width', 250, 'display.max_rows', 300, 'display.max_columns', 30)
T = pd.read_csv(f'{SN}/g202_nuclei_per_sample.csv'); R = pd.read_csv(f'{SN}/ref_profiles_cpm.csv.gz', index_col=0); MK = json.load(open(f'{SN}/ref_markers.json')); HP = pd.read_csv(f'{SN}/g202_pseudobulk_hepatocyte_per_sample.csv.gz', index_col=0); CL = ['Hepatocyte', 'Cholangiocyte', 'Endothelium', 'Stellate cell', 'Myeloid', 'Lymphoid']
EN = {'Hepatocito': 'Hepatocyte', 'HSC': 'Stellate cell', 'Colangiocito': 'Cholangiocyte', 'Macrofago': 'Macrophage', 'Linfocito': 'Lymphocyte', 'Endotelio': 'Endothelium'}; Gn = G.drop_duplicates('gene_name').set_index('gene_name')

# ---------- (1) nuclei by class and stage ----------
saf = T['saf score'].astype(str); T['S'] = pd.to_numeric(saf.str.extract(r'S(\d)')[0]); T['A'] = pd.to_numeric(saf.str.extract(r'A(\d)')[0]); T['F'] = pd.to_numeric(saf.str.extract(r'F(\d)')[0]); T.loc[saf == 'end stage', 'F'] = 4; T['group'] = np.where(saf == 'healthy control', 'healthy donor', np.where(saf == 'end stage', 'end stage (explant)', 'biopsy with SAF score'))
P1 = T.groupby('patient id').agg(group=('group', 'first'), samples=('sample', 'size'), S=('S', 'first'), A=('A', 'first'), F=('F', 'first'), nuclei=('nuclei', 'sum'), **{c: (c, 'sum') for c in CL}).reset_index()
for c in CL: P1[c + ' (% of nuclei)'] = 100 * P1[c] / P1.nuclei
npc = [c for c in CL if c != 'Hepatocyte']
for c in npc: P1[c + ' (% of non-hepatocyte nuclei)'] = 100 * P1[c] / P1[npc].sum(axis=1)
P1.round(2).to_csv(f'{OUT}/Table_SN1_nuclei_by_patient.csv', index=False); D = P1[P1.group != 'healthy donor']; print('patients', len(P1), '|', P1.group.value_counts().to_dict(), '| stage', D.F.value_counts().sort_index().astype(int).to_dict(), '| nuclei', int(P1.nuclei.sum()), flush=True)
BULK = {'Hepatocyte': -1, 'Cholangiocyte': 1, 'Stellate cell': 1, 'Endothelium': 0, 'Myeloid': 0, 'Lymphoid': 1}; rows = []   # sign of the pooled bulk trajectory of step 57 (0: no slope detected in either segment)
for c in CL:
    for den in ['% of nuclei', '% of non-hepatocyte nuclei']:
        col = f'{c} ({den})'
        if col not in P1: continue
        rho, p = stats.spearmanr(D.F, D[col]); e, l = D[col][D.F <= 2], D[col][D.F >= 3]; u = stats.mannwhitneyu(e, l).pvalue; rb = stats.spearmanr(D.F[D.group != 'end stage (explant)'], D[col][D.group != 'end stage (explant)'])
        rows.append({'class': c, 'denominator': den, 'patients': len(D), 'healthy donors, median': round(P1[col][P1.group == 'healthy donor'].median(), 1), **{f'F{k}, median (n = {int((D.F == k).sum())})': round(D[col][D.F == k].median(), 1) for k in range(5)}, 'Spearman rho with stage': round(rho, 2), 'P': float('%.3g' % p), 'F0 to F2 against F3 and F4, Mann-Whitney P': float('%.3g' % u),
                     'rho, biopsies only (no explants)': round(rb[0], 2), 'P, biopsies only': float('%.3g' % rb[1]), 'direction of the bulk marker score with stage (step 57)': {1: 'rises', -1: 'falls', 0: 'no slope detected'}[BULK[c]]})
SN2 = pd.DataFrame(rows); SN2.to_csv(f'{OUT}/Table_SN2_nuclei_by_stage.csv', index=False); print('\n(1) nuclei by stage'); print(SN2.to_string(index=False), flush=True)

# ---------- (2) expression class of the genes of each component ----------
Rg = R[~R.index.duplicated()]; top = Rg.idxmax(axis=1); share = Rg.max(axis=1) / Rg.sum(axis=1).replace(0, np.nan); rows = []
for comp, zc_, rc in [('composition (stage, not adjusted)', 'U_fib_z', 'U_fib_robust'), ('activity (NAS, composition-adjusted)', 'A_nas_z', 'A_nas_robust')]:
    for d_, sg in [('up', 1), ('down', -1)]:
        g = Gn.index[Gn[rc].astype(bool) & (np.sign(Gn[zc_]) == sg)]; k = g.intersection(Rg.index[Rg.sum(axis=1) > 5]); vc = top[k].value_counts(normalize=True) * 100
        rows.append({'component': comp, 'direction in disease': d_, 'robust genes': len(g), 'expressed in the reference': len(k), **{f'highest in {c} (%)': round(vc.get(c, 0), 1) for c in Rg.columns}, 'median share of the top class': round(share[k].median(), 2)})
k = Gn.index.intersection(Rg.index[Rg.sum(axis=1) > 5]); vc = top[k].value_counts(normalize=True) * 100; rows.append({'component': 'all tested genes', 'direction in disease': '', 'robust genes': len(Gn), 'expressed in the reference': len(k), **{f'highest in {c} (%)': round(vc.get(c, 0), 1) for c in Rg.columns}, 'median share of the top class': round(share[k].median(), 2)})
SN3 = pd.DataFrame(rows); SN3.to_csv(f'{OUT}/Table_SN3_expression_class_of_component_genes.csv', index=False); print('\n(2) expression class'); print(SN3.to_string(index=False), flush=True)

# ---------- (3) within hepatocytes ----------
H = HP; H = H.T.groupby(T.set_index('sample')['patient id'].reindex(H.columns).values).sum().T; nh = P1.set_index('patient id').Hepatocyte.reindex(H.columns); H = H.loc[:, nh >= 100]; H = H[~H.index.duplicated()]; Lh = np.log2(H / H.sum() * 1e6 + 1); Lh = Lh[(H > 0).mean(axis=1) >= 0.8]; Zh = ((Lh.T - Lh.mean(axis=1)) / Lh.std(axis=1)).T
info = P1.set_index('patient id').reindex(Zh.columns); sc = pd.DataFrame(index=Zh.columns); sets = {}
for lab, zc_, rc, only_hep in [('activity genes', 'A_nas_z', 'A_nas_robust', False), ('composition genes with highest expression in hepatocytes', 'U_fib_z', 'U_fib_robust', True), ('composition genes, all detected in hepatocytes', 'U_fib_z', 'U_fib_robust', False)]:
    g = Gn.index[Gn[rc].astype(bool)].intersection(Zh.index)
    if only_hep: g = g[(top.reindex(g) == 'Hepatocyte').values]
    up, dn = g[Gn.loc[g, zc_] > 0], g[Gn.loc[g, zc_] < 0]; s = Zh.loc[up].mean() - Zh.loc[dn].mean(); sc[lab] = (s - s.mean()) / s.std(); sets[lab] = (len(up), len(dn))
sc = pd.concat([info[['group', 'S', 'A', 'F', 'Hepatocyte']].rename(columns={'Hepatocyte': 'hepatocyte nuclei'}), sc], axis=1); sc.round(3).to_csv(f'{OUT}/Table_SN8_hepatocyte_scores_per_patient.csv'); rows = []
def lm(y, X, j):
    b = np.linalg.pinv(X.T @ X) @ X.T @ y; r = y - X @ b; df = len(y) - X.shape[1]; se = np.sqrt(np.diag(np.linalg.pinv(X.T @ X)) * (r ** 2).sum() / df); return b[j], se[j], 2 * stats.t.sf(abs(b[j] / se[j]), df)
for lab in sets:
    d = sc[sc.group != 'healthy donor'].dropna(subset=['F']); rho, p = stats.spearmanr(d.F, d[lab]); b = d[d.group == 'biopsy with SAF score'].dropna(subset=['A']); ra = stats.spearmanr(b.A, b[lab]); bf, sf_, pf = lm(b[lab].values, np.column_stack([np.ones(len(b)), b.F, b.A]), 1); ba, sa, pa = lm(b[lab].values, np.column_stack([np.ones(len(b)), b.F, b.A]), 2)
    rows.append({'score within hepatocytes': lab, 'genes up, down': '%d, %d' % sets[lab], 'patients with stage': len(d), 'Spearman rho with stage': round(rho, 2), 'P, stage': float('%.3g' % p), 'biopsies with SAF': len(b), 'Spearman rho with SAF activity': round(ra[0], 2), 'P, activity': float('%.3g' % ra[1]),
                 'per stage at equal activity (SD)': round(bf, 2), 'P ': float('%.3g' % pf), 'per activity grade at equal stage (SD)': round(ba, 2), 'P  ': float('%.3g' % pa)})
SN4 = pd.DataFrame(rows); SN4.to_csv(f'{OUT}/Table_SN4_within_hepatocytes.csv', index=False); print('\n(3) within hepatocytes, patients with 100 hepatocyte nuclei or more:', Zh.shape[1], '| genes', len(Zh)); print(SN4.to_string(index=False), flush=True)

# ---------- (4) bulk cohorts: estimated fractions ----------
REFM = sorted(set(sum(MK.values(), []))); PER = {'marker scores': {}, 'estimated fractions': {}, 'no composition term': {}}; rows, FR = [], []; mkn = list(MARKERS) + ['ieg']; FC = list(Rg.columns)
for acc in COHORTS:
    L, Z, md, cov = design_covariates(acc); nm = NAMES.reindex(L.index).astype(str); Lin = (2 ** L - 1); Lin.index = nm.values; Lin = Lin[~Lin.index.duplicated()]; g = [x for x in REFM if x in Lin.index]; A = Rg.loc[g].values; A = A / A.mean(axis=1, keepdims=True); Bk = Lin.loc[g]; Bk = Bk.values / Bk.values.mean(axis=1, keepdims=True)
    F_ = np.array([nnls(A, Bk[:, j])[0] for j in range(Bk.shape[1])]); F_ = F_ / F_.sum(axis=1, keepdims=True); fr = pd.DataFrame(F_, index=L.columns, columns=FC); fr['cohort'] = acc; fr['stage'] = md.fib.values - 1; fr['nas'] = md.nas.values; FR.append(fr)
    for ct, lab in EN.items():
        tgt = {'Macrophage': 'Immune', 'Lymphocyte': 'Immune'}.get(lab, lab); rho = stats.spearmanr(md[ct].values, fr[tgt].values)[0]; rows.append({'cohort': acc, 'marker score (primary model)': lab, 'estimated fraction': tgt, 'Spearman rho': round(rho, 2), 'n': len(md), 'reference markers used': len(g)})
    mk = np.zeros(len(L), bool)
    for ct, p in MARKERS.items(): mk |= nm.str.match(p).fillna(False).values
    mk |= nm.isin(IEG).values | nm.isin(REFM).values; md2 = md.copy(); md2.index = L.columns
    for c in FC[1:]: md2['fr_' + c] = fr[c].values
    for m_, terms in [('no composition term', []), ('marker scores', mkn), ('estimated fractions', ['fr_' + c for c in FC[1:]] + ['ieg'])]:
        fu = ols_genes(L, md2, cov + terms + ['fib', 'nas'], ['fib', 'nas']); PER[m_][acc] = pd.DataFrame({'fib_lfc': fu['fib'][0], 'fib_se': fu['fib'][1], 'nas_lfc': fu['nas'][0], 'nas_se': fu['nas'][1]})[~mk]
SN5 = pd.DataFrame(rows); SN5.to_csv(f'{OUT}/Table_SN5_bulk_fractions_vs_marker_scores.csv', index=False); pd.concat(FR).round(4).to_csv(f'{OUT}/Table_SN7_bulk_fractions_per_patient.csv'); print('\n(4) estimated fractions against marker scores, Spearman rho per cohort'); print(SN5.pivot(index='marker score (primary model)', columns='cohort', values='Spearman rho').assign(median=lambda x: x.median(axis=1)).round(2).to_string(), flush=True)
MT = {m_: {k: dl_meta(PER[m_], k, COHORTS) for k in ('fib', 'nas')} for m_ in PER}; rows = []
for m_ in ['marker scores', 'estimated fractions']:
    for k, lab in [('fib', 'stage'), ('nas', 'NAS')]:
        u, a = MT['no composition term'][k], MT[m_][k]; ix = u.index.intersection(a.index); rob = u.index[u.robust].intersection(ix)
        rows.append({'composition term in the model': m_, 'effect': lab, 'genes': len(ix), 'robust genes without a composition term': int(u.robust.sum()), 'robust genes with it': int(a.robust.sum()), 'effect left (slope of adjusted z on unadjusted z)': round(float(np.polyfit(u.z[ix], a.z[ix], 1)[0]), 3), 'median ratio of adjusted to unadjusted effect, robust genes': round(float((a.lfc[rob] / u.lfc[rob]).median()), 3)})
a, b = MT['marker scores'], MT['estimated fractions']
for k, lab in [('fib', 'stage'), ('nas', 'NAS')]: ix = a[k].index.intersection(b[k].index); rows.append({'composition term in the model': 'agreement of the two adjusted models', 'effect': lab, 'genes': len(ix), 'effect left (slope of adjusted z on unadjusted z)': np.nan, 'Spearman rho of adjusted z between the two models': round(stats.spearmanr(a[k].z[ix], b[k].z[ix])[0], 3), 'robust in both': int((a[k].robust[ix] & b[k].robust[ix]).sum())})
SN6 = pd.DataFrame(rows); SN6.to_csv(f'{OUT}/Table_SN6_attenuation_with_estimated_fractions.csv', index=False); print('\n(4b) attenuation'); print(SN6.to_string(index=False)); print('DONE')
