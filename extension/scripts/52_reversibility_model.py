"""52 — A model of reversibility: how much of each disease programme is undone by an intervention, and how fast.

Cohort: GSE83452 (microarray). Baseline biopsies with and without NASH, and a second biopsy about one year after a dietary
intervention or bariatric surgery, with the histological status at both times.
Quantities, per gene g:
    d_g   disease effect: NASH minus no NASH at baseline, estimated only in patients WITHOUT a second biopsy, so that d and c share
          no sample (a shared baseline would create a spurious reversal by regression to the mean);
    c_g   change between biopsies in patients with NASH at baseline, by group: surgery (NASH resolved), diet with NASH resolved,
          diet with NASH persisting. The change of scan batch within the pair is a covariate.
Model, per gene set S and group. The per-point effects b_g of the primary model (log2 fold change per NAS point for activity
genes, per fibrosis stage for composition genes; 812 patients, none from this cohort) define the disease programme:
    size of a shift v along the programme   P(v) = sum(v_g b_g) / sum(b_g^2)     in NAS points (or stages) that would give the same shift
    gap     = P(d): how far NASH is from no NASH at baseline;   change = P(c): how far the group moved between biopsies
    reversal fraction  R = - change / gap.   R = 0: the programme stays; R = 1: it returns to the level of patients without NASH;
    R > 1: beyond that level (the comparison group is obese patients without NASH, not healthy liver).
    If the programme relaxes exponentially towards the no-NASH level, R after the interval t gives the rate k = -ln(1 - R) / t and
    R depends on the reference: the table gives it with the gap of the independent patients and with the gap between the group's
    own baseline and the patients without NASH. The two differ by a factor of two or more; R is not a quantity to quote.
    the half-time ln 2 / k, with t = 1 year (the nominal interval of the study); reported only when R and its whole 95 % interval
    lie between 0 and 1. Otherwise the data show the direction of the change and not its timing.
    Microarray log ratios are compressed against RNA-seq, so gap and change in histological units are lower bounds; R is a ratio
    of two quantities of the same platform and is not affected.
Intervals: bootstrap over patients (both the independent baseline patients and the pairs are resampled).
Gene sets: activity and composition genes of the primary model and the activity modules (genes in the direction of each module).
Per patient: every score at both biopsies, in SD of the patients without NASH at baseline. Per gene: reversal class for step 54.

Usage: python 52_reversibility_model.py <repo_root> <geo_dir> <geo_series.pkl> <primary Table_D1> <activity_modules.pkl> <metadata_dir> <GSE83452_series_matrix.txt.gz> <outdir> [n_boot=500]
Output: Table_RM1_reversal_fraction.csv, Table_RM2_scores_per_patient.csv, Table_RM3_reversal_per_gene.csv.gz, Fig_reversibility.png
"""
import os, sys, pickle
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import ext_common as ec

D1 = pd.read_csv(sys.argv[4], index_col=0); MODF = pickle.load(open(sys.argv[5], 'rb')); MOD = MODF['MOD']; META, DIET, OUT = sys.argv[6:9]; NB = int(sys.argv[9]) if len(sys.argv) > 9 else 500; os.makedirs(OUT, exist_ok=True); rng = np.random.default_rng(20261204); NAMES = ec.NAMES
E = pd.read_csv(DIET, sep='\t', comment='!', index_col=0).dropna(how='all'); E.index = E.index.astype(str); mp = pd.read_csv(f'{META}/GPL16686_probe_to_ensembl.csv.gz', index_col=0).iloc[:, 0]; mp.index = mp.index.astype(str)
G = E.loc[E.index.intersection(mp.index)]; G = G.groupby(mp.reindex(G.index).values).mean(); G = G.loc[G.index.intersection(NAMES.index)]; G = G[G.mean(1) > np.quantile(G.mean(1), 0.2)]
md = pd.read_csv(f'{META}/GSE83452_samples.csv', index_col=0).loc[G.columns]; md['batch'] = pd.to_datetime(md['scan date'], errors='coerce').dt.strftime('%Y-%m'); md['num'] = md['sample name'].str.extract(r'patient (\d+)')[0]; md['base'] = md['sample name'].str.extract(r'\((\d+)\)')[0]
base = md[md.base.isna()].reset_index().set_index('num'); rows = []
for g, r in md[md.base.notna()].iterrows():
    if r.base in base.index:
        bb = base.loc[r.base]
        if bb['type of intervention'] == r['type of intervention'] and bb['gender'] == r['gender'] and bb['time'] == 'baseline' and r['time'] == 'follow-up': rows.append((bb.iloc[0], g, r['type of intervention'], bb['liver status'], r['liver status']))
PV = pd.DataFrame(rows, columns=['g0', 'g1', 'iv', 'ls0', 'ls1']); PV = PV[PV.ls0 == 'NASH']
GROUPS = {'bariatric surgery, NASH resolved': PV[(PV.iv == 'BS') & (PV.ls1 == 'no NASH')], 'diet, NASH resolved': PV[(PV.iv == 'Diet') & (PV.ls1 == 'no NASH')], 'diet, NASH persists': PV[(PV.iv == 'Diet') & (PV.ls1 == 'NASH')]}
ind = md[(md.time == 'baseline') & md['liver status'].isin(['NASH', 'no NASH']) & ~md.index.isin(set(PV.g0) | set(md.index[md.base.notna()])) & ~md.num.isin(set(md.base.dropna()))]
print('independent baseline patients:', ind['liver status'].value_counts().to_dict(), '| pairs with NASH at baseline:', {k: len(v) for k, v in GROUPS.items()}, flush=True)
LV = sorted(md.batch.dropna().unique())


def d_fit(idx):
    b = md.loc[idx]; des = pd.get_dummies(b[['type of intervention', 'batch']], drop_first=True).astype(float); des.insert(0, 'const', 1.0); des['male'] = (b.gender == 'male').astype(float).values; des['nash'] = (b['liver status'] == 'NASH').astype(float).values; des = des.loc[:, [c for c in des.columns if c == 'const' or des[c].std() > 0]]
    X = des.values; Y = G[idx].values.T; XtXi = np.linalg.pinv(X.T @ X); B = XtXi @ X.T @ Y; df = len(idx) - np.linalg.matrix_rank(X); j = list(des.columns).index('nash'); return B[j], np.sqrt(((Y - X @ B) ** 2).sum(0) / df * XtXi[j, j])


def c_fit(sub):
    dY = (G[sub.g1.values].values - G[sub.g0.values].values).T; b0, b1 = md.batch[sub.g0.values].values, md.batch[sub.g1.values].values; des = pd.DataFrame({'const': 1.0, **{lv: (b1 == lv).astype(float) - (b0 == lv).astype(float) for lv in LV[1:]}}); des = des.loc[:, [c for c in des.columns if c == 'const' or des[c].std() > 0]]
    X = des.values; XtXi = np.linalg.pinv(X.T @ X); B = XtXi @ X.T @ dY; df = max(len(sub) - np.linalg.matrix_rank(X), 1); return B[0], np.sqrt(((dY - X @ B) ** 2).sum(0) / df * XtXi[0, 0]), df


gi = pd.Series(np.arange(len(G)), index=G.index); act = D1.A_nas_robust.astype(bool); comp = D1.U_fib_robust.astype(bool)
SETS = {'activity, up with NAS': D1.index[act & (D1.A_nas_z > 0)], 'activity, down with NAS': D1.index[act & (D1.A_nas_z < 0)], 'composition, up with stage': D1.index[comp & (D1.U_fib_z > 0)], 'composition, down with stage': D1.index[comp & (D1.U_fib_z < 0)]}
for i, sg in [(1, -1), (2, 1), (3, 1), (4, -1)]: SETS[MODF['names'][i]] = [g for g in MOD[i] if g in D1.index and np.sign(D1.A_nas_z[g]) == sg]
SETS['activity, all genes'] = D1.index[act]; SETS['composition, all genes'] = D1.index[comp]; SETS = {k: gi.reindex(list(v)).dropna().astype(int).values for k, v in SETS.items()}


BETA = {k: (D1.U_fib_lfc if 'omposition' in k else D1.A_nas_lfc).reindex(G.index).values for k in SETS}; UNIT = {k: 'fibrosis stages' if 'omposition' in k else 'NAS points' for k in SETS}


def proj(v, s):
    """Size of the vector v along the disease programme of set s, in units of histology: the number of NAS points (or fibrosis
    stages) that would produce the same shift of these genes, given the per-point effects of the primary model (812 patients)."""
    ix = SETS[s]; b = BETA[s][ix]; ok = np.isfinite(b); return (v[ix][ok] * b[ok]).sum() / (b[ok] ** 2).sum()


d0, se0 = d_fit(ind.index); C0 = {k: c_fit(v) for k, v in GROUPS.items()}
# second denominator: the gap between the baseline biopsies of the group itself and the independent patients without NASH
NO = list(ind.index[ind['liver status'] == 'no NASH']); DOWN = {k: d_fit(list(v.g0.values) + NO)[0] for k, v in GROUPS.items()}; boots = {(k, s): [] for k in GROUPS for s in SETS}; bgap = {s: [] for s in SETS}
for b_ in range(NB):
    ii = np.concatenate([rng.choice(ind.index[ind['liver status'] == s_], (ind['liver status'] == s_).sum()) for s_ in ['NASH', 'no NASH']]); db, seb = d_fit(list(ii))
    for s in SETS: bgap[s].append(proj(db, s))
    for k, v in GROUPS.items():
        vb = v.iloc[rng.integers(0, len(v), len(v))]; cb = c_fit(vb)[0]; ob = d_fit(list(vb.g0.values) + list(rng.choice(NO, len(NO))))[0]   # pairs and reference patients resampled together
        for s in SETS: boots[(k, s)].append((proj(cb, s), -proj(cb, s) / bgap[s][-1], proj(ob, s), -proj(cb, s) / proj(ob, s)))
rows = []; ci = lambda v: '%.2f to %.2f' % tuple(np.nanpercentile(v, [2.5, 97.5]))
for s in SETS:
    gap = proj(d0, s); gb = np.array(bgap[s])
    for k in GROUPS:
        ch = proj(C0[k][0], s); bt = np.array(boots[(k, s)]); R = -ch / gap; lo_, hi_ = np.nanpercentile(bt[:, 1], [2.5, 97.5]); kk = -np.log(1 - R) if (0 < R < 1 and lo_ > 0 and hi_ < 1) else np.nan   # a rate only when the whole interval of R is inside the range of the exponential model
        rows.append({'gene set': s, 'genes on the array': len(SETS[s]), 'unit': UNIT[s], 'gap NASH minus no NASH at baseline (units)': round(gap, 2), 'gap, 95% interval': ci(gb), 'gap above zero in bootstrap (%)': round(100 * (gb > 0).mean()), 'group': k, 'pairs': len(GROUPS[k]),
                     'change between biopsies (units)': round(ch, 2), 'change, 95% interval': ci(bt[:, 0]), 'change below zero in bootstrap (%)': round(100 * (bt[:, 0] < 0).mean()), 'reversal fraction R = -change / gap': round(R, 2), 'R, 95% interval': ci(bt[:, 1]), 'gap of the group itself at baseline vs no NASH (units)': round(proj(DOWN[k], s), 2), 'gap of the group itself, 95% interval': ci(bt[:, 2]), 'R with the gap of the group itself': round(-ch / proj(DOWN[k], s), 2), 'R with the gap of the group itself, 95% interval': ci(bt[:, 3]) if np.nanpercentile(bt[:, 2], 2.5) > 0 else 'unbounded (the gap admits zero)', 'R, interval bounded': bool(np.nanpercentile(gb, 2.5) > 0),
                     'rate k per year (if R and its interval are within 0 to 1)': round(kk, 2) if np.isfinite(kk) else '', 'half-time in years': round(np.log(2) / kk, 2) if np.isfinite(kk) else 'not determined (R or its interval outside 0 to 1)'})
RM1 = pd.DataFrame(rows); RM1.to_csv(f'{OUT}/Table_RM1_reversal_fraction.csv', index=False); pd.set_option('display.width', 260, 'display.max_colwidth', 60, 'display.max_rows', 100)
print(RM1[['gene set', 'unit', 'gap NASH minus no NASH at baseline (units)', 'gap, 95% interval', 'group', 'pairs', 'change between biopsies (units)', 'change, 95% interval', 'reversal fraction R = -change / gap', 'R, 95% interval', 'half-time in years']].to_string(index=False), flush=True)

# ---------- per gene ----------
RG = pd.DataFrame({'gene_name': NAMES.reindex(G.index), 'd: NASH minus no NASH (independent patients)': d0, 'd se': se0}, index=G.index)
for k in GROUPS:   # P from the residual degrees of freedom of the paired fit (pairs minus intercept and batch-change terms)
    c, se, dfk = C0[k]; t = c / se; p = 2 * stats.t.sf(np.abs(t), dfk); RG[f'{k} | change'] = c; RG[f'{k} | t'] = t; RG[f'{k} | FDR'] = ec.bh(p)
ax_ = D1.A_nas_z.reindex(G.index); RG['activity gene'] = act.reindex(G.index).fillna(False).values; RG['activity z (primary model)'] = ax_.values
for k in GROUPS: RG[f'{k} | reverses the activity direction (FDR < 0.05)'] = (RG[f'{k} | FDR'] < 0.05) & (np.sign(RG[f'{k} | change']) == -np.sign(ax_.values))
RG.round(5).to_csv(f'{OUT}/Table_RM3_reversal_per_gene.csv.gz'); a = RG[RG['activity gene']]; print('activity genes on the array', len(a), '| reversed (FDR < 0.05):', {k: int(a[f'{k} | reverses the activity direction (FDR < 0.05)'].sum()) for k in GROUPS}, flush=True)

# ---------- per patient ----------
ref = ind.index[ind['liver status'] == 'no NASH']; Zr = (G.sub(G[ref].mean(1), axis=0)).div(G[ref].std(1), axis=0); up, dn = SETS['activity, up with NAS'], SETS['activity, down with NAS']; cu, cd = SETS['composition, up with stage'], SETS['composition, down with stage']
sc = pd.DataFrame({'activity': Zr.iloc[up].mean() - Zr.iloc[dn].mean(), 'composition': Zr.iloc[cu].mean() - Zr.iloc[cd].mean(), MODF['names'][3]: Zr.iloc[SETS[MODF['names'][3]]].mean(), MODF['names'][2]: Zr.iloc[SETS[MODF['names'][2]]].mean()}); sc = (sc - sc.loc[ref].mean()) / sc.loc[ref].std(); rows = []
for k, v in GROUPS.items():
    for _, r in v.iterrows(): rows.append({'group': k, 'baseline sample': r.g0, 'follow-up sample': r.g1, **{f'{c} | baseline': sc.loc[r.g0, c] for c in sc}, **{f'{c} | follow-up': sc.loc[r.g1, c] for c in sc}})
RM2 = pd.DataFrame(rows); RM2.round(3).to_csv(f'{OUT}/Table_RM2_scores_per_patient.csv', index=False)
plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7, 'legend.frameon': False, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
fig, axs = plt.subplots(2, 3, figsize=(7.2, 5.0), sharey='row', gridspec_kw={'wspace': 0.12, 'hspace': 0.45}); col = {'activity': '#DD8452', 'composition': '#4C72B0'}
for i, s in enumerate(['activity', 'composition']):
    for j, k in enumerate(GROUPS):
        a_ = axs[i, j]; d = RM2[RM2.group == k]; y0, y1 = d[f'{s} | baseline'].values, d[f'{s} | follow-up'].values
        for u, v in zip(y0, y1): a_.plot([0, 1], [u, v], color=col[s], lw=0.7, alpha=0.6, marker='o', ms=2.5)
        a_.plot([0, 1], [np.median(y0), np.median(y1)], color='black', lw=1.6); a_.axhline(0, color='0.5', lw=0.6, ls='--'); p = stats.wilcoxon(y1, y0).pvalue if len(d) >= 6 else np.nan
        a_.set_xticks([0, 1]); a_.set_xticklabels(['Baseline', 'Follow-up']); a_.set_xlim(-0.3, 1.3); a_.set_title(('%s\nn = %d, P = %.2g' % (k[0].upper() + k[1:], len(d), p)), loc='center', pad=4)
        if j == 0: a_.set_ylabel(('Activity' if s == 'activity' else 'Composition') + ' score\n(SD of patients without NASH)')
for a_, L_ in zip(axs[:, 0], 'AB'): a_.text(-0.42, 1.2, L_, transform=a_.transAxes, fontsize=11, fontweight='bold', va='bottom')
# Methods: Fig_reversibility.png
# 1. GSE83452: patients with NASH at the first biopsy and a second biopsy about one year after bariatric surgery or a dietary intervention, split by histological status at the second biopsy.
# 2. Scores: mean z of the genes up minus the genes down on the activity axis (A) and on the composition axis (B) of the primary model, z against the baseline patients without NASH who have no second biopsy.
# 3. One line per patient; the black line joins the medians; the dashed line is the level of patients without NASH; P from a Wilcoxon signed-rank test.
fig.savefig(f'{OUT}/Fig_reversibility.png', dpi=400, bbox_inches='tight'); plt.close(fig); print('DONE')
