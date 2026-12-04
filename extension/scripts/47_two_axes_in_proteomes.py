"""47 — The two-axis analysis repeated at protein level: liver and plasma proteomes.

Same design as the transcriptomic primary model (step 44), with a limma-style moderated linear model on log2 intensities:
    U   protein ~ covariates + fibrosis stage + NAS
    A   protein ~ covariates + composition scores (mean z of the marker proteins of each cell type) + fibrosis stage + NAS
Marker proteins are fitted but not tested.
    (1) Liver, ATLAS (Boel et al. 2025; 58 biopsies, DIA-MS): covariate sex.
    (2) Liver, Niu et al. 2022 (15 controls, 20 NASH, 10 cirrhosis; Dataset EV5): NASH vs control and cirrhosis vs NASH,
        with and without the composition scores. Independent cohort with cirrhosis.
    (3) Plasma, ATLAS (first-visit samples with histology): covariates sex, age, BMI and plasma batch; no composition model.
        In the patients with a liver proteome, plasma proteins against the composition and activity scores of the liver tissue.
    (4) Agreement with the transcriptomic axes of the primary model: rank correlation of protein t with RNA z, and direction of the
        robust RNA gene sets at protein level.

Usage: python 47_two_axes_in_proteomes.py <uploads_dir> <repo_root (for scripts/common.py)> <primary Table_D1_two_axes_meta_per_gene.csv> <outdir>
Output: Table_N1_counts.csv, Table_N2_liver_ATLAS_per_protein.csv, Table_N3_liver_Niu_per_protein.csv, Table_N4_plasma_ATLAS_per_protein.csv,
        Table_N5_agreement_with_RNA_axes.csv, Table_N6_plasma_vs_liver_tissue_scores.csv, Table_N7_composition_scores_per_patient.csv, Fig_two_axes_proteome.png
"""
import os, sys, glob, re, warnings
import numpy as np, pandas as pd
from scipy import stats, special
import openpyxl
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
warnings.filterwarnings('ignore')

UP, ROOT, D1, OUT = sys.argv[1:5]; os.makedirs(OUT, exist_ok=True); sys.path.insert(0, os.path.join(ROOT, 'scripts'))
from common import MARKERS  # noqa: E402
one = lambda pat: glob.glob(os.path.join(UP, pat))[0]
G = pd.read_csv(D1, index_col=0).drop_duplicates('gene_name').set_index('gene_name')
CT = {'Hepatocito': 'hepatocyte', 'HSC': 'stellate', 'Colangiocito': 'cholangiocyte', 'Macrofago': 'macrophage', 'Linfocito': 'lymphocyte', 'Endotelio': 'endothelium'}


def bh(p):
    p = np.asarray(p, float); ok = ~np.isnan(p); q = np.full(p.shape, np.nan); o = np.argsort(p[ok]); r = p[ok][o] * ok.sum() / (np.arange(ok.sum()) + 1); r = np.minimum.accumulate(r[::-1])[::-1]; t = np.empty(ok.sum()); t[o] = np.minimum(r, 1); q[ok] = t; return q


def trigamma_inv(x):
    y = 0.5 + 1 / x
    for _ in range(50):
        d = special.polygamma(1, y) * (1 - special.polygamma(1, y) / x) / special.polygamma(2, y); y += d
        if abs(d / y) < 1e-8: break
    return y


def moderated(L, design, want):
    """Per-protein linear model with missing values, then empirical-Bayes moderation of the residual variance (limma, unequal df)."""
    Dv = design.values.astype(float); cols = list(design.columns); res = {w: [] for w in want}; s2, df = [], []
    for y in L.values:
        ok = ~np.isnan(y); A = Dv[ok]; d = ok.sum() - np.linalg.matrix_rank(A)
        if d < 3: s2.append(np.nan); df.append(np.nan); [res[w].append((np.nan, np.nan)) for w in want]; continue
        XtXi = np.linalg.pinv(A.T @ A); b = XtXi @ A.T @ y[ok]; s2.append(((y[ok] - A @ b) ** 2).sum() / d); df.append(d); [res[w].append((b[cols.index(w)], XtXi[cols.index(w), cols.index(w)])) for w in want]
    s2, df = np.array(s2), np.array(df); ok = np.isfinite(s2) & (s2 > 0); e = np.log(s2[ok]) - special.digamma(df[ok] / 2) + np.log(df[ok] / 2); ev = e.var(ddof=1) - special.polygamma(1, df[ok] / 2).mean()
    if ev > 0: d0 = 2 * trigamma_inv(ev); s02 = np.exp(e.mean() + special.digamma(d0 / 2) - np.log(d0 / 2))
    else: d0, s02 = 1e6, np.exp(e.mean())
    sp = (d0 * s02 + df * s2) / (d0 + df); out = {}
    for w in want:
        b = np.array([r[0] for r in res[w]]); v = np.array([r[1] for r in res[w]]); t = b / np.sqrt(sp * v); p = 2 * stats.t.sf(np.abs(t), d0 + df); out[w] = pd.DataFrame({'beta': b, 't': t, 'P': p}, index=L.index)
    return out


def markers(index):
    names = pd.Series(index.astype(str), index=index); return {CT[k]: index[names.str.match(p).values] for k, p in MARKERS.items()}


def comp_scores(L, min_markers=3):
    Z = ((L.T - L.mean(axis=1)) / L.std(axis=1)).T; mk = markers(L.index); S = pd.DataFrame({k: Z.loc[v].mean() for k, v in mk.items() if len(v) >= min_markers}); return S, mk, set().union(*[set(v) for v in mk.values()])


def tidy(fits, tested, prefix):
    T = pd.DataFrame(index=tested)
    for k, f in fits.items():
        f = f.loc[tested]; T[f'{prefix}{k} | beta'] = f.beta; T[f'{prefix}{k} | t'] = f.t; T[f'{prefix}{k} | P'] = f.P; T[f'{prefix}{k} | FDR'] = bh(f.P)
    return T


COUNTS, AGREE = [], []
def count(cohort, contrast, T, col, n):
    q, t = T[col + ' | FDR'], T[col + ' | t']; COUNTS.append({'data set': cohort, 'n': n, 'contrast': contrast, 'proteins tested': int(q.notna().sum()), 'FDR < 0.05': int((q < 0.05).sum()), 'up': int(((q < 0.05) & (t > 0)).sum()), 'down': int(((q < 0.05) & (t < 0)).sum()), 'nominal P < 0.01': int((T[col + ' | P'] < 0.01).sum())})


def agree(cohort, contrast, t, axis):
    z = G[axis + '_z']; k = t.dropna().index.intersection(z.dropna().index); rho, p = stats.spearmanr(t[k], z[k]); rob = G.index[G[axis + '_robust'].astype(bool)].intersection(k); same = int((np.sign(t[rob]) == np.sign(z[rob])).sum())
    AGREE.append({'data set': cohort, 'protein contrast': contrast, 'RNA axis (primary model)': {'U_fib': 'fibrosis, not adjusted (composition)', 'A_nas': 'NAS, composition-adjusted (activity)', 'U_nas': 'NAS, not adjusted', 'A_fib': 'fibrosis, composition-adjusted'}[axis], 'proteins with RNA estimate': len(k),
                  'Spearman rho (protein t, RNA z)': round(rho, 3), 'P': p, 'robust RNA genes detected as protein': len(rob), 'same direction (%)': round(100 * same / max(len(rob), 1), 1), 'sign test P': stats.binomtest(same, len(rob)).pvalue if len(rob) else np.nan})


# ---------- (1) liver, ATLAS ----------
meta = pd.read_csv(one('*780_MOESM3_ESM.txt'), sep='\t'); P = pd.read_csv(one('*780_MOESM4_ESM.txt'), sep='\t')
ml = meta.dropna(subset=['liver_proteomics_filename']).set_index('liver_proteomics_filename'); cols = [c for c in P.columns if c in ml.index]; ml = ml.loc[cols]; ml['fib'] = ml.kleiner_fibrosis_grade.str[1:].astype(float); ml['nas'] = ml.nafld_activity_score.astype(float); ml['male'] = (ml.gender == 'Male').astype(float)
X = P[cols].apply(pd.to_numeric, errors='coerce'); X = X.where(X > 0); L = np.log2(X); L = L - L.median() + L.median().median(); L.index = P.Genes.astype(str).str.split(';').str[0]; L = L[(L.notna().mean(axis=1) >= 0.7).values]; L = L[~L.index.duplicated() & (L.index != 'nan')]
S, mk, mset = comp_scores(L); tested = L.index.difference(list(mset)); print('ATLAS liver: samples', len(cols), '| proteins', len(L), '| marker proteins per cell type', {k: len(v) for k, v in mk.items()}, '| stage', ml.fib.value_counts().sort_index().to_dict(), flush=True)
base = pd.DataFrame({'const': 1.0, 'male': ml.male.values, 'fib': ml.fib.values, 'nas': ml.nas.values}, index=cols); fU = moderated(L, base, ['fib', 'nas']); dA = base.copy()
for c in S: dA[c] = S[c].values
fA = moderated(L, dA[['const', 'male'] + list(S.columns) + ['fib', 'nas']], ['fib', 'nas'])
N2 = pd.concat([tidy({'fibrosis stage': fU['fib'], 'NAS': fU['nas']}, tested, 'not adjusted: '), tidy({'fibrosis stage': fA['fib'], 'NAS': fA['nas']}, tested, 'composition-adjusted: ')], axis=1)
for a in ['U_fib', 'A_nas']: N2[f'RNA {a} z'] = G[a + '_z'].reindex(N2.index); N2[f'RNA {a} robust'] = G[a + '_robust'].reindex(N2.index)
N2.index.name = 'gene_name'; N2.round(5).to_csv(f'{OUT}/Table_N2_liver_ATLAS_per_protein.csv')
for lab, col in [('fibrosis stage, not adjusted', 'not adjusted: fibrosis stage'), ('NAS, not adjusted', 'not adjusted: NAS'), ('fibrosis stage, composition-adjusted', 'composition-adjusted: fibrosis stage'), ('NAS, composition-adjusted', 'composition-adjusted: NAS')]: count('liver, ATLAS', lab, N2, col, len(cols))
for col, ax in [('not adjusted: fibrosis stage', 'U_fib'), ('composition-adjusted: fibrosis stage', 'A_fib'), ('not adjusted: NAS', 'U_nas'), ('composition-adjusted: NAS', 'A_nas')]: agree('liver, ATLAS', col, N2[col + ' | t'], ax)
kept = N2.index[N2['not adjusted: fibrosis stage | P'] < 0.01]; print('ATLAS liver: proteins with stage P < 0.01 not adjusted %d; of these still P < 0.01 after adjustment %d' % (len(kept), int((N2.loc[kept, 'composition-adjusted: fibrosis stage | P'] < 0.01).sum())), flush=True)
SC = S.copy(); SC.index = ml.patient_name.values; SC['fibrosis stage'] = ml.fib.values; SC['NAS'] = ml.nas.values; SC['cohort'] = 'ATLAS'
rows = [{'data set': 'liver, ATLAS', 'composition score': c, 'marker proteins': len(mk[c]), 'rho with stage': '%.2f (P %.2g)' % stats.spearmanr(S[c], ml.fib), 'rho with NAS': '%.2f (P %.2g)' % stats.spearmanr(S[c], ml.nas)} for c in S]

# ---------- (2) liver, Niu ----------
wb7 = openpyxl.load_workbook(one('*MOESM7_ESM.xlsx'), read_only=True); t = pd.DataFrame(list(wb7['Tab3'].iter_rows(values_only=True))); grp = pd.Series(t.iloc[1, 2:].astype(str).values); N = t.iloc[2:, 2:].apply(pd.to_numeric, errors='coerce'); N.columns = range(N.shape[1])
N.index = t.iloc[2:, 1].astype(str).str.split(';').str[0]; N = N[~N.index.duplicated() & (N.index != 'None') & (N.index != 'nan')]; N = N.where(N > 0); N = np.log2(N) if np.nanmax(N.values) > 100 else N; N = N[(N.notna().mean(axis=1) >= 0.7).values]
Sn, mkn, msetn = comp_scores(N); testedn = N.index.difference(list(msetn)); print('Niu liver: groups', grp.value_counts().to_dict(), '| proteins', len(N), '| marker proteins', {k: len(v) for k, v in mkn.items()}, flush=True); N3 = []
for a, b, lab in [('NASH', 'Control', 'NASH vs control'), ('Cirrhosis', 'NASH', 'cirrhosis vs NASH')]:
    s = grp.index[grp.isin([a, b])]; d = pd.DataFrame({'const': 1.0, 'grp': (grp[s] == a).astype(float).values}, index=s); f0 = moderated(N[s], d, ['grp']); d2 = d.copy()
    for c in Sn: d2[c] = Sn.loc[s, c].values
    f1 = moderated(N[s], d2[['const'] + list(Sn.columns) + ['grp']], ['grp']); T = pd.concat([tidy({lab: f0['grp']}, testedn, 'not adjusted: '), tidy({lab: f1['grp']}, testedn, 'composition-adjusted: ')], axis=1); N3.append(T)
    count('liver, Niu', lab + ', not adjusted', T, 'not adjusted: ' + lab, len(s)); count('liver, Niu', lab + ', composition-adjusted', T, 'composition-adjusted: ' + lab, len(s))
    ax = ('U_nas', 'A_nas') if a == 'NASH' else ('U_fib', 'A_fib'); agree('liver, Niu', 'not adjusted: ' + lab, T[f'not adjusted: {lab} | t'], ax[0]); agree('liver, Niu', 'composition-adjusted: ' + lab, T[f'composition-adjusted: {lab} | t'], ax[1])
    if a == 'NASH': agree('liver, Niu', 'not adjusted: ' + lab, T[f'not adjusted: {lab} | t'], 'A_nas')
    for c in Sn: rows.append({'data set': 'liver, Niu', 'composition score': c, 'marker proteins': len(mkn[c]), 'contrast': lab, 'difference between groups (SD)': round((Sn.loc[s, c][grp[s] == a].mean() - Sn.loc[s, c][grp[s] == b].mean()) / Sn.loc[s, c].std(), 2), 'Mann-Whitney P': stats.mannwhitneyu(Sn.loc[s, c][grp[s] == a], Sn.loc[s, c][grp[s] == b]).pvalue})
N3 = pd.concat(N3, axis=1); N3.index.name = 'gene_name'; N3.round(5).to_csv(f'{OUT}/Table_N3_liver_Niu_per_protein.csv'); Sn2 = Sn.copy(); Sn2['group'] = grp.values; Sn2['cohort'] = 'Niu'
pd.concat([SC, Sn2]).round(4).to_csv(f'{OUT}/Table_N7_composition_scores_per_patient.csv'); pd.DataFrame(rows).to_csv(f'{OUT}/Table_N7b_composition_scores_vs_histology.csv', index=False)

# ---------- (3) plasma, ATLAS ----------
PL = pd.read_csv(one('*780_MOESM5_ESM.txt'), sep='\t', index_col=0).apply(pd.to_numeric, errors='coerce'); acc2g = dict(zip(P.ProteinAccessions.astype(str).str.split(';').str[0], P.Genes.astype(str).str.split(';').str[0]))
t3 = pd.DataFrame(list(openpyxl.load_workbook(one('*BFMSB*MOESM3_ESM.xlsx'), read_only=True)['Tab3'].iter_rows(values_only=True))); t3.columns = t3.iloc[0]; t3 = t3.iloc[1:]
for a, g_ in zip(t3['Protein ID'].astype(str).str.split(';').str[0], t3['Gene name'].astype(str).str.split(';').str[0]): acc2g.setdefault(a, g_)
mp = meta[meta.sample_group == 'initial_sample'].set_index('unique_identifier'); pc = [c for c in PL.columns if c in mp.index]; mp = mp.loc[pc]; mp['fib'] = mp.kleiner_fibrosis_grade.str[1:].astype(float); mp['nas'] = mp.nafld_activity_score.astype(float)
Lp = PL[pc]; Lp.index = [acc2g.get(str(a).split(';')[0], np.nan) for a in Lp.index]; Lp = Lp[Lp.index.notna() & ~Lp.index.isin(['nan', 'None'])]; Lp = Lp[(Lp.notna().mean(axis=1) >= 0.7).values]; Lp = Lp[~Lp.index.duplicated()]
dp = pd.DataFrame({'const': 1.0, 'male': (mp.gender == 'Male').astype(float), 'age': mp.age.astype(float), 'bmi': mp.bmi.astype(float).fillna(mp.bmi.astype(float).median())}); dp = dp.join(pd.get_dummies(mp.plasma_batch_effects.fillna('none'), drop_first=True).astype(float)); dp['fib'] = mp.fib; dp['nas'] = mp.nas
fp = moderated(Lp, dp, ['fib', 'nas']); N4 = tidy({'fibrosis stage': fp['fib'], 'NAS': fp['nas']}, Lp.index, 'plasma: '); print('ATLAS plasma: samples', len(pc), '| proteins', len(Lp), flush=True)
for c in ['not adjusted: fibrosis stage | t', 'not adjusted: NAS | t', 'composition-adjusted: NAS | t']: N4['liver protein, ' + c] = N2[c].reindex(N4.index)
for a in ['U_fib', 'A_nas']: N4[f'liver RNA {a} z'] = G[a + '_z'].reindex(N4.index); N4[f'liver RNA {a} robust'] = G[a + '_robust'].reindex(N4.index)
count('plasma, ATLAS', 'fibrosis stage (NAS in the model)', N4, 'plasma: fibrosis stage', len(pc)); count('plasma, ATLAS', 'NAS (stage in the model)', N4, 'plasma: NAS', len(pc))
agree('plasma, ATLAS', 'fibrosis stage', N4['plasma: fibrosis stage | t'], 'U_fib'); agree('plasma, ATLAS', 'NAS', N4['plasma: NAS | t'], 'A_nas')
# plasma against the scores of the liver tissue (patients with both)
tissue = pd.DataFrame({'liver composition (stellate minus hepatocyte markers)': (S.get('stellate', 0) - S.get('hepatocyte', 0)).values}, index=ml.patient_name.values)
actp = N2.index[N2['RNA A_nas robust'].fillna(False).astype(bool)]; Zl = ((L.T - L.mean(axis=1)) / L.std(axis=1)).T; sg = np.sign(G.A_nas_z.reindex(actp)); tissue['liver activity (RNA activity set at protein level)'] = (Zl.loc[actp].mul(sg, axis=0)).mean().values
both = [c for c in pc if mp.loc[c, 'patient_name'] in tissue.index]; rows = []
for sc_ in tissue.columns:
    x = tissue.loc[mp.loc[both, 'patient_name'], sc_].values; r_ = Lp[both].apply(lambda y: pd.Series(stats.spearmanr(x[~np.isnan(y.values)], y.values[~np.isnan(y.values)])) if (~np.isnan(y.values)).sum() >= 20 else pd.Series([np.nan, np.nan]), axis=1); r_.columns = ['rho', 'P']
    N4[f'plasma vs {sc_} | rho'] = r_.rho; N4[f'plasma vs {sc_} | P'] = r_.P; N4[f'plasma vs {sc_} | FDR'] = bh(r_.P.values); top = r_.dropna().sort_values('P').head(12)
    rows.append({'liver tissue score': sc_, 'patients with liver and plasma': len(both), 'plasma proteins tested': int(r_.rho.notna().sum()), 'FDR < 0.05': int((N4[f'plasma vs {sc_} | FDR'] < 0.05).sum()), 'strongest plasma proteins (rho)': '; '.join(f'{g} ({v:.2f})' for g, v in top.rho.items())})
N4.index.name = 'gene_name'; N4.round(5).to_csv(f'{OUT}/Table_N4_plasma_ATLAS_per_protein.csv'); N6 = pd.DataFrame(rows); N6.to_csv(f'{OUT}/Table_N6_plasma_vs_liver_tissue_scores.csv', index=False)

N1 = pd.DataFrame(COUNTS); N1.to_csv(f'{OUT}/Table_N1_counts.csv', index=False); N5 = pd.DataFrame(AGREE); N5.to_csv(f'{OUT}/Table_N5_agreement_with_RNA_axes.csv', index=False)
pd.set_option('display.width', 260, 'display.max_colwidth', 110, 'display.max_rows', 100); print(N1.to_string(index=False)); print(N5.to_string(index=False)); print(pd.DataFrame(pd.read_csv(f'{OUT}/Table_N7b_composition_scores_vs_histology.csv')).to_string(index=False)); print(N6.T.to_string())
for lab, col in [('plasma, stage', 'plasma: fibrosis stage'), ('plasma, NAS', 'plasma: NAS')]: print(lab, '| top:', '; '.join(f"{g} ({r[col + ' | t']:.1f}, FDR {r[col + ' | FDR']:.2g})" for g, r in N4.sort_values(col + ' | P').head(12).iterrows()))
for lab, col in [('liver ATLAS, stage adjusted', 'composition-adjusted: fibrosis stage'), ('liver ATLAS, NAS adjusted', 'composition-adjusted: NAS')]: print(lab, '| top:', '; '.join(f"{g} ({r[col + ' | t']:.1f}, FDR {r[col + ' | FDR']:.2g})" for g, r in N2.sort_values(col + ' | P').head(14).iterrows()))

# ---------- figure ----------
plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7, 'legend.frameon': False, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
fig, axs = plt.subplots(2, 2, figsize=(7.2, 6.2), gridspec_kw={'wspace': 0.45, 'hspace': 0.5}); ax = axs.ravel()
def scatter(a_, x, y, xl, yl, color):
    k = x.dropna().index.intersection(y.dropna().index); x, y = x[k], y[k]; a_.scatter(x, y, s=3, color=color, alpha=0.35, linewidths=0, rasterized=True); b1, b0 = np.polyfit(x, y, 1); xx = np.array([x.min(), x.max()]); a_.plot(xx, b0 + b1 * xx, color='black', lw=1)
    rho, p = stats.spearmanr(x, y); a_.text(0.03, 0.97, 'ρ = %.2f\nP = %.1e\nn = %d proteins' % (rho, p, len(k)), transform=a_.transAxes, va='top', fontsize=7); a_.axhline(0, color='0.7', lw=0.5); a_.axvline(0, color='0.7', lw=0.5); a_.set_xlabel(xl); a_.set_ylabel(yl)
scatter(ax[0], G.U_fib_z.reindex(N2.index), N2['not adjusted: fibrosis stage | t'], 'RNA, fibrosis stage (meta-analysis z)', 'Liver protein, fibrosis stage (t)', '#4C72B0')
scatter(ax[1], G.A_nas_z.reindex(N2.index), N2['composition-adjusted: NAS | t'], 'RNA, NAS, composition-adjusted (z)', 'Liver protein, NAS, adjusted (t)', '#DD8452')
sets = [('ATLAS\nstage', 'not adjusted: fibrosis stage', 'composition-adjusted: fibrosis stage', N2), ('ATLAS\nNAS', 'not adjusted: NAS', 'composition-adjusted: NAS', N2), ('Niu\ncirrhosis\nvs NASH', 'not adjusted: cirrhosis vs NASH', 'composition-adjusted: cirrhosis vs NASH', N3), ('Niu\nNASH\nvs control', 'not adjusted: NASH vs control', 'composition-adjusted: NASH vs control', N3)]
u = [int((T[a + ' | P'] < 0.01).sum()) for _, a, b, T in sets]; ad = [int((T[b + ' | P'] < 0.01).sum()) for _, a, b, T in sets]; xs = np.arange(len(sets)); ax[2].bar(xs - 0.19, u, 0.38, color='0.6', label='Not adjusted'); ax[2].bar(xs + 0.19, ad, 0.38, color='#55A868', label='Composition-adjusted')
for x_, a_, b_ in zip(xs, u, ad): ax[2].text(x_ - 0.19, a_, str(a_), ha='center', va='bottom', fontsize=7); ax[2].text(x_ + 0.19, b_, str(b_), ha='center', va='bottom', fontsize=7)
ax[2].set_xticks(xs); ax[2].set_xticklabels([s_[0] for s_ in sets]); ax[2].set_ylabel('Liver proteins with P < 0.01'); ax[2].set_ylim(0, max(u + ad) * 1.45); ax[2].legend(loc='upper left', bbox_to_anchor=(0.0, 1.0))
scatter(ax[3], N2['not adjusted: fibrosis stage | t'].reindex(N4.index), N4['plasma: fibrosis stage | t'], 'Liver protein, fibrosis stage (t)', 'Plasma protein, fibrosis stage (t)', '#8172B2')
for a_, L_ in zip(ax, 'ABCD'): a_.text(-0.24, 1.06, L_, transform=a_.transAxes, fontsize=11, fontweight='bold', va='bottom')
# Methods: Fig_two_axes_proteome.png
# 1. Liver proteomes of ATLAS (58 biopsies) and Niu et al. (45 livers) and the plasma proteome of ATLAS; proteins quantified in at least 70 % of samples.
# 2. Moderated linear model per protein on log2 intensity: stage and NAS together (ATLAS), group contrasts (Niu), with and without composition scores from marker proteins.
# 3. A and B compare the protein t statistic with the z of the transcriptomic meta-analysis of the primary model; the line is a least-squares fit.
# 4. C counts liver proteins with P < 0.01 before and after the composition scores enter the model; marker proteins are not counted.
# 5. D compares the t statistic for stage of the same protein in liver and in plasma.
fig.savefig(f'{OUT}/Fig_two_axes_proteome.png', dpi=400, bbox_inches='tight'); plt.close(fig); print('DONE')
