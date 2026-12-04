"""30 — Protein-level test of the two axes and regulon activity with CollecTRI.

(1) Liver proteome, Boel et al. 2025 (Commun Med; 58 percutaneous biopsies after overnight fasting, DIA-MS; Supplementary Data 1-2):
    log2 intensity ~ sex + fibrosis stage + NAS per protein; comparison with the transcriptomic axes; per-patient protein scores.
(2) Plasma proteome of the same study (baseline samples; Supplementary Data 3), same model.
(3) Liver proteome, Niu et al. 2022 (Mol Syst Biol; Dataset EV5: 15 controls, 20 NASH, 10 cirrhosis): NASH vs control, cirrhosis vs NASH.
(4) Cell-type proteomes of the same atlas (Dataset EV1, Tab3: primary hepatocytes, LSEC, Kupffer cells, stellate cells): where the axis genes sit at protein level.
(5) Regulon activity (CollecTRI, univariate linear model) on every version of the activity axis and on the independent signatures.

Usage: python 30_proteome_and_collectri.py <uploads_dir> <results_dir> <outdir>
"""
import os, sys, glob, warnings, numpy as np, pandas as pd
from scipy import stats
warnings.filterwarnings('ignore')
UP, RES, OUT = sys.argv[1:4]
os.makedirs(OUT, exist_ok=True)
one = lambda pat: glob.glob(os.path.join(UP, pat))[0]
D1 = pd.read_csv(f'{RES}/block4/Table_D1_two_axes_meta_per_gene.csv', index_col=0); GN = D1.drop_duplicates('gene_name').set_index('gene_name')
SETS = {'activity up': set(GN.index[GN.A_nas_robust.astype(bool) & (GN.A_nas_z > 0)]), 'activity down': set(GN.index[GN.A_nas_robust.astype(bool) & (GN.A_nas_z < 0)]),
        'composition up': set(GN.index[GN.U_fib_robust.astype(bool) & (GN.U_fib_z > 0)]), 'composition down': set(GN.index[GN.U_fib_robust.astype(bool) & (GN.U_fib_z < 0)])}
pd.set_option('display.width', 250, 'display.max_columns', 40, 'display.max_rows', 200)


def bh(p):
    p = np.asarray(p, float); ok = ~np.isnan(p); q = np.full(p.shape, np.nan); o = np.argsort(p[ok]); r = p[ok][o] * ok.sum() / (np.arange(ok.sum()) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]; t = np.empty(ok.sum()); t[o] = np.minimum(r, 1); q[ok] = t; return q


def ols_na(L, design, terms):
    """Per-row OLS that tolerates missing values. L: feature x sample (log2). Returns dict term -> DataFrame(beta, t, P)."""
    Dm = design.astype(float).copy(); Dm.insert(0, 'c', 1.0); cols = list(Dm.columns); out = {t: [] for t in terms}
    for row in L.values:
        ok = ~np.isnan(row); Dv = Dm.values[ok]; y = row[ok]; df = ok.sum() - Dv.shape[1]
        if df < 10 or np.linalg.matrix_rank(Dv) < Dv.shape[1]:
            for t in terms: out[t].append((np.nan, np.nan, np.nan))
            continue
        XtXi = np.linalg.inv(Dv.T @ Dv); B = XtXi @ Dv.T @ y; s2 = ((y - Dv @ B) ** 2).sum() / df
        for t in terms:
            j = cols.index(t); tt = B[j] / np.sqrt(s2 * XtXi[j, j]); out[t].append((B[j], tt, 2 * stats.t.sf(abs(tt), df)))
    return {t: pd.DataFrame(v, index=L.index, columns=['beta', 't', 'P']) for t, v in out.items()}


def versus_axes(t, label, rows):
    """t: Series indexed by gene symbol."""
    t = t.dropna(); t = t[~t.index.duplicated()]; r_ = {'contrast': label, 'proteins with a gene on the axes': int(t.index.isin(GN.index).sum())}
    for ax in ['A_nas_z', 'U_nas_z', 'U_fib_z', 'A_fib_z']:
        z = GN[ax].reindex(t.index); o = z.notna(); rr = stats.spearmanr(t[o], z[o]); r_[f'rho with {ax}'] = round(rr[0], 3); r_[f'P {ax}'] = rr[1]
    for sn, sel in SETS.items():
        x = t[t.index.isin(sel)]
        if len(x) >= 8: r_[f'{sn}: median t (share t>0, n)'] = '%.2f (%.0f%%, %d)' % (x.median(), 100 * (x > 0).mean(), len(x)); r_[f'{sn}: P'] = stats.wilcoxon(x).pvalue
    rows.append(r_)


ROWS = []
# ---------- (1) Boel liver ----------
meta = pd.read_csv(one('*780_MOESM3_ESM.txt'), sep='\t'); P = pd.read_csv(one('*780_MOESM4_ESM.txt'), sep='\t')
ml = meta.dropna(subset=['liver_proteomics_filename']).set_index('liver_proteomics_filename'); cols = [c for c in P.columns if c in ml.index]; ml = ml.loc[cols]
ml['fib'] = ml.kleiner_fibrosis_grade.str[1:].astype(float); ml['nas'] = ml.nafld_activity_score.astype(float); ml['male'] = (ml.gender == 'Male').astype(float)
X = P[cols].apply(pd.to_numeric, errors='coerce'); X = X.where(X > 0); L = np.log2(X); L = L - L.median() + L.median().median(); L.index = P.Genes.astype(str).str.split(';').str[0]
L = L[(L.notna().mean(axis=1) >= 0.7).values]; L = L[~L.index.duplicated() & (L.index != 'nan')]
print('Boel liver: samples', len(cols), '| proteins', len(L), '| NAS', ml.nas.value_counts().sort_index().to_dict(), '| stage', ml.fib.value_counts().sort_index().to_dict(), '| corr(NAS, stage) %.2f' % np.corrcoef(ml.nas, ml.fib)[0, 1], flush=True)
R1 = ols_na(L, ml[['male', 'fib', 'nas']], ['fib', 'nas'])
BL = pd.DataFrame({'NAS_beta': R1['nas'].beta, 'NAS_t': R1['nas'].t, 'NAS_P': R1['nas'].P, 'NAS_FDR': bh(R1['nas'].P), 'fibrosis_beta': R1['fib'].beta, 'fibrosis_t': R1['fib'].t, 'fibrosis_P': R1['fib'].P, 'fibrosis_FDR': bh(R1['fib'].P)})
for c in ['A_nas_z', 'U_nas_z', 'U_fib_z', 'A_fib_z', 'A_nas_robust', 'U_fib_robust']: BL[c] = GN[c].reindex(BL.index)
BL.index.name = 'gene_name'; BL.round(5).to_csv(f'{OUT}/Table_Q1_liver_proteome_Boel_per_protein.csv')
print('  FDR<0.05: NAS', int((BL.NAS_FDR < 0.05).sum()), '| fibrosis', int((BL.fibrosis_FDR < 0.05).sum()), flush=True)
versus_axes(BL.NAS_t, 'Boel liver proteome: NAS (adjusted for stage, sex)', ROWS); versus_axes(BL.fibrosis_t, 'Boel liver proteome: fibrosis stage (adjusted for NAS, sex)', ROWS)
Z = ((L.T - L.mean(axis=1)) / L.std(axis=1)).T; f = lambda k: Z[Z.index.isin(SETS[k])].mean()
sc = pd.DataFrame({'protein_activity_score': f('activity up') - f('activity down'), 'protein_composition_score': f('composition up') - f('composition down')}); sc = (sc - sc.mean()) / sc.std()
sc = sc.join(ml[['patient_name', 'gender', 'nas', 'fib', 'saf_diagnosis', 'steatosis_score', 'hepatocellular_ballooning_score', 'lobular_inflammation_score']]); sc.index.name = 'liver_proteomics_file'; sc.round(4).to_csv(f'{OUT}/Table_Q2_liver_proteome_Boel_scores_per_patient.csv')
for a, b in [('protein_activity_score', 'nas'), ('protein_activity_score', 'fib'), ('protein_composition_score', 'fib'), ('protein_composition_score', 'nas')]:
    r = stats.spearmanr(sc[a], sc[b]); print('  %s vs %s: rho %.2f P %.2g' % (a, b, r[0], r[1]))
Dm = np.column_stack([np.ones(len(sc)), sc.nas, sc.fib])
for a in ['protein_activity_score', 'protein_composition_score']:
    XtXi = np.linalg.inv(Dm.T @ Dm); B = XtXi @ Dm.T @ sc[a].values; s2 = ((sc[a].values - Dm @ B) ** 2).sum() / (len(sc) - 3); se = np.sqrt(s2 * np.diag(XtXi)); print('  %s ~ NAS + stage: beta NAS %.2f (P %.2g), beta stage %.2f (P %.2g)' % (a, B[1], 2 * stats.t.sf(abs(B[1] / se[1]), len(sc) - 3), B[2], 2 * stats.t.sf(abs(B[2] / se[2]), len(sc) - 3)))
key = ['GCK', 'GPD1', 'PKLR', 'ENO3', 'GPAM', 'DGAT2', 'FASN', 'ACLY', 'ACACA', 'KHK', 'CES1', 'PLIN1', 'PLIN2', 'CYP7A1', 'TP53I3', 'AKR1B10', 'INHBE', 'FGF21', 'TREM2', 'IGFBP2', 'SHBG', 'APOF', 'SOCS2', 'MPC1', 'INSR', 'PPARA', 'NR1I3', 'KLF15', 'FOXO1', 'HNF4A', 'TM6SF2', 'TNFRSF10B', 'THBS2', 'COL1A1', 'LUM', 'KRT7', 'KRT19', 'EPCAM']
print(BL.reindex(key)[['NAS_t', 'NAS_P', 'fibrosis_t', 'fibrosis_P', 'A_nas_z', 'U_fib_z']].dropna(subset=['NAS_t']).round(3).to_string(), flush=True)

# ---------- (2) Boel plasma ----------
PL = pd.read_csv(one('*780_MOESM5_ESM.txt'), sep='\t', index_col=0); acc2g = dict(zip(P.ProteinAccessions.astype(str).str.split(';').str[0], P.Genes.astype(str).str.split(';').str[0]))
import openpyxl
wb = openpyxl.load_workbook(one('*MOESM3_ESM.xlsx'), read_only=True); t3 = pd.DataFrame(list(wb['Tab3'].iter_rows(values_only=True))); t3.columns = t3.iloc[0]; t3 = t3.iloc[1:]
for a, g_ in zip(t3['Protein ID'].astype(str).str.split(';').str[0], t3['Gene name'].astype(str).str.split(';').str[0]): acc2g.setdefault(a, g_)
mp = meta[meta.sample_group == 'initial_sample'].set_index('unique_identifier'); pc = [c for c in PL.columns if c in mp.index]; mp = mp.loc[pc]; mp['fib'] = mp.kleiner_fibrosis_grade.str[1:].astype(float); mp['nas'] = mp.nafld_activity_score.astype(float); mp['male'] = (mp.gender == 'Male').astype(float)
Lp = PL[pc].apply(pd.to_numeric, errors='coerce'); Lp = np.log2(Lp.where(Lp > 0)) if Lp.max().max() > 100 else Lp; Lp.index = [acc2g.get(str(a).split(';')[0], np.nan) for a in Lp.index]; Lp = Lp[Lp.index.notna() & (Lp.index != 'nan') & (Lp.index != 'None')]; Lp = Lp[(Lp.notna().mean(axis=1) >= 0.7).values]; Lp = Lp[~Lp.index.duplicated()]
print('Boel plasma: samples', len(pc), '| proteins mapped', len(Lp), flush=True)
R2 = ols_na(Lp, mp[['male', 'fib', 'nas']], ['fib', 'nas']); PLt = pd.DataFrame({'NAS_t': R2['nas'].t, 'NAS_P': R2['nas'].P, 'NAS_FDR': bh(R2['nas'].P), 'fibrosis_t': R2['fib'].t, 'fibrosis_P': R2['fib'].P, 'fibrosis_FDR': bh(R2['fib'].P)})
for c in ['A_nas_z', 'U_fib_z', 'A_nas_robust', 'U_fib_robust']: PLt[c] = GN[c].reindex(PLt.index)
PLt['liver_protein_NAS_t'] = BL.NAS_t.reindex(PLt.index); PLt.index.name = 'gene_name'; PLt.round(5).to_csv(f'{OUT}/Table_Q3_plasma_proteome_Boel_per_protein.csv')
versus_axes(PLt.NAS_t, 'Boel plasma proteome: NAS (adjusted for stage, sex)', ROWS); versus_axes(PLt.fibrosis_t, 'Boel plasma proteome: fibrosis stage (adjusted for NAS, sex)', ROWS)
print('  plasma proteins of activity-robust genes:'); print(PLt[PLt.A_nas_robust == True].sort_values('NAS_P')[['NAS_t', 'NAS_P', 'NAS_FDR', 'A_nas_z', 'liver_protein_NAS_t']].round(3).head(15).to_string(), flush=True)

# ---------- (3) Niu cohort ----------
wb7 = openpyxl.load_workbook(one('*MOESM7_ESM.xlsx'), read_only=True); t = pd.DataFrame(list(wb7['Tab3'].iter_rows(values_only=True))); grp = t.iloc[1, 2:].astype(str).values; N = t.iloc[2:, 2:].apply(pd.to_numeric, errors='coerce'); N.index = t.iloc[2:, 1].astype(str).str.split(';').str[0]; N = N[~N.index.duplicated() & (N.index != 'None') & (N.index != 'nan')]
print('Niu cohort: groups', pd.Series(grp).value_counts().to_dict(), '| proteins', len(N), flush=True)
def welch(a, b): r = stats.ttest_ind(N.loc[:, grp == a], N.loc[:, grp == b], axis=1, equal_var=False, nan_policy='omit'); return pd.Series(np.asarray(r.statistic), index=N.index), pd.Series(np.asarray(r.pvalue), index=N.index)
t1, p1 = welch('NASH', 'Control'); t2, p2 = welch('Cirrhosis', 'NASH'); NI = pd.DataFrame({'NASH_vs_control_t': t1, 'NASH_vs_control_P': p1, 'cirrhosis_vs_NASH_t': t2, 'cirrhosis_vs_NASH_P': p2})
for c in ['A_nas_z', 'U_fib_z', 'A_nas_robust', 'U_fib_robust']: NI[c] = GN[c].reindex(NI.index)
NI.index.name = 'gene_name'; NI.round(5).to_csv(f'{OUT}/Table_Q4_liver_proteome_Niu_per_protein.csv')
versus_axes(t1, 'Niu liver proteome: NASH vs control', ROWS); versus_axes(t2, 'Niu liver proteome: cirrhosis vs NASH', ROWS)
Q5 = pd.DataFrame(ROWS); Q5.to_csv(f'{OUT}/Table_Q5_proteome_contrasts_vs_axes.csv', index=False); print(Q5.T.to_string(), flush=True)

# ---------- (4) cell-type proteomes ----------
ct = t3.set_index(t3['Gene name'].astype(str).str.split(';').str[0])[['hHEP', 'hLSEC', 'hKC', 'hHSC']].apply(pd.to_numeric, errors='coerce'); ct = ct[~ct.index.duplicated() & (ct.index != 'None')]; ct = np.log10(ct.where(ct > 0)); ct = ct.dropna(how='all')
top = ct.fillna(ct.min().min() - 1).idxmax(axis=1); hep_adv = ct.hHEP.fillna(ct.min().min() - 1) - ct[['hLSEC', 'hKC', 'hHSC']].fillna(ct.min().min() - 1).max(axis=1); rows = []
allg = top[top.index.isin(GN.index)]
for sn, sel in SETS.items():
    x = top[top.index.isin(sel)]; r_ = {'gene set': sn, 'proteins in atlas': len(x)}
    for c in ['hHEP', 'hLSEC', 'hKC', 'hHSC']: r_[f'highest in {c} (%)'] = round(100 * (x == c).mean(), 1)
    a, b = int((x == 'hHEP').sum()), int((allg == 'hHEP').sum()); o, p = stats.fisher_exact([[a, len(x) - a], [b - a, len(allg) - len(x) - (b - a)]]); r_['hepatocyte-highest: odds ratio vs other axis genes'] = round(o, 2); r_['P'] = p
    r_['median log10 hepatocyte / max other'] = round(float(hep_adv[hep_adv.index.isin(sel)].median()), 2); rows.append(r_)
rows.append({'gene set': 'all genes on the axes', 'proteins in atlas': len(allg), **{f'highest in {c} (%)': round(100 * (allg == c).mean(), 1) for c in ['hHEP', 'hLSEC', 'hKC', 'hHSC']}, 'median log10 hepatocyte / max other': round(float(hep_adv[hep_adv.index.isin(GN.index)].median()), 2)})
Q6 = pd.DataFrame(rows); Q6.to_csv(f'{OUT}/Table_Q6_axis_genes_in_cell_type_proteomes.csv', index=False); print(Q6.to_string(index=False), flush=True)

# ---------- (5) CollecTRI ----------
REG = pd.read_csv(one('*CollecTRI_regulons.csv'), usecols=['source', 'target', 'weight']); REG.columns = ['tf', 'target', 'mor']
S2 = pd.read_csv(f'{RES}/block8/Table_S2_two_axes_sensitivity_per_gene.csv', index_col=0); F3 = pd.read_csv(f'{RES}/block6/Table_F3_longitudinal_GSE193066_per_gene.csv', index_col=0); F1 = pd.read_csv(f'{RES}/block6/Table_F1_tesamorelin_vs_placebo_per_gene.csv', index_col=0)
H1 = pd.read_csv(f'{RES}/block7/Table_H1_control_signatures_per_gene.csv', index_col=0); C2 = pd.read_csv(f'{RES}/block9/Table_C2_H3K27ac_per_gene.csv', index_col=0); B1 = pd.read_csv(f'{RES}/block11/Table_B1_GSE83452_per_gene.csv', index_col=0)
sym = lambda s: pd.Series(s.values, index=D1.gene_name.reindex(s.index).values).dropna().pipe(lambda x: x[~x.index.duplicated() & x.index.notna()])
SIG = {'activity: primary': sym(D1.A_nas_z), 'activity: reference fractions': sym(S2.R_nas_z), 'activity: patients only': sym(S2.Ap_nas_z), 'activity: + surgery score': sym(S2.S_nas_z), 'longitudinal dNAS': sym(F3.dNAS_z),
       'promoter H3K27ac vs NAS': sym(C2.promoter_nas_t), 'liver protein vs NAS': BL.NAS_t.dropna(), 'NASH vs no NASH (GSE83452)': sym(B1['NASH vs no NASH, baseline | t']), 'diet follow-up vs baseline': sym(B1['follow-up vs baseline, diet | t']),
       'tesamorelin vs placebo': sym(F1.z_comp_adj), 'surgery + dexamethasone': sym(H1.surgery_DEX_stat), 'fibrosis: unadjusted': sym(D1.U_fib_z), 'fibrosis: adjusted': sym(D1.A_fib_z), 'promoter H3K27ac vs fibrosis': sym(C2.promoter_fib_t)}
TF = {}
for nm, s in SIG.items():
    out = {}
    for tf, d in REG.groupby('tf'):
        d = d[d.target.isin(s.index)].drop_duplicates('target')
        if len(d) < 10: continue
        x = pd.Series(0.0, index=s.index); x[d.target.values] = d.mor.values; r = np.corrcoef(x.values, s.values)[0, 1]; out[tf] = r * np.sqrt((len(s) - 2) / (1 - r ** 2))
    TF[nm] = pd.Series(out)
TF = pd.DataFrame(TF); TF['n_targets'] = REG[REG.target.isin(GN.index)].groupby('tf').target.nunique(); act = list(SIG)[:4]
TF['primary_q'] = bh(2 * stats.norm.sf(TF[act[0]].abs())); sg = np.sign(TF[act[0]])
TF['same sign, 4 activity models'] = (np.sign(TF[act]).nunique(axis=1) == 1) & TF[act].notna().all(axis=1); TF['min |t|, 4 activity models'] = TF[act].abs().min(axis=1)
for c in ['longitudinal dNAS', 'promoter H3K27ac vs NAS', 'liver protein vs NAS', 'NASH vs no NASH (GSE83452)']: TF['agrees: ' + c] = np.sign(TF[c]) == sg
TF['reversed by diet'] = np.sign(TF['diet follow-up vs baseline']) == -sg
TF['independent supports (of 4)'] = TF[[c for c in TF.columns if c.startswith('agrees: ')]].sum(axis=1)
TF['consistent'] = TF['same sign, 4 activity models'] & (TF['min |t|, 4 activity models'] > 2) & (TF.primary_q < 0.05) & TF['agrees: longitudinal dNAS'] & TF['agrees: promoter H3K27ac vs NAS']
TF['expression of the factor: A_nas_z'] = GN.A_nas_z.reindex(TF.index); TF = TF.sort_values(act[0], ascending=False); TF.round(3).to_csv(f'{OUT}/Table_Q7_CollecTRI_regulon_activity.csv')
show = act + ['longitudinal dNAS', 'promoter H3K27ac vs NAS', 'liver protein vs NAS', 'NASH vs no NASH (GSE83452)', 'diet follow-up vs baseline', 'tesamorelin vs placebo', 'surgery + dexamethasone', 'fibrosis: unadjusted', 'n_targets', 'primary_q', 'independent supports (of 4)', 'expression of the factor: A_nas_z']
T2 = TF[show].copy(); T2.columns = ['A', 'R', 'Ap', 'S', 'longit', 'H3K27ac', 'protein', 'NASH83452', 'diet', 'tesa', 'surgDEX', 'fibU', 'n', 'q', 'support', 'TF_expr']
print('regulons tested', len(TF), '| consistent', int(TF.consistent.sum())); print(T2[TF.consistent].round(2).to_string(), flush=True)
print('selected regulons'); print(T2.reindex(['SREBF1', 'SREBF2', 'MLXIPL', 'NR1H3', 'NR1H4', 'PPARA', 'PPARG', 'PPARGC1A', 'NR1I3', 'NR1I2', 'HNF4A', 'HNF1A', 'FOXA1', 'FOXA2', 'FOXO1', 'FOXO3', 'KLF15', 'NR3C1', 'CEBPA', 'CEBPB', 'CREB1', 'STAT5B', 'STAT3', 'THRB', 'ESR1', 'AR', 'XBP1', 'ATF4', 'ATF6', 'NFE2L2', 'TP53', 'HIF1A', 'MYC', 'E2F4', 'E2F1', 'TEAD1', 'YAP1', 'SMAD3', 'NFKB1', 'JUN', 'FOS']).round(2).to_string(), flush=True)
print('DONE', flush=True)
