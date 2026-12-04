"""24 — Cross-check of the two transcriptomic axes against circulating proteomics.

(1) GSE251855: serum SomaScan 1.3k, 57 patients with biopsy within 3 months, MASH (37) vs MASLD without MASH (20).
    Moderated t-statistics (limma-style empirical Bayes) on log2 RFU:  protein ~ MASH + sex.
    Protein effects are compared with the gene-level activity and fibrosis axes (step 21).
(2) Semaglutide-responsive serum proteins (Table 1 of Nat Med 2025, doi 10.1038/s41591-025-03799-0; direction with semaglutide 0.4 mg vs placebo)
    and plasma proteins highlighted by Govaere et al. (Nat Metab 2023, doi 10.1038/s42255-023-00775-1): position of their genes on the two axes.

Usage: python 24_proteomics_crosscheck.py <GSE251855.xlsx> <geo_b7.pkl> <Table_D1.csv> <ref_dir> <outdir>
"""
import os, sys, pickle, warnings, numpy as np, pandas as pd
from scipy import stats, special
warnings.filterwarnings('ignore')
XLS, B7F, D1F, REF, OUT = sys.argv[1:6]
os.makedirs(OUT, exist_ok=True)
D1 = pd.read_csv(D1F, index_col=0); G = D1.drop_duplicates('gene_name').set_index('gene_name')
AX = ['U_nas_z', 'A_nas_z', 'U_fib_z', 'A_fib_z']

# hepatocyte-enriched genes from the single-cell reference (GSE115469)
ct = pd.read_csv(f'{REF}/GSE115469_CellClusterType.txt.gz', sep='\t').set_index('CellName'); R = pd.read_pickle(f'{REF}/macparland.pkl'); R = R.loc[:, R.columns.intersection(ct.index)]
lin = 2 ** R - 1; lin = lin / lin.sum() * 1e4; hep = ct.CellType.reindex(R.columns).str.startswith('Hepatocyte').values
other = ct.CellType.reindex(R.columns).str.replace(r'_\d+$', '', regex=True)[~hep]
mh = lin.loc[:, hep].mean(axis=1); mo = lin.loc[:, ~hep].T.groupby(other.values).mean().max()
HEP = set(mh.index[(mh > 0.5) & (mh >= 2 * mo)]); print('hepatocyte-enriched genes in reference', len(HEP), flush=True)

# ---------- (1) GSE251855 ----------
t = pd.read_excel(XLS, header=None); hdr = t.iloc[0].tolist(); t = t.iloc[1:]; t.columns = hdr
ann = t[['SomaId', 'TargetFullName', 'Target', 'UniProt', 'EntrezGeneSymbol']].set_index('SomaId'); X = t.set_index('SomaId').drop(columns=['TargetFullName', 'Target', 'UniProt', 'EntrezGeneID', 'EntrezGeneSymbol']).apply(pd.to_numeric, errors='coerce')
X = X.loc[:, X.notna().mean() > 0.9]; samples = [c for c in X.columns if isinstance(c, str) and ('MASH' in c or 'MASLD' in c)]; X = X[samples].dropna(); L = np.log2(X)
grp = np.array([1.0 if '_MASH_' in c else 0.0 for c in samples]); sex = np.array([1.0 if c.endswith('_Male') else 0.0 for c in samples])
print('GSE251855 proteins', len(L), '| MASH', int(grp.sum()), 'MASLD', int((1 - grp).sum()), '| male', int(sex.sum()), flush=True)
Dm = np.column_stack([np.ones(len(grp)), grp, sex]); XtXi = np.linalg.inv(Dm.T @ Dm); Bc = XtXi @ Dm.T @ L.values.T; res = L.values.T - Dm @ Bc; df = len(grp) - 3; s2 = (res ** 2).sum(0) / df


def trigamma_inv(x):
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = special.polygamma(1, y); d = tri * (1 - tri / x) / special.polygamma(2, y); y = y + d
        if abs(d / y) < 1e-8: break
    return y


e = np.log(s2) - special.digamma(df / 2) + np.log(df / 2); em = e.mean(); ev = ((e - em) ** 2).sum() / (len(e) - 1) - special.polygamma(1, df / 2)
if ev > 0: d0 = 2 * trigamma_inv(ev); s02 = np.exp(em + special.digamma(d0 / 2) - np.log(d0 / 2))
else: d0 = np.inf; s02 = np.exp(em)
sp = (d0 * s02 + df * s2) / (d0 + df) if np.isfinite(d0) else np.full_like(s2, s02); tt = Bc[1] / np.sqrt(sp * XtXi[1, 1]); dft = d0 + df if np.isfinite(d0) else 1e6; p = 2 * stats.t.sf(np.abs(tt), dft)
o = np.argsort(p); q = np.empty(len(p)); r = p[o] * len(p) / (np.arange(len(p)) + 1); q[o] = np.minimum(np.minimum.accumulate(r[::-1])[::-1], 1)
P = ann.loc[L.index].copy(); P['log2FC MASH vs MASLD'] = Bc[1]; P['moderated t'] = tt; P['P'] = p; P['FDR'] = q
P['gene_name'] = P.EntrezGeneSymbol.astype(str).str.strip(); P.loc[P.gene_name.str.contains(r'[ ,;|]'), 'gene_name'] = np.nan
for a in AX + ['U_nas_robust', 'A_nas_robust', 'U_fib_robust', 'A_fib_robust']: P[a] = G[a].reindex(P.gene_name).values
P['hepatocyte_enriched'] = P.gene_name.isin(HEP)
print('prior df %.1f | proteins FDR<0.05: %d (up %d, down %d) | nominal P<0.05: %d' % (d0, (q < 0.05).sum(), ((q < 0.05) & (tt > 0)).sum(), ((q < 0.05) & (tt < 0)).sum(), (p < 0.05).sum()), flush=True)
P.sort_values('P').round(5).to_csv(f'{OUT}/Table_P1_serum_SomaScan_MASH_vs_MASLD.csv')
rows = []
Pu = P.dropna(subset=['gene_name']).sort_values('P').drop_duplicates('gene_name')
for name, d in [('all proteins with a measured gene', Pu), ('hepatocyte-enriched genes', Pu[Pu.hepatocyte_enriched]), ('not hepatocyte-enriched', Pu[~Pu.hepatocyte_enriched])]:
    for a in AX:
        dd = d.dropna(subset=[a]); rho = stats.spearmanr(dd['moderated t'], dd[a]); rob = dd[dd[a.replace('_z', '_robust')].astype(bool)]; conc = int((np.sign(rob['moderated t']) == np.sign(rob[a])).sum())
        rows.append({'protein set': name, 'axis': a, 'proteins': len(dd), 'Spearman rho (protein t vs gene z)': round(rho[0], 3), 'P': rho[1], 'robust axis genes measured': len(rob), 'same sign in serum': conc,
                     'share': round(conc / len(rob), 3) if len(rob) else np.nan, 'sign test P': stats.binomtest(conc, len(rob)).pvalue if len(rob) else np.nan})
P2 = pd.DataFrame(rows); P2.to_csv(f'{OUT}/Table_P2_serum_vs_axes_summary.csv', index=False); pd.set_option('display.width', 260, 'display.max_columns', 30, 'display.max_rows', 200); print(P2.to_string(index=False), flush=True)
rob = Pu[Pu.A_nas_robust.fillna(False).astype(bool)].sort_values('P'); print('\nactivity-robust genes measured in serum (top 25 by serum P):'); print(rob[['gene_name', 'log2FC MASH vs MASLD', 'moderated t', 'P', 'FDR', 'A_nas_z', 'A_fib_z', 'hepatocyte_enriched']].head(25).round(4).to_string(index=False), flush=True)
print('\ntop serum proteins:'); print(Pu[['gene_name', 'log2FC MASH vs MASLD', 'moderated t', 'P', 'FDR', 'U_nas_z', 'A_nas_z', 'U_fib_z', 'A_fib_z']].head(20).round(4).to_string(index=False), flush=True)
top = rob.head(12).index.tolist(); LS = L.loc[top].T; LS.columns = [P.gene_name[i] for i in top]; LS.insert(0, 'group', np.where(grp == 1, 'MASH', 'MASLD')); LS.insert(1, 'sex', np.where(sex == 1, 'M', 'F')); LS.index.name = 'sample'
LS.round(4).to_csv(f'{OUT}/Table_P3_serum_log2RFU_per_patient_top_activity_proteins.csv')

# ---------- (2) published protein lists ----------
SEMA = {'lower': 'ALDH1A1 TXNRD1 CES1 ADH1C MDH2 GUSB UGDH AKR7A3 ALDOB ADH6 ACADVL PTGR1 ADAMTSL2 FTCD DCXR ACY1 PYGL ACOT13 HSP90AA1 NIT2 AKR1C4 GATM HGD ASL SHMT1 HSPE1 ACAT2 ADH1A MMAB TARS1 POR FBP1 PSAT1 ACAT1 AKR1B10 ECHS1 GNPNAT1 TP53I3 SORD IDH1 FAH AKR1C3 HSP90AB1 GSTA1 QDPR IDI1 NFASC AKR1D1 ADH4 ALDOC AK2 CRYZ COLEC11 UAP1 ATRN'.split(),
        'higher': 'SERPINC1 PTPRS APOF TGFBR3 UNC5D VWC2 CHAD DLK2 CAMP SEMA4B GXYLT1 GAS1 CDNF CCN5 PNLIPRP1'.split()}
rows = []
for d_, gs in SEMA.items():
    for g in gs:
        r_ = {'protein': g, 'serum change with semaglutide': d_, 'hepatocyte_enriched': g in HEP, 'gene in axes table': g in G.index}
        for a in AX: r_[a] = round(float(G[a].get(g, np.nan)), 2) if g in G.index else np.nan
        for a in ['U_nas_robust', 'A_nas_robust', 'U_fib_robust']: r_[a] = bool(G[a].get(g, False)) if g in G.index else False
        if g in Pu.gene_name.values: r_['serum t MASH vs MASLD (GSE251855)'] = round(float(Pu.set_index('gene_name')['moderated t'][g]), 2)
        rows.append(r_)
S = pd.DataFrame(rows); S.to_csv(f'{OUT}/Table_P4_semaglutide_proteins_on_axes.csv', index=False)
rows = []
for d_ in ['lower', 'higher']:
    s = S[(S['serum change with semaglutide'] == d_) & S['gene in axes table']]
    for a in AX:
        z = s[a].dropna(); w = stats.wilcoxon(z) if len(z) > 5 else None; bg = G[a].dropna(); u = stats.mannwhitneyu(z, bg.drop(index=[x for x in s.protein if x in bg.index]))
        rows.append({'serum change with semaglutide': d_, 'axis': a, 'genes': len(z), 'median z': round(float(z.median()), 2), 'z>0': int((z > 0).sum()), 'sign test P': stats.binomtest(int((z > 0).sum()), len(z)).pvalue, 'vs all other genes: Mann-Whitney P': u.pvalue,
                     'hepatocyte-enriched': int(s.hepatocyte_enriched.sum())})
P5 = pd.DataFrame(rows); P5.to_csv(f'{OUT}/Table_P5_semaglutide_proteins_summary.csv', index=False); print('\nsemaglutide-responsive serum proteins on the transcriptomic axes'); print(P5.to_string(index=False)); print(S[S['serum change with semaglutide'] == 'lower'].sort_values('A_nas_z', ascending=False).head(15).to_string(index=False)); print(S[S.A_nas_robust | S.U_fib_robust].to_string(index=False), flush=True)
GOV = {'THBS2': 'both', 'APOF': 'both', 'ADAMTSL2': 'both', 'CFHR4': 'both', 'TREM2': 'both', 'AKR1B10': 'both', 'SULT2A1': 'both', 'PTGR1': 'both', 'GDF15': 'fibrosis', 'IGFBP7': 'fibrosis', 'SHBG': 'fibrosis', 'ADSSL1': 'activity', 'ENO3': 'activity', 'CXCL8': 'signature'}
rows = []
for g, k in GOV.items():
    gg = g if g in G.index else {'ADSSL1': 'ADSS1'}.get(g, g); r_ = {'protein': g, 'plasma association (Govaere 2023)': k, 'hepatocyte_enriched': gg in HEP}
    for a in AX: r_[a] = round(float(G[a].get(gg, np.nan)), 2) if gg in G.index else np.nan
    for a in ['U_nas_robust', 'A_nas_robust', 'U_fib_robust', 'A_fib_robust']: r_[a] = bool(G[a].get(gg, False)) if gg in G.index else False
    rows.append(r_)
P6 = pd.DataFrame(rows); P6.to_csv(f'{OUT}/Table_P6_Govaere_plasma_proteins_on_axes.csv', index=False); print('\nGovaere plasma proteins'); print(P6.to_string(index=False), flush=True)
