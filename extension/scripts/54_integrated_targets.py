"""54 — Candidate targets on the activity axis with every layer of evidence in one table.

Starting set: the robust activity genes of the primary model (RNA, 8 cohorts). Each further layer is other data (not all independent of each other: the two ATLAS proteomes share patients):
    RNA stable         keeps the robust label in all eight leave-one-cohort-out rounds (step 40)
    protein            liver protein changes in the RNA direction with P < 0.05, composition-adjusted, in ATLAS (NAS) or Niu (NASH vs control) (step 47)
    chromatin          promoter H3K27ac changes with NAS in the RNA direction, cell-type-adjusted, |t| > 1.96 (step 51)
    plasma             plasma protein follows NAS in ATLAS with FDR < 0.05, or trend across groups in De Nardo with P < 0.05, in the RNA direction (steps 47, 49)
    reversal           moves against the disease direction after bariatric surgery or diet, paired, FDR < 0.05 (step 41)
    genetics           gene-by-gene review 'supported' or 'suggestive' (step 42): direction for ALT, MASLD or liver fat
    druggable          tractable, or with a drug in any indication (Open Targets; step 46)
    serum, semaglutide serum protein changes with semaglutide (step 46)
The table also says in how many layers the gene could be measured at all, since a protein that is not detected cannot give support.
Ranking is by number of layers; nothing is fitted. A direction for ALT is not evidence that intervening improves fibrosis.

Usage: python 54_integrated_targets.py <Table_T6 of step 46> <Table_N2 ATLAS liver> <Table_N3 Niu liver> <Table_K3c promoters> <Table_N4 ATLAS plasma> <Table_PL1 De Nardo plasma> <outdir>
Output: Table_T8_integrated_targets.csv, Table_T9_layer_summary.csv, Fig_integrated_targets.png
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

T6, N2, N3, K3, N4, PL1, OUT = sys.argv[1:8]; os.makedirs(OUT, exist_ok=True)
T = pd.read_csv(T6, index_col=0); n2 = pd.read_csv(N2, index_col=0); n3 = pd.read_csv(N3, index_col=0); k3 = pd.read_csv(K3, index_col=0); n4 = pd.read_csv(N4, index_col=0); pl = pd.read_csv(PL1, index_col=0)
sg = np.sign(T.A_nas_z); g = T.gene_name


def col(df, c, by_name=True): v = df[c][~df.index.duplicated()]; return (v.reindex(g.values) if by_name else v.reindex(T.index)).set_axis(T.index)


pa_t, pa_p = col(n2, 'composition-adjusted: NAS | t'), col(n2, 'composition-adjusted: NAS | P'); pn_t, pn_p = col(n3, 'composition-adjusted: NASH vs control | t'), col(n3, 'composition-adjusted: NASH vs control | P')
T['liver protein, ATLAS t'] = pa_t.round(2); T['liver protein, Niu t'] = pn_t.round(2); T['protein measured'] = pa_t.notna() | pn_t.notna(); T['protein'] = ((np.sign(pa_t) == sg) & (pa_p < 0.05)) | ((np.sign(pn_t) == sg) & (pn_p < 0.05))
ch = col(k3, 'promoter NAS, adjusted | t', by_name=False); T['promoter H3K27ac t'] = ch.round(2); T['chromatin measured'] = ch.notna(); T['chromatin'] = (np.sign(ch) == sg) & (ch.abs() > 1.96)
p1t, p1q = col(n4, 'plasma: NAS | t'), col(n4, 'plasma: NAS | FDR'); dn = pd.concat([col(pl, 'non-depleted plasma | t'), col(pl, 'enriched plasma | t')], axis=1); dnp = pd.concat([col(pl, 'non-depleted plasma | P'), col(pl, 'enriched plasma | P')], axis=1)
T['plasma, ATLAS t'] = p1t.round(2); T['plasma, De Nardo t (non-depleted)'] = dn.iloc[:, 0].round(2); T['plasma measured'] = p1t.notna() | dn.notna().any(axis=1)
T['plasma'] = ((np.sign(p1t) == sg) & (p1q < 0.05)) | (((np.sign(dn).eq(sg, axis=0)) & (dnp < 0.05)).any(axis=1))
T['genetic support'] = T.genetics.fillna('') != ''; LAY = ['stable', 'protein', 'chromatin', 'plasma', 'reversal', 'genetic support', 'druggable', 'serum']; LAB = ['RNA stable', 'Liver protein', 'Promoter H3K27ac', 'Plasma protein', 'Reversed by surgery or diet', 'Genetics (ALT, MASLD, liver fat)', 'Druggable', 'Serum, semaglutide']
for c in LAY: T[c] = T[c].fillna(False).astype(bool)
T['layers of support'] = T[LAY].sum(1); T['molecular layers (RNA stable, protein, chromatin, plasma)'] = T[['stable', 'protein', 'chromatin', 'plasma']].sum(1); T['layers measured (of protein, chromatin, plasma)'] = T[['protein measured', 'chromatin measured', 'plasma measured']].sum(1)
keep = ['gene_name', 'direction in disease', 'A_nas_z', 'module', 'layers of support', 'molecular layers (RNA stable, protein, chromatin, plasma)', 'layers measured (of protein, chromatin, plasma)'] + LAY + ['liver protein, ATLAS t', 'liver protein, Niu t', 'promoter H3K27ac t', 'plasma, ATLAS t', 'plasma, De Nardo t (non-depleted)', 'surgery t', 'diet t', 'genetics', 'genetic reading', 'drugs, any indication', 'drugs in MASLD/MASH', 'serum with semaglutide']
T8 = T[keep].sort_values(['layers of support', 'molecular layers (RNA stable, protein, chromatin, plasma)', 'A_nas_z'], key=lambda s: -s.abs()); T8.round(3).to_csv(f'{OUT}/Table_T8_integrated_targets.csv')
T9 = pd.DataFrame([{'layer': lb, 'activity genes with support': int(T[c].sum()), 'activity genes measured': int(T[{'protein': 'protein measured', 'chromatin': 'chromatin measured', 'plasma': 'plasma measured'}.get(c, c)].shape[0] if c not in ('protein', 'chromatin', 'plasma') else T[c + ' measured'].sum()),
                    'support among measured (%)': round(100 * T[c].sum() / (T[c + ' measured'].sum() if c in ('protein', 'chromatin', 'plasma') else len(T)), 1)} for c, lb in zip(LAY, LAB)]); T9.to_csv(f'{OUT}/Table_T9_layer_summary.csv', index=False)
pd.set_option('display.width', 260, 'display.max_colwidth', 50, 'display.max_rows', 80); print(T9.to_string(index=False)); print(T8['layers of support'].value_counts().sort_index().to_dict())
show = T8.head(30); print(show[['gene_name', 'direction in disease', 'A_nas_z', 'layers of support'] + LAY + ['surgery t', 'genetic reading']].to_string(index=False))

plt.rcParams.update({'font.size': 7, 'axes.labelsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7, 'legend.frameon': False, 'pdf.fonttype': 42})
top = T8.head(30).iloc[::-1]; fig, (a0, a1) = plt.subplots(1, 2, figsize=(7.2, 6.0), gridspec_kw={'width_ratios': [1, 2.2], 'wspace': 0.05}, sharey=True); y = np.arange(len(top))
a0.barh(y, top.A_nas_z, color=np.where(top.A_nas_z > 0, '#C44E52', '#4C72B0'), height=0.7); a0.axvline(0, color='0.3', lw=0.6); a0.set_yticks(y); a0.set_yticklabels(top.gene_name, style='italic'); a0.set_xlabel('RNA activity axis (z)'); a0.spines[['top', 'right']].set_visible(False); a0.set_ylim(-0.7, len(top) - 0.3)
for j, c in enumerate(LAY):
    on = top[c].values; meas = T.loc[top.index, c + ' measured'].values if c in ('protein', 'chromatin', 'plasma') else np.ones(len(top), bool)
    a1.scatter(np.full(on.sum(), j), y[on], s=34, color='#55A868', zorder=3); a1.scatter(np.full((~on & meas).sum(), j), y[~on & meas], s=34, facecolors='none', edgecolors='0.6', lw=0.7, zorder=2); a1.scatter(np.full((~meas).sum(), j), y[~meas], s=14, marker='x', color='0.75', lw=0.7, zorder=2)
a1.set_xticks(range(len(LAY))); a1.set_xticklabels(LAB, rotation=40, ha='right'); a1.set_xlim(-0.6, len(LAY) - 0.4); a1.tick_params(left=False); a1.spines[['top', 'right', 'left']].set_visible(False)
h = [plt.Line2D([], [], marker='o', ls='', color='#55A868', ms=6, label='Support'), plt.Line2D([], [], marker='o', ls='', mfc='none', mec='0.6', ms=6, label='Measured, no support'), plt.Line2D([], [], marker='x', ls='', color='0.75', ms=5, label='Not measured')]; a1.legend(handles=h, loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=3, handletextpad=0.3, columnspacing=1.2)
a0.text(-0.55, 1.03, 'A', transform=a0.transAxes, fontsize=11, fontweight='bold'); a1.text(-0.02, 1.03, 'B', transform=a1.transAxes, fontsize=11, fontweight='bold')
# Methods: Fig_integrated_targets.png
# 1. The 30 activity genes of the primary model with the most layers of support (ties by molecular layers, then by |z|).
# 2. A shows the meta-analysis z of each gene on the RNA activity axis (red up with NAS, blue down).
# 3. B marks, per layer, support in the direction of the RNA effect, a measurement without support, or no measurement.
fig.savefig(f'{OUT}/Fig_integrated_targets.png', dpi=400, bbox_inches='tight'); plt.close(fig); print('DONE')
