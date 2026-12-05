"""63b — Figure of step 63: composition measured with single-nucleus data.

Usage: python 63b_figure_single_nucleus.py <outdir of step 63> <outdir>
Output: SuppFig_single_nucleus.png and .pdf
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from ext_fig import plt, matplotlib, AX, finish, WIDTH, VERM, BLUE, GREEN, ORANGE, PINK, SKY, GREY, pfmt
B, OUT = sys.argv[1:3]; os.makedirs(OUT, exist_ok=True); rd = lambda f: pd.read_csv(f'{B}/{f}'); SN1, SN2, SN3, SN4, SN5, SN6, SN8 = [rd(f) for f in ('Table_SN1_nuclei_by_patient.csv', 'Table_SN2_nuclei_by_stage.csv', 'Table_SN3_expression_class_of_component_genes.csv', 'Table_SN4_within_hepatocytes.csv', 'Table_SN5_bulk_fractions_vs_marker_scores.csv', 'Table_SN6_attenuation_with_estimated_fractions.csv', 'Table_SN8_hepatocyte_scores_per_patient.csv')]
rng = np.random.default_rng(63); SC = [matplotlib.cm.viridis(v) for v in (0.12, 0.32, 0.52, 0.72, 0.92)]
def strip(ax, x, y, cols, xl):
    for k in sorted(set(x)): v = y[x == k]; ax.scatter(k + rng.uniform(-0.18, 0.18, len(v)), v, s=9, color=cols[int(k)] if cols else GREY, alpha=0.85, lw=0, zorder=3); ax.plot([k - 0.3, k + 0.3], [np.median(v)] * 2, color='k', lw=1.4, zorder=4)
    ax.set_xticks(sorted(set(x))); ax.set_xticklabels(xl, fontsize=6.5)
# Methods:
# 1. A: nuclei of GSE202379 labelled with the reference of GSE212837; one point per patient (biopsies with a SAF score, explants at end stage as F4); share of each class among the non-hepatocyte nuclei; bar: median; Spearman correlation with stage.
# 2. B: class of highest expression in the reference for the robust genes of each component, by direction in disease, and for all tested genes.
# 3. C, D: pseudobulk of the hepatocyte nuclei of each patient; score (SD) of the composition genes with highest expression in hepatocytes, by stage, and of the activity genes, by SAF activity grade.
# 4. E: Spearman correlation across patients between the marker score of the primary model and the fraction estimated with the reference, one point per bulk cohort.
# 5. F: effect left after the composition term (slope of adjusted on unadjusted z, 8 cohorts, linear models), with the marker scores and with the estimated fractions.
fig = plt.figure(figsize=(WIDTH, 8.5)); P = []; D = SN1[SN1.group != 'healthy donor']
for j, c in enumerate(['Cholangiocyte', 'Stellate cell', 'Endothelium', 'Myeloid', 'Lymphoid']):
    ax = AX(fig, 0.72 + j * 1.33, 0.8, 0.95, 1.3); P.append((ax, 'A', 1)) if j == 0 else None; col = f'{c} (% of non-hepatocyte nuclei)'; strip(ax, D.F.values, D[col].values, SC, [f'F{k}' for k in range(5)]); r = SN2[(SN2['class'] == c) & (SN2.denominator == '% of non-hepatocyte nuclei')].iloc[0]; ax.set_title('%s\nrho = %.2f, %s' % (c, r['Spearman rho with stage'], pfmt(r.P)), fontsize=6.8); ax.set_ylabel('Non-hepatocyte nuclei (%)' if j == 0 else ''); ax.tick_params(axis='y', labelsize=6.3)
ax = AX(fig, 1.95, 3.35, 2.5, 1.55); P.append((ax, 'B', 2)); cls = ['Hepatocyte', 'Cholangiocyte', 'Stellate cell', 'Endothelium', 'Immune']; cc = dict(zip(cls, ['#8c6d31', GREEN, VERM, SKY, PINK])); labs = []
for i, (_, r) in enumerate(SN3.iterrows()):
    left = 0; y_ = len(SN3) - 1 - i
    for c in cls: v = r[f'highest in {c} (%)']; ax.barh(y_, v, left=left, color=cc[c], height=0.7, label=c if i == 0 else None); left += v
    labs.append('All tested genes' if r.component.startswith('all') else '%s, %s (%d)' % (r.component.split(' (')[0].capitalize().replace('Composition', 'Remodelling'), r['direction in disease'], r['expressed in the reference']))
ax.set_yticks(range(len(SN3))); ax.set_yticklabels(labs[::-1], fontsize=6.5); ax.set_xlim(0, 100); ax.set_xlabel('Genes by class of highest expression (%)'); ax.legend(loc='lower left', bbox_to_anchor=(-0.75, 1.0), ncol=5, handlelength=0.9, columnspacing=0.8, handletextpad=0.3, fontsize=6.5)
h1 = 'composition genes with highest expression in hepatocytes'; d = SN8[SN8.group != 'healthy donor'].dropna(subset=['F']); ax = AX(fig, 5.4, 3.35, 1.6, 1.55); P.append((ax, 'C', 2)); strip(ax, d.F.values, d[h1].values, SC, [f'F{k}' for k in range(5)]); r = SN4[SN4['score within hepatocytes'] == h1].iloc[0]; ax.set_title('Hepatocyte genes that fall with stage,\nin hepatocyte nuclei: rho = %.2f, %s' % (r['Spearman rho with stage'], pfmt(r['P, stage'])), fontsize=6.8); ax.set_ylabel('Score (SD; higher = lower expression)', fontsize=7); ax.axhline(0, color='k', lw=0.4)
b = SN8[SN8.group == 'biopsy with SAF score'].dropna(subset=['A']); ax = AX(fig, 0.72, 6.1, 1.6, 1.55); P.append((ax, 'D', 3)); strip(ax, b.A.values, b['activity genes'].values, None, [str(int(k)) for k in sorted(set(b.A))]); r = SN4[SN4['score within hepatocytes'] == 'activity genes'].iloc[0]; ax.set_title('Activity genes, in hepatocyte nuclei\nrho = %.2f, %s' % (r['Spearman rho with SAF activity'], pfmt(r['P, activity'])), fontsize=6.8); ax.set_xlabel('SAF activity grade'); ax.set_ylabel('Activity score (SD)'); ax.axhline(0, color='k', lw=0.4)
ax = AX(fig, 3.2, 6.1, 1.9, 1.55); P.append((ax, 'E', 3)); order = ['Hepatocyte', 'Cholangiocyte', 'Stellate cell', 'Lymphocyte', 'Macrophage', 'Endothelium']
for i, m in enumerate(order): v = SN5[SN5['marker score (primary model)'] == m]['Spearman rho'].values; ax.scatter(i + rng.uniform(-0.15, 0.15, len(v)), v, s=9, color=GREY, lw=0, zorder=3); ax.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color='k', lw=1.4)
ax.axhline(0, color='k', lw=0.4); ax.set_xticks(range(len(order))); ax.set_xticklabels(order, fontsize=6.3, rotation=90); ax.set_ylim(-0.05, 1); ax.set_ylabel('Marker score against\nestimated fraction (rho)')
ax = AX(fig, 5.75, 6.1, 1.25, 1.55); P.append((ax, 'F', 3)); col = 'effect left (slope of adjusted z on unadjusted z)'; xs = [0, 1, 2.5, 3.5]; vals = [SN6[(SN6['composition term in the model'] == m) & (SN6.effect == e)][col].iloc[0] for e in ('stage', 'NAS') for m in ('marker scores', 'estimated fractions')]; ax.bar(xs, vals, color=[VERM, '#EBAF80', BLUE, '#80B8D9'], width=0.8)
for x_, v in zip(xs, vals): ax.text(x_, v + 0.02, '%.2f' % v, ha='center', fontsize=6.5)
ax.set_xticks(xs); ax.set_xticklabels(['Marker scores', 'Fractions', 'Marker scores', 'Fractions'], fontsize=6.3, rotation=90); ax.set_ylim(0, 1.05); ax.axhline(1, color=GREY, lw=0.8, ls=':'); ax.set_ylabel('Effect left'); ax.text(0.5, 1.08, 'Stage', transform=ax.get_xaxis_transform(), ha='center', fontsize=7); ax.text(3.0, 1.08, 'NAS', transform=ax.get_xaxis_transform(), ha='center', fontsize=7)
finish(fig, 'SuppFig_single_nucleus', P, OUT); print('DONE')
