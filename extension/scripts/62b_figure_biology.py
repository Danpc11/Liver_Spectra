"""62b — Figure of step 62: the biology of the two phases.

Usage: python 62b_figure_biology.py <outdir of step 62> <outdir>
Output: Fig3_biology_of_the_two_phases.png and .pdf
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from ext_fig import plt, matplotlib, AX, finish, WIDTH, VERM, BLUE, GREEN, ORANGE, PINK, GREY, pfmt
B, OUT = sys.argv[1:3]; os.makedirs(OUT, exist_ok=True); rd = lambda f: pd.read_csv(f'{B}/{f}'); BP1, BP2, BP3, BP6, BP7 = rd('Table_BP1_regulons_by_phase.csv'), rd('Table_BP2_signatures_by_phase.csv'), rd('Table_BP3_fixed_and_reversible_by_component.csv'), rd('Table_BP6_difference_from_F0.csv'), rd('Table_BP7_difference_from_F0_per_cohort.csv.gz')
E_, L_, N_ = 'early slope (F0 to F2), SD per stage', 'late slope (F2 on), SD per stage', 'NAS at equal stage, SD per point'; PC = {'early': BLUE, 'late': VERM, 'progressive': '#4d4d4d', 'none': '#d2d2d2', 'biphasic': PINK}
# Methods:
# 1. Patients with NAFLD of eight RNA cohorts; scores standardised within cohort; slopes per stage from F0 to F2 (early) and from F2 on (late), pooled with a random-effects model (step 62).
# 2. A: one point per transcription factor (CollecTRI regulon activity); colour: phase by BH q < 0.05 over the regulons; dotted line: equal slopes.
# 3. B: curated signatures; pooled difference from F0 at each stage (SD), coefficient of NAS at equal stage (SD per point), and mean paired t of the genes of the signature after bariatric surgery (GSE83452).
# 4. C: difference from F0 by stage; grey: each cohort (stages with three patients or more); black: pooled, with 95 % interval.
# 5. D: robust genes of each component whose promoter methylation, promoter H3K27ac or change after surgery goes in the direction expected from the RNA; sign-test P against 50 %.
# 6. E: receptors of approved or late-stage drugs: expression of the gene (THRB, KLB) or activity of its regulon (PPARA, NR1H4), pooled difference from F0 with 95 % interval.
fig = plt.figure(figsize=(WIDTH, 8.75)); P = []
ax = AX(fig, 0.72, 0.75, 2.45, 2.45); P.append((ax, 'A', 1)); t = BP1.dropna(subset=[E_, L_])
for ph in ['none', 'progressive', 'early', 'late']: g = t[t.phase == ph]; ax.scatter(g[E_], g[L_], s=7 if ph == 'none' else 10, color=PC[ph], lw=0, zorder=2 if ph == 'none' else 3, label='%s (%d)' % ({'none': 'Neither', 'progressive': 'Both phases', 'early': 'Early only', 'late': 'Late only'}[ph], len(g)))
lim = 0.68; ax.plot([-lim, lim], [-lim, lim], color=GREY, lw=0.7, ls=':'); ax.axhline(0, color='k', lw=0.4); ax.axvline(0, color='k', lw=0.4); ax.set_xlim(-0.5, 0.5); ax.set_ylim(-lim, lim); ax.set_xlabel('Early slope, F0 to F2 (SD per stage)'); ax.set_ylabel('Late slope, F2 onwards (SD per stage)')
LAB = {'SRF': (-5, 5), 'NOTCH1': (-5, -1), 'GLI1': (5, 5), 'SMAD3': (7, -3), 'TEAD1': (-5, 3), 'SOX9': (-5, -4), 'E2F1': (5, -5), 'SPI1': (4, -7), 'STAT1': (6, -1), 'RELA': (6, 4), 'PPARA': (-5, -4), 'NR1H4': (-5, 3), 'HNF4A': (-6, 1), 'SREBF1': (5, -5), 'THRB': (-5, 6)}
for n, o in LAB.items():
    r = t[t.name == n]
    if len(r): ax.annotate(n, (r[E_].iloc[0], r[L_].iloc[0]), xytext=o, textcoords='offset points', fontsize=6, style='italic', ha='left' if o[0] > 0 else 'right', va='center', zorder=5); ax.scatter(r[E_], r[L_], s=14, facecolor='none', edgecolor='k', lw=0.6, zorder=4)
ax.legend(loc='lower left', bbox_to_anchor=(-0.1, 1.0), ncol=2, handletextpad=0.1, columnspacing=0.8, markerscale=1.6)
ORD = ['Scar-associated macrophages', 'Stress and senescence', 'De novo lipogenesis', 'Cholesterol synthesis', 'Hepatocyte identity', 'Periportal hepatocytes', 'Pericentral hepatocytes', 'Fatty acid oxidation', 'Kupffer cells', 'Sinusoidal endothelium', 'Quiescent stellate cells', 'Stellate cell activation and matrix', 'Ductular reaction', 'Capillarised endothelium', 'YAP and TEAD targets', 'MRTF and SRF targets']
S2 = BP2.set_index('name').loc[ORD]; d6 = BP6[BP6.kind == 'SIG'].pivot(index='name', columns='quantity', values='estimate').loc[ORD, [f'F{k} minus F0' for k in (1, 2, 3, 4)]]; y0, hh = 0.75, 2.45
def heat(x, w, M, vmax, labels, cmap='RdBu_r', fmt='%.1f'):
    a = AX(fig, x, y0, w, hh); a.imshow(M, cmap=cmap, vmin=-vmax, vmax=vmax, aspect='auto')
    for i in range(M.shape[0]):
        for j in range(M.shape[1]): a.text(j, i, fmt % M[i, j], ha='center', va='center', fontsize=5.4, color='white' if abs(M[i, j]) > 0.6 * vmax else 'k')
    a.set_xticks(range(M.shape[1])); a.set_xticklabels(labels, fontsize=6.3, rotation=90 if len(labels[0]) > 3 else 0); a.xaxis.tick_top(); a.set_yticks([]); a.tick_params(length=0)
    for sp in a.spines.values(): sp.set_visible(False)
    return a
a1 = heat(5.05, 0.92, d6.values, 1.4, ['F1', 'F2', 'F3', 'F4']); a1.set_yticks(range(len(ORD))); a1.set_yticklabels(ORD, fontsize=6.3); P.append((a1, 'B', 1)); a1.set_xlabel('Difference\nfrom F0 (SD)', fontsize=6.3); a2 = heat(6.03, 0.26, S2[[N_]].values, 0.2, ['NAS'], fmt='%.2f'); a3 = heat(6.35, 0.26, S2[['after surgery: mean paired t']].values, 4, ['Surgery'])
for i, ph in enumerate(S2.phase): a3.text(1.75, i, {'none': 'neither', 'progressive': 'both'}.get(ph, ph), transform=a3.get_yaxis_transform(), va='center', fontsize=6, color=PC[ph] if ph != 'none' else '#888888')
a3.text(1.75, -0.9, 'Phase', transform=a3.get_yaxis_transform(), va='center', fontsize=6.3)
SEL = ['Scar-associated macrophages', 'De novo lipogenesis', 'Kupffer cells', 'Ductular reaction', 'MRTF and SRF targets', 'Sinusoidal endothelium']; short = {'Scar-associated macrophages': 'Scar-associated\nmacrophages', 'De novo lipogenesis': 'De novo\nlipogenesis', 'Kupffer cells': 'Kupffer\ncells', 'Ductular reaction': 'Ductular\nreaction', 'MRTF and SRF targets': 'MRTF and SRF\ntargets', 'Sinusoidal endothelium': 'Sinusoidal\nendothelium'}
for j, s in enumerate(SEL):
    ax = AX(fig, 0.72 + j * 1.11, 4.35, 0.82, 1.0); P.append((ax, 'C', 2)) if j == 0 else None; g = BP7[BP7.score == 'SIG|' + s]
    for c, gg in g.groupby('cohort'): ax.plot([0] + [int(q[1]) for q in gg.quantity], [0] + list(gg.estimate), color='#b8b8b8', lw=0.6, zorder=1)
    p = BP6[BP6.score == 'SIG|' + s].sort_values('quantity'); xs = [int(q[1]) for q in p.quantity]; ax.errorbar([0] + xs, [0] + list(p.estimate), yerr=[0] + list(1.96 * p.se), color=PC[S2.phase[s]] if S2.phase[s] in ('early', 'late') else 'k', lw=1.3, marker='o', ms=3, capsize=1.5, zorder=3)
    ax.axhline(0, color='k', lw=0.4); ax.set_xticks(range(5)); ax.set_xticklabels([f'F{k}' for k in range(5)], fontsize=6); ax.tick_params(axis='y', labelsize=6); ax.set_title(short[s], fontsize=6.8); ax.set_ylabel('Difference from F0 (SD)' if j == 0 else '', fontsize=7)
ax = AX(fig, 1.75, 6.55, 1.75, 1.7); P.append((ax, 'D', 3)); LY = [('promoter methylation, advanced fibrosis (opposite to RNA expected)', 'Promoter methylation'), ('promoter methylation, advanced fibrosis, adjusted for cell-type scores', 'Promoter methylation,\nadjusted for cell types'), ('promoter H3K27ac, fibrosis stage', 'Promoter H3K27ac,\nstage'), ('promoter H3K27ac, NAS, adjusted', 'Promoter H3K27ac,\nNAS adjusted'), ('change after bariatric surgery (reversal: opposite to RNA)', 'Reversed after\nbariatric surgery')]
for i, (k, _) in enumerate(LY):
    for o, comp, c in [(0.19, 'composition', VERM), (-0.19, 'activity', BLUE)]:
        r = BP3[(BP3.layer == k) & BP3['robust genes of the component'].str.startswith(comp)].iloc[0]; y_ = len(LY) - 1 - i + o; ax.barh(y_, r['in the expected direction (%)'], height=0.36, color=c); ax.text(102, y_, pfmt(r['sign test P']), va='center', fontsize=5.8, clip_on=False)
ax.axvline(50, color='k', lw=0.6, ls=':'); ax.set_xlim(0, 100); ax.set_yticks(range(len(LY))); ax.set_yticklabels([l for _, l in LY][::-1], fontsize=6.3); ax.set_xlabel('Genes in the direction\nexpected from RNA (%)'); hs = [plt.Rectangle((0, 0), 1, 1, color=c) for c in (VERM, BLUE)]; ax.legend(hs, ['Composition genes', 'Activity genes'], loc='lower left', bbox_to_anchor=(-0.9, 1.0), ncol=2, handlelength=1.0, columnspacing=0.8)
ax = AX(fig, 5.0, 6.55, 1.95, 1.7); P.append((ax, 'E', 3)); RC = [('GENE|THRB', 'THRB (resmetirom)', VERM), ('GENE|KLB', 'KLB (FGF21 analogues)', GREEN), ('TF|PPARA', 'PPARA regulon (lanifibranor)', BLUE), ('TF|NR1H4', 'NR1H4 regulon (obeticholic acid)', ORANGE)]
for i, (k, lab, c) in enumerate(RC): p = BP6[BP6.score == k].sort_values('quantity'); xs = np.array([0] + [int(q[1]) for q in p.quantity]) + (i - 1.5) * 0.06; ax.errorbar(xs, [0] + list(p.estimate), yerr=[0] + list(1.96 * p.se), color=c, lw=1.2, marker='o', ms=3, capsize=1.5, label=lab)
ax.axhline(0, color='k', lw=0.4); ax.set_xticks(range(5)); ax.set_xticklabels([f'F{k}' for k in range(5)]); ax.set_ylabel('Difference from F0 (SD)'); ax.set_xlabel('Fibrosis stage'); ax.legend(loc='lower left', bbox_to_anchor=(-0.25, 1.0), ncol=1, handlelength=1.4, fontsize=6.5)
finish(fig, 'Fig3_biology_of_the_two_phases', P, OUT); print('DONE')
